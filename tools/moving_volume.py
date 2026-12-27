"""Independent integration of moving Tet4 control volumes on accepted BE steps."""
from dataclasses import dataclass
from collections import Counter
from itertools import combinations
from math import sqrt
import numpy as np


def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def det(a, b, c):
    return dot(a, np.cross(b, c))


def area(x):
    return .5*np.cross(x[:, 1]-x[:, 0], x[:, 2]-x[:, 0])


def edges(x):
    return (x[:, j]-x[:, 0] for j in (1, 2, 3))


def volume(x):
    jac = det(*edges(x))
    if not np.all(jac > 0):
        raise ValueError("inverted or degenerate tetrahedron")
    return jac.sum()/6.


def divergence(x, velocity):
    # Directional derivative of signed tetrahedral volume. For an
    # affine velocity field it is exactly the integral of div(u).
    a, b, c = edges(x)
    da, db, dc = edges(velocity)
    return (det(da, b, c)+det(a, db, c)+det(a, b, dc)).sum()/6.


@dataclass
class Surface:
    # All quantities are signed volumes for one accepted step.
    spatial: float
    mesh_end: float
    relative: float
    swept: float


def flux(old, new, velocity, dt):
    # Linear P1 velocities and vertex trajectories. The centroid rule
    # is exact on a triangle. Integrate the quadratic area vector using
    # the two Gauss points in time, without the native Simpson rule.
    displacement = new-old
    delta = displacement.mean(axis=1)
    end = area(new)
    midpoint = old+.5*displacement
    offset = displacement/(2*sqrt(3))
    avg = .5*(area(midpoint-offset)+area(midpoint+offset))
    spatial = dt*dot(end, velocity.mean(axis=1)).sum()
    mesh = dot(end, delta).sum()
    return Surface(spatial, mesh, spatial-mesh, dot(avg, delta).sum())


def topology(cells, labels, region, inlet, outlet):
    """Derive both interface cuts and all other boundary faces from incidence."""
    member = labels == region
    if not member.any():
        raise ValueError("missing opening cells")
    # An external control-volume face must have exactly one owner
    # in the region. Internal faces disappear in oppositely oriented pairs.
    border = {}
    for tet in cells[member]:
        for i in range(4):
            face = tuple(sorted(tet[j] for j in range(4) if j != i))
            border.setdefault(face, []).append(tet[i])
    if any(len(v) > 2 for v in border.values()):
        raise ValueError("nonmanifold opening")
    outside = {f: [] for f, v in border.items() if len(v) == 1}
    for tet, label in zip(cells[~member], labels[~member], strict=True):
        for i in range(4):
            face = tuple(sorted(tet[j] for j in range(4) if j != i))
            if face in outside:
                outside[face].append((label, tet[i]))
    return control_faces(border, outside, inlet, outlet)


def control_faces(border, outside, inlet, outlet):
    groups = {"entry": [], "exit": [], "wall": []}
    owner = {}
    for face, neighbors in outside.items():
        if len(neighbors) > 1:
            raise ValueError("nonmanifold opening boundary")
        label = neighbors[0][0] if neighbors else None
        if label is not None and label not in (inlet, outlet):
            raise ValueError("unaccounted fluid region")
        key = "entry" if label == inlet else "exit" if label == outlet else "wall"
        groups[key].append((*face, border[face][0]))
        # Published sections are oriented out of the true lumen or out
        # of the opening towards the false lumen.
        if key != "wall":
            owner[face] = neighbors[0][1] if key == "entry" else border[face][0]
    if not groups["entry"] or not groups["exit"]:
        raise ValueError("missing control-volume cut")
    return groups, owner


class MovingVolume:
    def __init__(self, points, cells, labels, region, inlet=0, outlet=1):
        if (points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all() or
                cells.ndim != 2 or cells.shape[1] != 4 or not len(cells) or cells.dtype.kind not in "iu" or
                cells.min() < 0 or cells.max() >= len(points) or labels.shape != (len(cells),) or
                len({inlet, outlet, region}) != 3 or len(np.unique(np.sort(cells, axis=1), axis=0)) != len(cells)):
            raise ValueError("invalid control-volume topology")
        self.tets = cells[labels == region]
        volume(points[self.tets])
        groups, self.owner = topology(cells, labels, region, inlet, outlet)
        self.faces = {}
        self.shape = points.shape
        for name, data in groups.items():
            ids = np.array(data, dtype=int).reshape(-1, 4)
            oriented = ids[:, :3].copy()
            tri = points[oriented]
            reverse = dot(area(tri), points[ids[:, 3]]-tri[:, 0]) > 0
            oriented[reverse] = oriented[reverse, ::-1]
            self.faces[name] = oriented

    def interior_nodes(self, name):
        triangles = self.faces[name]
        edges = Counter(edge for face in triangles for edge in combinations(sorted(face), 2))
        rim = {node for edge, copies in edges.items() if copies == 1 for node in edge}
        if not rim.issubset(self.faces["wall"].ravel()) or max(edges.values()) > 2:
            raise ValueError("invalid cut boundary")
        return len(set(triangles.ravel())-rim)

    def verify_tag(self, name, records):
        expected = {tuple(sorted(f)) for f in self.faces[name]}
        observed = {tuple(sorted(r[:3])): r[3] for r in records}
        if (len(observed) != len(records) or len(expected) != len(observed) or expected != observed.keys() or
                any(self.owner[face] != opposite for face, opposite in observed.items())):
            raise ValueError("section tag disagrees with independent control volume or orientation")

    def cut_pressures(self, old, new, velocity, pressure, dt):
        """Area averages and work of the nonuniform pressure on either cut."""
        if (pressure.shape != (self.shape[0],) or not np.isfinite(pressure).all() or
                not np.isfinite(dt) or dt <= 0 or
                any(v.shape != self.shape or not np.isfinite(v).all() for v in (old, new, velocity))):
            raise ValueError("invalid cut geometry, pressure or velocity")
        row = {}
        for key, sign in (("entry", -1.), ("exit", 1.)):
            f = self.faces[key]
            normal = sign*area(new[f])
            areas = np.linalg.norm(normal, axis=1)
            total = areas.sum()
            if total <= 0:
                raise ValueError("zero cut area")
            p = pressure[f]
            mean = np.dot(areas, p.mean(axis=1))/total
            u = velocity[f]-(new[f]-old[f])/dt
            # Integral of (p-mean)*u.n. For a P1 triangle the mass
            # matrix is area/12 times (I + ones). Pressure and normal
            # velocity may be correlated even at zero net flow.
            weights = p-mean
            product = np.einsum("ij,ijk->ik", weights+weights.sum(axis=1, keepdims=True), u)
            row[key+"_area_m2"] = total
            row[key+"_pa"] = mean
            row[key+"_nonuniform_w"] = dot(normal, product).sum()/12.
        if not np.isfinite(list(row.values())).all():
            raise ValueError("non-finite cut integral")
        return row

    def step(self, old, new, velocity, dt):
        if (not np.isfinite(dt) or dt <= 0 or
                any(v.shape != self.shape or not np.isfinite(v).all() for v in (old, new, velocity))):
            raise ValueError("invalid accepted geometry or velocity")
        before = volume(old[self.tets])
        after = volume(new[self.tets])
        div = dt*divergence(new[self.tets], velocity[self.tets])
        values = {k: flux(old[f], new[f], velocity[f], dt) for k, f in self.faces.items()}
        # Positive entry and exit are both true to false. Walls use the
        # outward orientation of the cavity. Keep native transport untouched.
        entering, leaving = -values["entry"].relative, values["exit"].relative
        wall = values["wall"].relative
        dv = after-before
        balance = dv-entering+leaving+wall
        gcl = dv-sum(f.swept for f in values.values())
        geometry = dv-sum(f.mesh_end for f in values.values())
        tolerance = 2.e-11*max(before, after, abs(entering), abs(leaving),
                               sum(abs(f.spatial)+abs(f.swept) for f in values.values()))
        divergence_error = balance-geometry-div
        if not (abs(gcl) < tolerance and abs(divergence_error) < tolerance):
            raise ValueError("moving-volume geometric identity or divergence theorem failed")
        row = dict(volume_before_m3=before, volume_after_m3=after, dv_m3=dv, entry_m3=entering, exit_m3=leaving,
                   wall_m3=wall, residual_m3=balance, div_m3=div, geometry_m3=geometry, gcl_error_m3=gcl,
                   divergence_error_m3=divergence_error)
        for key, value in values.items():
            sign = -1 if key == "entry" else 1
            row[key+"_spatial_m3"] = sign*value.spatial
            row[key+"_mesh_end_m3"] = sign*value.mesh_end
            row[key+"_swept_m3"] = sign*value.swept
            nodes = np.unique(self.faces[key])
            slip = velocity[nodes]-(new[nodes]-old[nodes])/dt
            row[key+"_max_relative_m_s"] = np.linalg.norm(slip, axis=1).max(initial=0.)
        if not np.isfinite(list(row.values())).all():
            raise ValueError("non-finite control-volume integral")
        return row
