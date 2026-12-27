"""Mechanical energy of P1 fields on a moving Tet4 control volume, in SI."""
from itertools import combinations

import numpy as np

from moving_volume import area, dot


def product(a, b):
    """Exact average of the inner product of two P1 fields on a simplex."""
    m = a.shape[1]
    return (dot(a.sum(axis=1), b.sum(axis=1))+np.einsum("ijk,ijk->i", a, b))/(m*(m+1))


def cubic(normal, u, relative):
    """Integrate |u|^2 (u-w).n with the cubic triangle rule."""
    def evaluate(a, b):
        return dot(a, a)*dot(normal, b)

    su, sv = u.sum(axis=1), relative.sum(axis=1)
    result = -27.*evaluate(su/3, sv/3)
    for i in range(3):
        result += 25.*evaluate((su+2*u[:, i])/5, (sv+2*relative[:, i])/5)
    return result.sum()/48


def map_cells(x):
    transform = x[:, 1:]-x[:, :1]
    jac = np.linalg.det(transform)
    if not np.all(jac > 0):
        raise ValueError("nonpositive tetrahedral volume")
    return jac/6, np.linalg.inv(transform)


def gradient(mapping, values):
    # Row j is the spatial gradient of component j.
    return (mapping@(values[:, 1:]-values[:, :1])).transpose(0, 2, 1)


def strain(grad):
    return .5*(grad+grad.transpose(0, 2, 1))


class MovingEnergy:
    """The outside cut stress is an alternative trace, not blended with the inside value."""
    def __init__(self, volume, cells, rho, mu):
        if not (rho > 0 and mu >= 0 and np.isfinite(rho+mu)):
            raise ValueError("invalid fluid")
        self.rho, self.mu, self.cv = rho, mu, volume
        # Find the inner and outer adjacent tets for each oriented cut,
        # including walls with a single owner. Save only the rows we need.
        self.faces = np.concatenate([volume.faces[k] for k in ("entry", "exit", "wall")])
        n = len(volume.faces["entry"])+len(volume.faces["exit"])
        self.cut = slice(0, n)
        self.wall = slice(n, None)
        owners = {tuple(sorted(face)): [] for face in self.faces}
        inside = {tuple(sorted(tet)): i for i, tet in enumerate(volume.tets)}
        for tet in cells:
            for f in combinations(sorted(tet), 3):
                if f in owners:
                    owners[f].append(tet)
        inner, outer = [], []
        for i, face in enumerate(self.faces):
            adj = owners[tuple(sorted(face))]
            local = [inside[tuple(sorted(v))] for v in adj if tuple(sorted(v)) in inside]
            if len(local) != 1 or len(adj) != (2 if i < n else 1):
                raise ValueError("inconsistent control volume faces")
            inner.append(local[0])
            if i < n:
                outer.append(next(v for v in adj if tuple(sorted(v)) not in inside))
        self.inner, self.outer = np.asarray(inner), np.asarray(outer)

    def budget(self, old, new, prior, current, pressure, dt):
        cv, rho, mu = self.cv, self.rho, self.mu
        if not (prior.shape == cv.shape and np.isfinite(prior).all()):
            raise ValueError("invalid prior velocity")
        ports = cv.cut_pressures(old, new, current, pressure, dt)
        # A spatially uniform reference pressure can be chosen each step.
        # Subtract it from both the face work and the p div(u) integral.
        p = pressure-.5*(ports["entry_pa"]+ports["exit_pa"])
        w = (new-old)/dt
        t = cv.tets
        v0, _ = map_cells(old[t])
        v1, mapping = map_cells(new[t])
        u0, u = prior[t], current[t]
        du = u-u0
        grad = gradient(mapping, u)
        grad_p = gradient(mapping, p[t][:, :, None])[:, 0]
        div = np.trace(grad, axis1=1, axis2=2)
        mesh_div = np.trace(gradient(mapping, w[t]), axis1=1, axis2=2)
        rate = strain(grad)
        k0, k1 = .5*rho*product(u0, u0), .5*rho*product(u, u)
        storage = (v1@k1-v0@k0)/dt
        be = .5*rho*(v1@product(du, du))/dt
        dissipation = 2*mu*(v1@np.einsum("ijk,ijk->i", rate, rate))
        geometry = (v0-v1)@k0/dt+v1@(k1*mesh_div)
        div_k = v1@(k1*div)
        div_p = v1@(p[t].mean(axis=1)*div)

        faces = self.faces
        n = area(new[faces])
        u_face, w_face = current[faces], w[faces]
        relative = u_face-w_face
        p_face = p[faces][:, :, None]
        pressure_relative = -product(p_face, (relative*n[:, None, :]).sum(axis=2, keepdims=True))
        pressure_mesh = -product(p_face, (w_face*n[:, None, :]).sum(axis=2, keepdims=True))
        advective = .5*rho*cubic(n, u_face, relative)
        # Newtonian traction estimated from each side of the cut.
        u_avg = u_face.mean(axis=1)
        shear = 2*mu*np.einsum("ij,ijk,ik->i", u_avg, rate[self.inner], n)
        outside_rate = strain(gradient(map_cells(new[self.outer])[1], current[self.outer]))
        alternative = 2*mu*np.einsum("ij,ijk,ik->", u_avg[self.cut], outside_rate, n[self.cut])
        stress_jump = alternative-shear[self.cut].sum()
        # Check both integrations by parts without using any surface
        # values in the second evaluation. No estimate of VMS terms.
        conv = np.einsum("ijk,imk->imj", grad, u-w[t])
        direct = rho*(v1@product(u, du/dt+conv))
        gradient_power = v1@dot(u.mean(axis=1), grad_p)
        inertia = storage+be+geometry+advective-div_k
        pressure_power = pressure_relative.sum()+pressure_mesh.sum()+div_p
        imbalance = inertia-pressure_power+dissipation-shear.sum()
        result = dict(kinetic_before_j=v0@k0, kinetic_after_j=v1@k1, storage_w=storage, be_w=be,
                      geometry_w=geometry, advective_w=advective, div_kinetic_w=div_k, div_pressure_w=div_p,
                      relative_cut_w=pressure_relative[self.cut].sum(), relative_wall_w=pressure_relative[self.wall].sum(),
                      mesh_pressure_w=pressure_mesh.sum(), viscous_w=dissipation, traction_cut_w=shear[self.cut].sum(),
                      traction_wall_w=shear[self.wall].sum(), traction_jump_w=stress_jump, imbalance_w=imbalance,
                      inertia_check_w=direct-inertia, pressure_check_w=gradient_power+pressure_power)
        scale = max(abs(v) for k, v in result.items() if k.endswith("_w"))
        scale = max(scale, (v1@k1+v0@k0)/dt)
        if (not np.isfinite(list(result.values())).all() or
                max(abs(result[k]) for k in ("inertia_check_w", "pressure_check_w")) > 1.e-9*scale+1.e-20):
            raise ValueError("inconsistent integration of moving-volume energy")
        return result
