"""Independent exact controls for a moving opening with arbitrarily permuted faces."""
from itertools import permutations, product
from pathlib import Path
import sys

try:
    import numpy as np
except ImportError:
    print("The optional VTU integration test requires NumPy")
    raise SystemExit(77)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
from moving_volume import MovingVolume


def mesh(width=1):
    points = list(product(range(4), range(width+1), range(width+1)))
    cells, regions = [], []
    for x,y,z in product(range(3),range(width),range(width)):
        for axes in permutations(range(3)):
            vertex = [x, y, z]
            cell = [points.index(tuple(vertex))]
            for axis in axes:
                vertex[axis] += 1
                cell.append(points.index(tuple(vertex)))
            p = np.asarray(points)[cell]
            if np.linalg.det(p[1:]-p[0]) < 0:
                cell[1], cell[2] = cell[2], cell[1]
            cells.append(cell)
            regions.append([0, 2, 1][x])
    rng = np.random.default_rng(133)
    order = rng.permutation(len(cells))
    return np.array(points, float), np.array(cells)[order], np.array(regions)[order]


def close(value, expected):
    if not abs(value-expected) < 1e-13:
        raise ValueError(f"expected {expected}, got {value}")


def rejects(f):
    try:
        f()
    except ValueError:
        return
    raise ValueError("invalid geometry accepted")


points, cells, labels = mesh()
gate = MovingVolume(points, cells, labels, 2)
records = [(*f, gate.owner[tuple(sorted(f))]) for f in gate.faces["entry"]]
gate.verify_tag("entry", records)
rejects(lambda: gate.verify_tag("exit", records))
rejects(lambda: gate.verify_tag("entry", records[:1]))
rejects(lambda: gate.verify_tag("entry", [*records, records[0]]))
rejects(lambda: MovingVolume(points, cells, labels, 7))
rejects(lambda: MovingVolume(points, cells, labels, 2, inlet=0, outlet=0))
rejects(lambda: gate.step(points, -points, points, .1))
rejects(lambda: gate.step(points, points, points, 0.))
rejects(lambda: gate.step(points, points, points*np.nan, .1))

# Mesh and fluid share the same arbitrary translation. Superpose a
# prescribed relative plug flow, including a completely impermeable state.
dt = .25
shift = np.array([.125, -.5, .25])
for q in [0., 2.75, -1.25]:
    u = (shift/dt+[q, 0, 0])+np.zeros_like(points)
    r = gate.step(points, points+shift, u, dt)
    for key in ("entry_m3", "exit_m3"):
        close(r[key], dt*q)
    for key in ("gcl_error_m3", "divergence_error_m3", "wall_m3", "residual_m3", "dv_m3"):
        close(r[key], 0.)
    close(r["entry_swept_m3"], shift[0])
    close(r["entry_spatial_m3"], shift[0]+dt*q)
    close(r["exit_swept_m3"], shift[0])

# The analytic mesh sweep differs from the BE end-area displacement
# under isotropic expansion. Following the mesh gives zero relative
# flux, while the velocity field has a known, nonzero divergence.
ratio = 1.25
out = points*ratio
r = gate.step(points, out, (out-points)/dt, dt)
close(r["dv_m3"], ratio**3-1)
close(r["div_m3"], 3*ratio**2*(ratio-1))
close(r["geometry_m3"], ratio**3-1-3*ratio**2*(ratio-1))
close(r["residual_m3"], ratio**3-1)
for key in ("entry_m3", "exit_m3", "wall_m3", "gcl_error_m3", "divergence_error_m3"):
    close(r[key], 0.)
# A spatially linear shear should integrate to the area times its centroid value.
u = np.zeros_like(points)
u[:, 0] = 2+3*points[:, 1]-5*points[:, 2]
r = gate.step(points, points, u, dt)
close(r["entry_m3"], dt)
close(r["exit_m3"], dt)
close(r["div_m3"], 0.)

# Pressure and velocity vary across both cuts. The correction to the
# product of the two means is (3 - 2*5) times variance(y), or -7/12 W.
p = 100+4*points[:, 0]+points[:, 1]+2*points[:, 2]
for x, vel in [(points, u), (points+shift, u+shift/dt)]:
    v = gate.cut_pressures(points, x, vel, p, dt)
    for face, mean in (("entry", 105.5), ("exit", 109.5)):
        close(v[face+"_area_m2"], 1.)
        close(v[face+"_pa"], mean)
        close(v[face+"_nonuniform_w"], -7./12)
    v = gate.cut_pressures(points, x, vel, np.full_like(p, 200.), dt)
    close(v["entry_nonuniform_w"], 0.)
    close(v["exit_nonuniform_w"], 0.)
rejects(lambda: gate.cut_pressures(points, points, u, p[:-1], dt))

# Work-energy checks use P1 fields but no reconstructed face velocity.
from moving_energy import MovingEnergy

energy = MovingEnergy(gate, cells, 2., .1)
zero = np.zeros_like(points)
constant = np.full(len(points), 300.)
rejects(lambda: MovingEnergy(gate, cells, -1., 0.))
rejects(lambda: energy.budget(points, points, zero[:-1], zero, constant, dt))
# Uniform x acceleration exactly supported by the imposed pressure gradient.
for delta in (np.zeros(3), shift):
    old = zero+[.25, 0., 0.]
    now = zero+[.75, 0., 0.]
    f = energy.budget(points, points+delta, old, now, 1024.-4.*points[:, 0], dt)
    close(f["storage_w"], 2.)
    close(f["be_w"], 1.)
    close(f["relative_cut_w"], 4.*(.75-delta[0]/dt))
    close(f["mesh_pressure_w"], 4.*delta[0]/dt)
    for k in ("imbalance_w", "viscous_w", "geometry_w", "advective_w", "traction_jump_w"):
        close(f[k], 0.)
# Couette flow, no pressure gradient. Viscous work at the moving top
# equals the volume integral of 2 mu D:D.
linear = zero.copy()
linear[:, 0] = 3.*points[:, 1]
f = energy.budget(points, points, linear, linear, constant, dt)
close(f["kinetic_after_j"], 3.)
close(f["viscous_w"], .9)
close(f["traction_wall_w"], .9)
close(f["imbalance_w"], 0.)
# Expanding cube with a spatially uniform velocity. Its Eulerian kinetic
# energy storage is exactly offset by motion of the boundary and the
# BE geometry term. A finite, nonzero velocity divergence is tested next.
uniform = zero+[1., 0., 0.]
f = energy.budget(points, out, uniform, uniform, constant, dt)
close(f["storage_w"], (ratio**3-1)/dt)
close(f["advective_w"], -3*ratio**2*(ratio-1)/dt)
close(f["geometry_w"], -f["storage_w"]-f["advective_w"])
close(f["imbalance_w"], 0.)
# u=(x,0,0), pressure=0. On [1,2] the end flux difference is 2^3-1^3.
stretched = zero.copy()
stretched[:, 0] = points[:, 0]
f = energy.budget(points, points, stretched, stretched, constant, dt)
close(f["advective_w"], 7.)
close(f["div_kinetic_w"], 7./3.)
close(f["viscous_w"], .2)
close(f["traction_cut_w"], .2)
close(f["imbalance_w"], 14./3.)
# Discontinuous piecewise gradient, moving boundaries and a general
# cubic flux. Compare all budget entries under a pressure datum change.
rng = np.random.default_rng(428)
random = rng.normal(size=points.shape)
move = points+rng.normal(size=points.shape)*.01
f = energy.budget(points, move, zero, random, p, dt)
g = energy.budget(points, move, zero, random, p+256, dt)
assert abs(f["traction_jump_w"]) > 1.e-4
for key in f:
    if not abs(f[key]-g[key]) < 1.e-11:
        raise ValueError("pressure datum changed "+key)
for key in ("inertia_check_w", "pressure_check_w"):
    close(f[key], 0.)

# Local weak moments. A unit reference tet with origin at the fourth
# vertex has identity metric. With constant pressure gradient g, zero
# velocity, the fine velocity is -tau*g. Test all four pressure rows.
from moving_weak import WeakBalance, local_forms
from moving_momentum import AxialTests

tet = np.array([[[0.,1.,0.],[1.,0.,0.],[0.,0.,1.],[0.,0.,0.]]])
grad_n = tet[0].copy()
grad_n[-1] = -1.
g0 = np.array([.7,-.2,1.5])
rest = np.zeros_like(tet)
rho, mu = 2., .1
mom,cont,extra,bulk,fine,vol = local_forms(tet,rest,rest,rest,tet@g0,dt,rho,mu)
tau = 1/(rho*np.sqrt(4/dt**2+108*(mu/rho)**2))
np.testing.assert_allclose(cont[0],tau/6*(grad_n@g0),atol=1.e-15)
np.testing.assert_allclose(extra[0],-rho*tau**2/6*grad_n@np.outer(g0,g0),atol=1.e-15)
close(np.max(abs(vol)),0.)
close(bulk[0]+fine[0],0.)
# Exactly balanced acceleration eliminates both the subgrid velocity and
# its pressure stabilization, even with arbitrary mesh translation.
prior = rest+dt*g0/rho
mom,cont,extra,*_ = local_forms(tet,rest,prior,rest+.3,tet@g0,dt,rho,mu)
close(np.max(abs(cont)),0.)
close(np.max(abs(extra)),0.)
np.testing.assert_allclose(mom[0].sum(axis=0),-g0/6,atol=1.e-15)

weak = WeakBalance(gate,cells,labels,2,rho,mu)
assert not AxialTests(weak,points).weights
constant_flow = zero+[1.,0.,0.]
uniform = weak.budget(points,points,constant_flow,constant_flow,constant,dt)
assert uniform["free_nodes"]==0 and uniform["patch_cells"]==18
for k in ("max_continuity_m3_s","entry_outer_m3","exit_outer_m3","stabilization_w","weak_wall_w"):
    close(uniform[k],0.)
rejects(lambda: weak.budget(points,points,zero[:-1],zero,constant,dt))
# On a general non-solution the interface residual must be kept. Compare
# pressure gauge shifts, mass and work identities against volume integrals.
w = weak.budget(points,move,zero,random,p,dt)
w2 = weak.budget(points,move,zero,random,p+256,dt)
for k in w:
    if not abs(w[k]-w2[k])<1.e-10:
        raise ValueError("datum-dependent term "+k)
step = gate.step(points,move,random,dt)
close(step["div_m3"]-w["entry_outer_m3"]+w["exit_outer_m3"],w["mass_residual_m3"])
tr = sum(f[k+"_w"] for k in ("relative_cut","relative_wall","mesh_pressure","traction_cut","traction_wall"))
close(f["imbalance_w"]+tr+w["stabilization_w"],w["weak_cut_w"]+w["weak_wall_w"]+w["free_residual_w"])

# Free aperture nodes, a pressure-driven exact acceleration and complete
# vertex stars on each side. Each interior hat integrates to one.
grid,cells,labels = mesh(2)
patch = WeakBalance(MovingVolume(grid,cells,labels,2),cells,labels,2,rho,mu)
before = np.zeros_like(grid)+[.25,0.,0.]
after = np.zeros_like(grid)+[.75,0.,0.]
pressure = 300.-4.*grid[:,0]
balance = patch.budget(grid,grid,before,after,pressure,dt)
assert balance["free_nodes"]==2
for k in ("max_continuity_m3_s","max_momentum_n","free_residual_w","stabilization_w"):
    close(balance[k],0.)
close(balance["weak_cut_w"],3.)
close(balance["weak_wall_w"],9.)
tests = AxialTests(patch,grid)
for change in (0.,1.e3):
    terms = []
    patch.budget(grid,grid,before,after,pressure+change,dt,axial=tests,terms=terms)
    assert len(terms)==2
    for result in terms:
        close(result["gap_m"],1.)
        close(result["support_m"],2.)
        close(result["test_area_m2"],1.)
        close(result["unsteady_pa"],4.)
        close(result["unsteady_inside_pa"],2.)
        close(result["driving_pa"],4.)
        close(result["aperture_pa"],4.)
        for k in ("free_residual_pa","sampling_pa","viscous_pa","transport_pa","stabilization_pa"):
            close(result[k],0.)
wrong = patch.budget(grid,grid,before,after,pressure*.8,dt)
assert wrong["max_momentum_n"]>.1 and abs(wrong["free_residual_w"])>.1

# Independently vary the fourth reference vertex without altering the
# signed geometry. Return nodal rows to the same physical order.
t = cells[:18]
velocity = rng.normal(size=grid.shape)
pressure = rng.normal(size=len(grid))

def permuted(order,model):
    v = t[:,order]
    fields = local_forms(grid[v],velocity[v],before[v],after[v],pressure[v],dt,rho,mu,model)
    return [field[:,np.argsort(order)] for field in fields[:3]]

for model in ("svfsi_vms","regular_tet","symmetric_vms"):
    original = permuted([0,1,2,3],model)
    same = permuted([1,2,0,3],model)
    other = permuted([3,2,1,0],model)
    for a,b,c in zip(original,same,other):
        np.testing.assert_allclose(a,b,atol=1.e-13)
        if model=="svfsi_vms":
            assert np.max(abs(a-c))>1.e-5
        else:
            np.testing.assert_allclose(a,c,atol=1.e-13)
