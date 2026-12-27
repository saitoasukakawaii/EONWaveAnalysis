"""Local P1 tetrahedron balance for the BE stabilization choices of the synthetic examples."""
import numpy as np

from moving_energy import map_cells
from moving_volume import dot

# Four-point degree-two rule, including the solver's quadrature of nonlinear subscales.
basis = np.full((4,4),(5.-np.sqrt(5.))/20.)+np.eye(4)/np.sqrt(5.)


def transpose(x):
    return x.swapaxes(-2,-1)


def local_forms(x,velocity,prior,mesh_speed,p,dt,rho,mu,model="svfsi_vms"):
    """Nodal momentum, pressure-test residual, and the momentum stabilization part."""
    volume, inverse = map_cells(x)
    g = transpose(np.concatenate((-inverse.sum(axis=2,keepdims=True),inverse),axis=2))
    grad = transpose(velocity)@g
    div = np.trace(grad,axis1=1,axis2=2)
    dp = (p[:,None,:]@g)[:,0]
    if model=="svfsi_vms":
        # The fourth reference vertex is the origin for this metric.
        metric = transpose(g[:,:3])@g[:,:3]
    elif model in ("regular_tet","symmetric_vms"):
        # All four hats, determinant matched to the reference simplex.
        metric = np.cbrt(.25)*(transpose(g)@g)
    else:
        raise ValueError("unknown stabilization model")
    trace = np.trace(metric,axis1=1,axis2=2)
    temporal = 4/dt**2
    diffusive = 36*(mu/rho)**2*(metric**2).sum(axis=(1,2))
    relative = basis@(velocity-mesh_speed)
    inertia = rho*(basis@((velocity-prior)/dt)+relative@transpose(grad))
    advective = ((relative@metric)*relative).sum(axis=-1)
    if model=="regular_tet":
        advective = advective.mean(axis=1,keepdims=True)
    inverse_tau = rho*np.sqrt(temporal+diffusive[:,None]+advective)
    sub = -(inertia+dp[:,None,:])/inverse_tau[:,:,None]
    tc = inverse_tau/trace[:,None]
    # SUPG/PSPG and grad-div are shared. The subgrid advection and
    # quadratic cross stress below are specific to the VMS formulation.
    correction = -rho*transpose(sub)@relative
    fine = np.zeros_like(volume)
    advection_work = 0.
    if model in ("svfsi_vms","symmetric_vms"):
        s2 = ((sub@metric)*sub).sum(axis=-1)
        tb = np.zeros_like(s2)
        np.divide(rho,np.sqrt(s2),out=tb,where=s2>1.e-24)
        du = sub@transpose(grad)
        correction += transpose(tb[:,:,None]*du-rho*sub)@sub
        advection_work = rho/4*(basis.T@du)
        fine = volume*(tb*(du**2).sum(axis=-1)).mean(axis=1)
    correction /= 4
    correction += (tc.mean(axis=1)*div)[:,None,None]*np.eye(3)
    extra = volume[:,None,None]*(advection_work+g@transpose(correction))
    stress = mu*(grad+transpose(grad))-p.mean(axis=1)[:,None,None]*np.eye(3)
    coarse = volume[:,None,None]*(basis.T@inertia/4+g@transpose(stress))
    # Pressure equation: integral N_a div u - grad N_a . u'.
    volume_term = np.broadcast_to((volume*div/4)[:,None],p.shape)
    continuity = volume_term-volume[:,None]*(g@sub.mean(axis=1)[:,:,None])[:,:,0]
    # Two nonnegative contributions to the work of the stabilization.
    grad_div = volume*tc.mean(axis=1)*div**2
    return coarse+extra,continuity,extra,grad_div,fine,volume_term


class WeakBalance:
    """Recover interface moments from the neighboring lumen only. No flux projection."""
    def __init__(self,cv,cells,labels,region,rho,mu,model="svfsi_vms"):
        if not (rho>0 and mu>0 and np.isfinite(rho+mu)):
            raise ValueError("invalid fluid parameters")
        self.rho,self.mu,self.model = rho,mu,model
        self.ids = np.unique(cv.tets)
        self.inside = len(cv.tets)
        self.nodes = len(self.ids)
        # Include full vertex stars, not only the immediate face neighbors.
        near = np.isin(cells,self.ids).any(axis=1) & (labels!=region)
        self.tets = np.vstack((cv.tets,cells[near]))
        self.entry,self.exit,self.wall = (np.isin(self.ids,cv.faces[k]) for k in ("entry","exit","wall"))
        if (np.any(self.entry & self.exit) or
                not np.array_equal(np.isin(self.ids,cells[near]),self.entry | self.exit)):
            raise ValueError("requires two disjoint cuts, with complete vertex stars")
        self.index = np.full(cv.shape[0],self.nodes,dtype=int)
        self.index[self.ids] = np.arange(self.nodes)
        self.local = self.index[self.tets]
        self.cv = cv

    def assemble(self,nodal,inside):
        subset = slice(None,self.inside) if inside else slice(self.inside,None)
        data = np.zeros((self.nodes+1,*nodal.shape[2:]))
        np.add.at(data,self.local[subset],nodal[subset])
        return data[:self.nodes]

    def budget(self,old,new,prior,current,pressure,dt,*,axial=None,terms=None):
        cv = self.cv
        ports = cv.cut_pressures(old,new,current,pressure,dt)
        if not (prior.shape==cv.shape and np.isfinite(prior).all()):
            raise ValueError("invalid velocity history")
        # Match the local pressure gauge of MovingEnergy. Its gradient
        # vanishes and internal-node reactions are unchanged.
        p = pressure-.5*(ports["entry_pa"]+ports["exit_pa"])
        t = self.tets
        v = current[self.ids]
        momentum,mass,extra,bulk,fine,volume_term = local_forms(
            new[t],current[t],prior[t],(new[t]-old[t])/dt,p[t],dt,self.rho,self.mu,self.model)
        if axial is not None:
            if axial.patch is not self or terms is None:
                raise ValueError("expected matching patch and axial terms")
            terms.extend(axial.terms(old,new,prior,current,p,dt,ports,momentum,extra))
        inner,outer = (self.assemble(momentum,side) for side in (True,False))
        free = ~self.wall
        # Force at a wall rim belongs to the wall. Free cut velocities are
        # tested against the *opposite* traction evaluated in the lumen.
        cut_work = -dot(outer[free],v[free]).sum()
        wall_work = dot(inner[self.wall],v[self.wall]).sum()
        residual_work = dot((inner+outer)[free],v[free]).sum()
        e_inner,e_outer = (self.assemble(extra,side) for side in (True,False))
        stabilizer = dot(e_inner,v).sum()
        p_inner,p_outer = (self.assemble(mass,side) for side in (True,False))
        vol_in,vol_out = (self.assemble(volume_term,side) for side in (True,False))
        # Pressure unknowns are free on the walls, including the rim.
        # Use exterior cells to infer the additive correction to the signed
        # volume at each cut. Positive in both cases is true to false.
        info = dict(patch_cells=len(t),free_nodes=int(free.sum()),
                    max_momentum_n=np.max(abs((inner+outer)[free]),initial=0.),
                    max_continuity_m3_s=np.max(abs(p_inner+p_outer)),
                    coarse_momentum_n=np.max(abs((inner+outer-e_inner-e_outer)[free]),initial=0.),
                    coarse_continuity_m3_s=np.max(abs(vol_in+vol_out)),
                    entry_outer_m3=-dt*p_outer[self.entry].sum(),
                    exit_outer_m3=dt*p_outer[self.exit].sum(),
                    entry_divergence_m3=-dt*vol_out[self.entry].sum(),
                    exit_divergence_m3=dt*vol_out[self.exit].sum(),
                    entry_inner_m3=dt*p_inner[self.entry].sum(),
                    exit_inner_m3=-dt*p_inner[self.exit].sum(),
                    mass_residual_m3=dt*(p_inner+p_outer).sum(),
                    weak_cut_w=cut_work,weak_wall_w=wall_work,free_residual_w=residual_work,
                    stabilization_w=stabilizer,grad_div_w=bulk[:self.inside].sum(),
                    fine_w=fine[:self.inside].sum(),pressure_test_w=(p_inner+p_outer)@p[self.ids])
        if not np.isfinite(list(info.values())).all():
            raise ValueError("nonfinite weak balance")
        return info
