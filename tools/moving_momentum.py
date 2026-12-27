"""Test the open-patch x-momentum equation with two continuous P1 weights."""
import numpy as np

from moving_energy import gradient, map_cells, product
from moving_volume import area


class AxialTests:
    """The reference openings are axis-aligned boxes, directed along +x."""
    def __init__(self,patch,ref):
        self.patch = patch
        self.weights = {}
        cv = patch.cv
        for key,sign in (("entry",-1.),("exit",1.)):
            x = ref[cv.faces[key]]
            if np.ptp(x[:,:,0])>1.e-13 or not np.all(sign*area(x)[:,0]>0):
                raise ValueError("unsupported aperture orientation")
        if not cv.interior_nodes("entry") or not cv.interior_nodes("exit"):
            return
        y,z = ref[patch.ids,1:].T
        eta,xi = (2*(v-v.min())/np.ptp(v)-1. for v in (y,z))
        for key,values in (("flat",np.ones_like(y)),("parabolic",(1.-eta**2)*(1.-xi**2))):
            h = np.zeros(len(ref))
            h[patch.ids] = np.where(patch.wall,0.,values)
            if h.max()<=0:
                raise ValueError("zero axial test")
            self.weights[key] = h

    def terms(self,old,new,prior,current,gauged,dt,ports,momentum,extra):
        if not self.weights:
            return []
        patch = self.patch
        cells = patch.tets
        volume,mapping = map_cells(new[cells])
        u = current[cells]
        grad = gradient(mapping,u)
        conv = ((u-(new[cells]-old[cells])/dt)*grad[:,None,0,:]).sum(axis=2)
        unsteady = (u[:,:,0]-prior[cells,0])/dt
        p = gauged[cells].mean(axis=1)
        rate = grad[:,0,:]+grad[:,:,0]
        rows = []
        # A linear pressure in x must give the same pressure drop as the
        # two actual area averages, even when the patch extends into both
        # lumens. Match the axial first moment instead of dividing by the
        # cut area, which would include the additional support length.
        def centroid(side):
            face = new[patch.cv.faces[side]]
            weights = np.linalg.norm(area(face),axis=1)
            return weights@face[:,:,0].mean(axis=1)/weights.sum()

        gap = centroid("exit")-centroid("entry")
        for name,test in self.weights.items():
            phi = test[cells]
            grad_phi = gradient(mapping,phi[:,:,None])[:,0]
            cuts = []
            for side,sign in (("entry",-1.),("exit",1.)):
                f = patch.cv.faces[side]
                cuts.append(sign*(area(new[f])[:,0]@test[f].mean(axis=1)))
            weighted_area = .5*sum(cuts)
            support = volume@phi.mean(axis=1)
            if min(*cuts,gap,support)<=0 or not np.isfinite(weighted_area+gap+support):
                raise ValueError("invalid effective area")
            scale = support/gap

            def acceleration(a):
                return patch.rho*volume*product(phi[:,:,None],a[:,:,None])

            def pressure_units(force):
                return force.sum()/scale

            time = acceleration(unsteady)
            transport = acceleration(conv)
            shear = patch.mu*volume*(grad_phi*rate).sum(axis=1)
            stabilizer = (extra[:,:,0]*phi).sum(axis=1)
            residual = (momentum[:,:,0]*phi).sum(axis=1)
            driving = volume*p*grad_phi[:,0]
            balance = time+transport+shear+stabilizer-driving-residual
            if np.max(abs(balance))/scale>1.e-10:
                raise ValueError("axial test disagrees with integrated nodal forces")
            dp = ports["entry_pa"]-ports["exit_pa"]
            row = dict(weight=name,test_area_m2=weighted_area,support_m=support/weighted_area,gap_m=gap,
                       aperture_pa=dp,driving_pa=pressure_units(driving),
                       sampling_pa=dp-pressure_units(driving),free_residual_pa=pressure_units(residual))
            for key,term in (("unsteady",time),("transport",transport),("viscous",shear),
                             ("stabilization",stabilizer)):
                row[key+"_pa"] = pressure_units(term)
                row[key+"_inside_pa"] = pressure_units(term[:patch.inside])
            rows.append(row)
        return rows
