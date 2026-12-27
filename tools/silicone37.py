"""Shared 2011 Table 2 discretization for steady and transient experiments."""
import math


def mesh(dest, n, vessels, rho, *, split_all=False):
    if n < 1 or n % 2 != 1:
        raise ValueError("an odd number of pieces is needed for midpoint sampling")
    folder = dest/str(n)
    folder.mkdir()
    ends, midpoints = {"0":"in"}, {}
    with (folder/"graph.csv").open("w") as g, (folder/"walls.csv").open("w") as w, (folder/"r.csv").open("w") as r:
        print("id,from,to,length_m,area_m2,c_m_s,c_source,r_from,r_to", file=g)
        print("id,wall_time_s", file=w)
        print("id,r_pa_s_m3", file=r)
        for v in vessels:
            i, parent = v["id"], ends[v["parent"]]
            rin, rout = float(v["r_in_mm"])*.001, float(v["r_out_mm"])*.001
            count = n if split_all or rin!=rout else 1
            for j in range(count):
                name = f"{i}_{j+1}"
                fraction = (j+.5)/count
                radius = rin+fraction*(rout-rin)
                # Interpolate c0^2*r (constant in an ideal tube of uniform thickness).
                a = rin*float(v["c_in_m_s"])**2
                b = rout*float(v["c_out_m_s"])**2
                c2 = (a+fraction*(b-a))/radius
                area = math.pi*radius**2
                tau = float(v["gamma_pa_s_m"])/(rho*c2*math.sqrt(area))
                if not .0022 < tau < .0028:
                    raise ValueError("check Gamma, c and radius units for "+i)
                print(name, parent, name, .001*float(v["length_mm"])/count, area,
                      math.sqrt(c2), "Alastruey2011-Table2", "", "", sep=",", file=g)
                print(name, tau, sep=",", file=w)
                if j==count//2:
                    midpoints[name] = i
                parent = name
            ends[i] = parent
            if v["r_gpa_s_m3"]:
                print(parent, 1e9*float(v["r_gpa_s_m3"]), sep=",", file=r)
    loads = {ends[v["id"]]:1e9*float(v["r_gpa_s_m3"]) for v in vessels if v["r_gpa_s_m3"]}
    return folder, midpoints, loads
