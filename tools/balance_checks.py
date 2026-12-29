"""Common checks for eon-periodic nonlinear convergence and integrated equations."""
import math

from validate_graph9 import rows


def check_ports(out, count, kind, drop):
    """Check common-pressure work for the archived networks, independently of site selection."""
    data = rows(out/"balance_ports.csv")
    if (len(data) != count+1 or len({r["id"] for r in data}) != len(data)
            or data[0]["kind"] != "inlet" or any(r["kind"] != kind for r in data[1:])):
        raise ValueError("incomplete external ports")
    inlet, leaves = data[0], data[1:]
    for r in data:
        if (not all(math.isfinite(float(v)) for k, v in r.items() if k not in ("id", "kind") and v)
                or abs(float(r["total_w"])-float(r["static_w"])-float(r["kinetic_w"])) > 1.e-12):
            raise ValueError("invalid port power")
    for r in leaves:
        loss = float(r["series_w"])+float(r["distal_w"])
        if (min(float(r[k]) for k in ("series_w", "distal_w", "stored_j", "load_rms_pa")) < 0
                or abs(float(r["static_w"])-loss) > 1.e-10 or abs(float(r["load_residual_w"])) > 1.e-10
                or float(r["load_rms_pa"]) > 1.e-6):
            raise ValueError("terminal pressure or power mismatch")
    def total(name):
        return math.fsum(float(r[name]) for r in leaves)
    residual = float(inlet["total_w"])-total("total_w")-drop
    if abs(residual) > 1.e-8 or abs(float(inlet["mean_flow_m3_s"])-total("mean_flow_m3_s")) > 1.e-14:
        raise ValueError("external ports inconsistent with the tree")
    return dict(inlet_static_w=float(inlet["static_w"]), inlet_ac_w=float(inlet["static_ac_w"]),
                inlet_kinetic_w=float(inlet["kinetic_w"]), outlet_kinetic_w=total("kinetic_w"),
                outlet_ac_w=total("static_ac_w"), series_w=total("series_w"), distal_w=total("distal_w"),
                stored_j=total("stored_j"), max_load_rms_pa=max(float(r["load_rms_pa"]) for r in leaves),
                port_residual_w=residual)


def check_balance(out, count, tolerance):
    trace = rows(out/"balance_trace.csv")
    table = rows(out/"balance_budget.csv")
    if len(table) != count or len({r["id"] for r in table}) != count:
        raise ValueError("incomplete or duplicate balance budgets")
    if len(trace) < 2 or trace[-1]["stage"] != "verify":
        raise ValueError("missing verification")
    last, verified = trace[-2:]
    grid = int(trace[0]["product_samples"])
    for j, record in enumerate(trace[:-1], 1):
        samples = int(record["product_samples"])
        if not (record["stage"] == "iterate" and int(record["iteration"]) == j
                and samples in (grid, 2*grid) and record["panels"] == verified["panels"]
                and 0 <= float(record["relative_residual"]) < math.inf):
            raise ValueError("inconsistent iteration history")
        if samples != grid:
            if not float(trace[j-2]["doubled_residual"]) > tolerance:
                raise ValueError("grid promotion without a failed double-grid check")
            grid = samples
    if not (0 <= float(last["relative_residual"]) <= tolerance
            and 0 <= float(verified["relative_residual"]) <= tolerance
            and int(verified["product_samples"]) == 2*grid
            and verified["iteration"] == last["iteration"]
            and last["doubled_residual"] == verified["relative_residual"]):
        raise ValueError("failed doubled-grid verification")
    if any(not all(math.isfinite(float(x)) for k, x in r.items() if k != "id")
           or min(float(r[k]) for k in ("drag_w", "wall_w", "mass_rms_m3_s", "momentum_rms_pa",
                                        "speed_upper", "phase_bisections")) < 0 for r in table):
        raise ValueError("nonphysical budget")
    speed, radius = float(verified["max_speed_ratio"]), float(verified["min_radius_ratio"])
    lower = min(float(r["radius_lower"]) for r in table)
    upper = max(float(r["speed_upper"]) for r in table)
    if not (0 < lower <= radius+1.e-12 and 0 <= speed <= upper+1.e-12 and upper < 1):
        raise ValueError("invalid continuous-phase bounds")
    sums = {key: math.fsum(float(r[key]) for r in table)
            for key in ("port_drop_w", "drag_w", "wall_w", "projection_w", "residual_w")}
    return dict(iterations=len(trace)-1, initial_samples=int(trace[0]["product_samples"]),
                product_samples=grid, panels=int(verified["panels"]),
                residual=float(verified["relative_residual"]), min_radius_ratio=radius, max_speed_ratio=speed,
                radius_lower=lower, speed_upper=upper,
                phase_bisections=sum(int(r["phase_bisections"]) for r in table),
                max_mass_rms_m3_s=max(float(r["mass_rms_m3_s"]) for r in table),
                max_momentum_rms_pa=max(float(r["momentum_rms_pa"]) for r in table),
                max_abs_residual_w=max(abs(float(r["residual_w"])) for r in table), **sums)
