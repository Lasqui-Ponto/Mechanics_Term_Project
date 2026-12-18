"""Reproduce the generalized theorem, literature comparison and stability audit.

Run after run_crossover, from the repository root: python -m Thin_Shell_Study.run_reversal
"""
from __future__ import annotations

import csv
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from .crossover import (ExteriorGrid, charges, interior_root, radial_curve, radial_prediction,
                        sampled_reversals)
from .reversal import (PowerSphere, bch, bch_leading, error_crossing, force_kernel, lbu,
                       limiting_radius, power_force, thin_pairs)
from .run_study import SCAN_FILE, load_scan
from .thin_shell_model import ThinShellPoint, q_point_matched_shell, q_thin_shell, solve_charge

RESULTS = Path(__file__).resolve().parent / "results"
OUTPUT = RESULTS / "reversal"
RADII = np.geomspace(1.02, 20., 301)
POWERS = (.5, 1., 2., 4.)
PAIRS = {"ms_as": ("ms", "as"), "ms_pv": ("ms", "pv"), "as_pv": ("as", "pv"),
         "lbu_bch": ("lbu", "bch"), "lbu_lead": ("lbu", "lead"),
         "kw_bch": ("kw", "bch"), "lbu_pv": ("lbu", "pv"), "ms_bch": ("ms", "bch")}


def write_table(name, rows):
    with (OUTPUT/name).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def gate_points(scan):
    def middle(a):
        return np.sqrt(a[:-1]*a[1:])

    for kind in ("grid", "midpoints"):
        d, m = scan["densities"], scan["mus"]
        if kind == "midpoints":
            d, m = middle(d), middle(m)
        for delta, mu in product(d, m):
            p = ThinShellPoint(float(delta), float(mu))
            if p.epsilon < .1 and p.mu_in > 10 and mu < .035:
                yield kind, p


def literature(kind, p):
    """Use actual published profiles and separate controls, all at n=1."""
    tb, qb = bch(p)
    tl, ql = lbu(p)
    ms, active = charges(p)
    q = dict(ms=ms, pv=q_point_matched_shell(p), bch=qb, lbu=ql,
             lead=bch_leading(p), kw=q_thin_shell(p))
    q["as"] = active
    row = dict(sample=kind, delta=p.density_contrast, mu=p.mu_out, eps=p.epsilon,
               u_core=p.phi_core_ratio, mu_in=p.mu_in, t_bch=tb, t_lbu=tl)
    if not (ql > qb and tb > 0 and tl > 0):
        raise ArithmeticError("unexpected branch or ordering; review comparison")
    reference = solve_charge(p, x_max=10/p.mu_out, tol=2.e-6, mesh_points=520,
                             max_nodes=120_000).direct_force_ratio
    fine = solve_charge(p, x_max=16/p.mu_out, tol=2.e-7, mesh_points=720,
                        max_nodes=120_000).direct_force_ratio
    for name, amplitude in q.items():
        row["q_"+name] = amplitude
        for x, label in ((1.5, "near"), (20., "far")):
            row[f"{name}_{label}_pct"] = 100*(amplitude*force_kernel(p, x)/fine(x)-1)
    for label, (first, second) in PAIRS.items():
        pair = sorted((q[first], q[second]), reverse=True)
        row[label+"_x"] = error_crossing(p, fine, pair)
    pair = (ql, qb)
    row["base_x"] = error_crossing(p, reference, pair)
    row["fem_x"] = radial_prediction(p, cells=4096, pair=pair)
    row["fem_coarse_x"] = radial_prediction(p, cells=2048, pair=pair)
    row["delta_mid_pct"] = 100*((ql+qb)/(ms+active)-1)
    return row


def power_row(n, delta, mu):
    p = PowerSphere(delta, mu, n=n)
    pair = charges(p)
    direct = power_force(p, tol=2.e-8)
    charge = direct(RADII)/force_kernel(p, RADII)
    advantage = abs(pair[1]/charge-1) - abs(pair[0]/charge-1)
    forward, backward = sampled_reversals(advantage)
    root = error_crossing(p, direct, pair)
    steps = np.diff(charge)/charge[:-1]
    return dict(n=n, delta=delta, mu=mu, q_high=pair[0], q_low=pair[1],
                q_left=charge[0], q_right=charge[-1], increases=int(sum(steps > 0)),
                max_increase=float(max(0., steps.max())), forward=int(forward),
                backward=int(backward), reference_x=root, fem_x=radial_prediction(p, 2048),
                coarse_x=radial_prediction(p, 1024))


def agreement(rows, key, ref):
    common = [100*abs(r[key]/r[ref]-1) for r in rows if r[key] and r[ref]]
    return dict(both=len(common), missed=sum(bool(r[ref]) and not r[key] for r in rows),
                extra=sum(bool(r[key]) and not r[ref] for r in rows),
                median_pct=float(np.median(common)) if common else None,
                max_pct=max(common, default=None))


def stats(values):
    return dict(min=float(np.min(values)), median=float(np.median(values)), max=float(np.max(values)))


def lit_metrics(rows):
    ref = "lbu_bch_x"
    compare = {k: agreement(rows, k, ref) for k in
               ("base_x", "fem_coarse_x", "fem_x", "ms_as_x", "ms_pv_x")}
    return dict(count=len(rows), crossings={k: sum(r[k+"_x"] is not None for r in rows)
                                           for k in PAIRS},
                distances=stats([r[ref] for r in rows if r[ref]]),
                shift_pct=stats([100*(r[ref]/r["ms_as_x"]-1) for r in rows
                                 if r[ref] and r["ms_as_x"]]),
                mid_shift_pct=stats([r["delta_mid_pct"] for r in rows]),
                pv_vs_as=agreement(rows, "ms_pv_x", "ms_as_x"),
                compare=compare, signed_pct={name: stats([r[name] for r in rows])
                                            for name in rows[0] if name.endswith(("_near_pct", "_far_pct"))})


def power_metrics(rows):
    return dict(count=len(rows), reversals=sum(r["forward"] for r in rows),
                reverse=sum(r["backward"] for r in rows),
                multiple=sum(r["forward"]+r["backward"] > 1 for r in rows),
                steps=(len(RADII)-1)*len(rows), increases=sum(r["increases"] for r in rows),
                max_increase=max(r["max_increase"] for r in rows),
                fine=agreement(rows, "fem_x", "reference_x"),
                coarse=agreement(rows, "coarse_x", "reference_x"))


def controls(scan):
    """Compare MS, PV and AS on the saved gradients only, outside the cuts too."""
    x, mu = scan["probe_radii"], scan["mu_grid"][..., None]
    local = scan["alpha_direct"]/(2*(1+mu*x)*np.exp(-mu*(x-1)))
    ms, active, pv = (scan[k] for k in ("q_ms", "q_yms", "q_point_ms"))
    flags = {}
    for name, high, low in (("ms_as", ms, active), ("ms_pv", ms, pv), ("as_pv", active, pv)):
        advantage = abs(low[..., None]/local-1)-abs(high[..., None]/local-1)
        fwd, rev = sampled_reversals(advantage)
        if np.any(high <= low) or np.any(fwd > 1) or np.any(rev):
            raise ArithmeticError("unexpected control order or multiple crossings")
        flags[name] = fwd
    rows = [dict(delta=scan["density_grid"][idx], mu=scan["mu_grid"][idx],
                 as_pv_gap_pct=100*(active[idx]/pv[idx]-1),
                 **{k: int(v[idx]) for k, v in flags.items()})
            for idx in np.ndindex(ms.shape)]
    write_table("controls.csv", rows)
    return dict(count=len(rows), crossings={k: int(v.sum()) for k, v in flags.items()},
                changed=int(np.sum(flags["ms_as"] != flags["ms_pv"])),
                min_as_pv_gap_pct=min(r["as_pv_gap_pct"] for r in rows if r["as_pv"]))


def primary():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    scan = load_scan()
    literature_rows = [literature(kind, p) for kind, p in gate_points(scan)]
    write_table("literature.csv", literature_rows)
    lit = {kind: lit_metrics([r for r in literature_rows if r["sample"] == kind])
           for kind in ("grid", "midpoints")}
    print("Literature:", [(k, v["crossings"], v["shift_pct"]) for k, v in lit.items()],
          flush=True)
    power = [power_row(n, d, m) for n, d, m in
             product(POWERS, (1.e2, 1.e3, 1.e4, 1.e5), (.01, .03, .1, .2, .3))]
    write_table("powers.csv", power)
    results = {str(n): power_metrics([r for r in power if r["n"] == n]) for n in POWERS}
    results["all"] = power_metrics(power)
    print("Powers:", results["all"], flush=True)
    return lit, results, controls(scan)

def audit_row(sample, record):
    p = ThinShellPoint(float(record["delta"]), float(record["mu"]))
    alpha = float(record["alpha_20"])
    grid = ExteriorGrid(p, alpha)
    m, q = grid.contraction()
    _, q2 = ExteriorGrid(p, alpha, left=2.).contraction()
    root, kappa, increment = grid.iterate(tangent=True)
    prior = float(record["anchored_x"]) if record["anchored_x"] else None
    if root != prior and (not root or not prior or abs(prior-root) > 1.e-8):
        raise ArithmeticError("inconsistent anchor input or stale predictor")
    fd = None
    if root:
        step = 1.e-7
        lo, hi = (ExteriorGrid(p, alpha*(1+sign*step)).iterate()[0] for sign in (-1, 1))
        if lo and hi:
            fd = abs(hi-lo)/(2*step*root)
    return dict(sample=sample, delta=p.density_contrast, mu=p.mu_out, alpha_20=alpha,
                box=m, contraction=q, contraction_from_2=q2,
                last_increment=increment, bound_h=None if q is None else q*increment/(1-q),
                anchor_x=root, kappa=kappa, finite_difference=fd,
                fd_relative=None if fd is None else abs(fd/kappa-1))


def stability():
    audit, metrics = [], {}
    for sample in ("grid", "off_grid"):
        path = RESULTS/"crossover"/f"{sample}.csv"
        with path.open(encoding="utf-8") as f:
            rows = [audit_row(sample, r) for r in csv.DictReader(f)]
        audit.extend(rows)
        good = [r for r in rows if r["contraction"] is not None]
        roots = [r for r in rows if r["anchor_x"]]
        metrics[sample] = dict(input_sha256=hashlib.sha256(path.read_text(encoding="utf-8").encode()).hexdigest(),
                               total=len(rows), box=len(good),
                               box2=sum(r["contraction_from_2"] is not None for r in rows),
                               root_count=len(roots),
                               box_at_root=sum(r["anchor_x"] is not None for r in good),
                               q=stats([r["contraction"] for r in good]),
                               bound_h=stats([r["bound_h"] for r in good]),
                               kappa=stats([r["kappa"] for r in roots]),
                               fd_count=sum(bool(r["finite_difference"]) for r in roots),
                               fd_rel=stats([r["fd_relative"] for r in roots
                                             if r["fd_relative"] is not None]))
    write_table("anchor.csv", audit)
    return metrics


def extension():
    """Keep the same inequalities, but go outside the original density range."""
    rows = []
    for d, m in product((1.e6, 1.e7, 1.e8), (.006, .01, .02, .03)):
        p = PowerSphere(d, m)
        direct = power_force(p, tol=2.e-7)
        right = 6/m
        ms_as, pair = thin_pairs(p)
        rows.append(dict(delta=d, mu=m, eps=p.epsilon, right=right,
                         ms_as_x=error_crossing(p, direct, ms_as),
                         ms_as_long_x=error_crossing(p, direct, ms_as, right=right),
                         lbu_bch_x=error_crossing(p, direct, pair),
                         long_x=error_crossing(p, direct, pair, right=right),
                         fem_x=radial_prediction(p, cells=8192, pair=pair, right=right)))
    write_table("extended.csv", rows)
    return dict(count=len(rows), short=sum(r["lbu_bch_x"] is not None for r in rows),
                distance=stats([r["long_x"] for r in rows if r["long_x"]]),
                fem=agreement(rows, "fem_x", "long_x"))


def dense_limit():
    z = limiting_radius()
    rows = []
    for mu in (.03, .02, .01, .006, .003, .001, .0003, .0001):
        p = PowerSphere(mu**-4, mu)
        right = 6/mu
        pairs = dict(zip(("ms_as", "lbu_bch"), thin_pairs(p)))
        row = dict(mu=mu, delta=p.density_contrast, limit=z)
        for mesh, count in (("coarse", 65536), ("fine", 131072)):
            x, q = radial_curve(p, count, 12/mu)
            for label, pair in pairs.items():
                mid = sum(pair)/2
                r = interior_root(lambda t: np.interp(t, x, q)-mid, 1.02, right)
                if r is None:
                    raise ArithmeticError("no crossing on the asymptotic path")
                row[f"{label}_{mesh}_z"] = mu*r
        # Only use collocation where the rapidly thinning layer is resolved.
        direct = power_force(p, tol=2.e-7) if mu >= .006 else None
        for label, pair in pairs.items():
            fine = row[f"{label}_fine_z"]
            row[f"{label}_reference_z"] = (None if direct is None else
                                           mu*error_crossing(p, direct, pair, right=right))
            row[f"{label}_prediction_pct"] = 100*(z/fine-1)
            row[f"{label}_mesh_pct"] = 100*abs(row[f"{label}_coarse_z"]/fine-1)
        rows.append(row)
    write_table("limit.csv", rows)
    return dict(z=z, last=rows[-1],
                max_mesh_pct=max(r[f"{label}_mesh_pct"] for label in pairs for r in rows),
                collocation={k: agreement(rows[:4], k+"_fine_z", k+"_reference_z") for k in pairs})


def tex_numbers(metrics):
    """Macros common to the English and Korean reports."""
    lit, power, audit = (metrics[key] for key in ("literature", "powers", "anchor"))
    g, h = lit["grid"], lit["midpoints"]
    bound, last = metrics["limit"], metrics["limit"]["last"]
    fmt = {
        "RevASPV": metrics["controls"]["crossings"]["as_pv"],
        "RevGrid": g["count"], "RevMid": h["count"],
        "RevShift": f"{-g['shift_pct']['median']:.2f}",
        "RevMidShift": f"{-h['shift_pct']['median']:.2f}",
        "RevSmall": f"{g['mid_shift_pct']['median']:.3f}",
        "RevPV": f"{g['pv_vs_as']['max_pct']:.2f}",
        "RevLmin": f"{g['distances']['min']:.3f}", "RevLmax": f"{g['distances']['max']:.3f}",
        "RevLitMax": f"{max(v['compare']['fem_x']['max_pct'] for v in lit.values()):.5f}",
        "RevLitRef": f"{max(v['compare']['base_x']['max_pct'] for v in lit.values()):.5f}",
        "RevByPower": " & ".join(str(power[str(k)]["reversals"]) for k in POWERS),
        "RevAll": power["all"]["count"], "RevSwitch": power["all"]["reversals"],
        "RevPowerMax": f"{power['all']['fine']['max_pct']:.4f}",
        "RevPowerCoarse": f"{power['all']['coarse']['max_pct']:.4f}",
        "RevLimit": f"{bound['z']:.6f}",
        "RevLimitMS": f"{last['ms_as_fine_z']:.5f}",
        "RevLimitLB": f"{last['lbu_bch_fine_z']:.5f}",
        "RevErrMS": f"{last['ms_as_prediction_pct']:.2f}",
        "RevErrLB": f"{last['lbu_bch_prediction_pct']:.2f}",
        "RevMesh": f"{bound['max_mesh_pct']:.4f}",
        "RevExtend": metrics["extended"]["short"],
        "RevLong": f"{metrics['extended']['distance']['max']:.2f}",
    }
    pairs = [("ms_as", "MS--AS"), ("ms_pv", "MS--PV"), ("as_pv", "AS--PV"),
             ("lbu_bch", "LBU--BCH"), ("lbu_lead", "LBU--BCH$_{1}$"),
             ("kw_bch", "LR--BCH")]
    fmt["RevPairs"] = "\n".join(
        f"{name} & {g['crossings'][key]} & {h['crossings'][key]} " + r"\\"
        for key, name in pairs)
    fmt["RevErrors"] = "\n".join(
        f"{name} & {g['signed_pct'][key+'_near_pct']['median']:+.3f} & "
        f"{g['signed_pct'][key+'_far_pct']['median']:+.3f} " + r"\\"
        for key, name in [("ms", "MS"), ("as", "AS"), ("pv", "PV"), ("lbu", "LBU"),
                          ("bch", "BCH"), ("lead", "BCH$_1$")])
    fmt["RevAudit"] = "\n".join(
        f"{a['total']} & {a['box']} & {a['box2']} & {a['box_at_root']}/{a['root_count']} & "
        f"{a['kappa']['median']:.2f} & {a['kappa']['max']:.1f} " + r"\\"
        for a in audit.values())
    return "".join("\\newcommand{\\"+k+"}{"+str(v)+"}\n" for k, v in fmt.items())


def main():
    lit, power, control = primary()
    metrics = dict(scan_sha256=hashlib.sha256(SCAN_FILE.read_bytes()).hexdigest(),
                   literature=lit, powers=power, controls=control,
                   extended=extension(), limit=dense_limit(),
                   anchor=stability())
    (OUTPUT/"metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False)+"\n",
                                       encoding="utf-8", newline="\n")
    (OUTPUT/"numbers.tex").write_text(tex_numbers(metrics), encoding="utf-8", newline="\n")
    print("Wrote", OUTPUT)


if __name__ == "__main__":
    main()
