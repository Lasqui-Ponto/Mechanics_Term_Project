"""Reproduce crossover predictions without overwriting the original spherical scan.

Run from the repository root: python -m Thin_Shell_Study.run_crossover
The baseline uses the stored 725 x 71 independent gradients. A collocation
solve refines each bracket and checks an additional 12 x 14 midpoint grid.
"""
from __future__ import annotations

import csv
import json
import hashlib
from pathlib import Path

import numpy as np

from .crossover import (anchored_prediction, charges, interior_root, quadratic_prediction,
                        radial_prediction, sampled_reversals)
from .run_study import SCAN_FILE, load_scan
from .study_analysis import probe_index, tail_force_cube
from .thin_shell_model import ThinShellPoint, solve_charge

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "results" / "crossover"
LEFT, RIGHT = 1.02, 20.
CELLS = 1024


def reference(point):
    """Root of the difference of absolute force errors, not of the midpoint."""
    sol = solve_charge(point, x_max=max(100., min(1000., 10./point.mu_out)),
                       tol=2.e-6, mesh_points=520, max_nodes=120_000)
    high, low = charges(point)

    def difference(x):
        direct = float(sol.direct_force_ratio(x))
        factor = 2*(1 + point.mu_out*x)*np.exp(-point.mu_out*(x-1))
        return abs(high*factor/direct-1) - abs(low*factor/direct-1)

    return interior_root(difference, LEFT, RIGHT), sol.q_num, float(sol.direct_force_ratio(RIGHT))


def compare(point, sampled=None):
    # Both independent estimates are made BEFORE looking at the reference.
    fine = radial_prediction(point, CELLS)
    coarse = radial_prediction(point, CELLS//2)
    simple = quadratic_prediction(point, charges(point)[1])
    bracket = None
    if sampled is None:
        root, far, outer = reference(point)
    else:
        far, bracket, outer = sampled
        root = None
        # Recheck positive labels and any mismatch, not every negative scan.
        if bracket is not None or fine is not None or coarse is not None:
            root, _, _ = reference(point)
    conditional = quadratic_prediction(point, far)
    return dict(delta=point.density_contrast, mu=point.mu_out, q_far=far, alpha_20=outer,
                anchored_x=anchored_prediction(point, outer),
                one_step_x=anchored_prediction(point, outer, 1),
                eight_step_x=anchored_prediction(point, outer, 8),
                minus_x=anchored_prediction(point, .999*outer),
                plus_x=anchored_prediction(point, 1.001*outer),
                bracket_low=None if bracket is None else bracket[0],
                bracket_high=None if bracket is None else bracket[1],
                reference_x=root, radial_x=fine, coarse_x=coarse,
                quadratic_as_x=simple, quadratic_far_x=conditional)


def score(rows, key):
    hit = [row for row in rows if row[key] is not None and row["reference_x"] is not None]
    pos = sum(row["reference_x"] is not None for row in rows)
    predicted = sum(row[key] is not None for row in rows)
    errors = [abs(row[key]/row["reference_x"]-1)*100 for row in hit]
    return dict(n=len(rows), positives=pos, tp=len(hit), fn=pos-len(hit),
                fp=predicted-len(hit), tn=len(rows)-pos-predicted+len(hit),
                median_pct=float(np.median(errors)) if errors else None,
                p90_pct=float(np.percentile(errors, 90)) if errors else None,
                max_pct=max(errors, default=None))


def benchmark(rows):
    return {name: score(rows, name) for name in
            ("quadratic_as_x", "quadratic_far_x", "coarse_x", "radial_x",
             "one_step_x", "anchored_x", "eight_step_x", "minus_x", "plus_x")}


def save_rows(name, rows):
    with (OUTPUT/name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def examine(data):
    radii = data["probe_radii"]
    if radii[0] != LEFT or radii[-1] != RIGHT:
        raise ValueError("unexpected search interval")
    # Measure both force errors directly. This comparison never uses Q_num.
    mu = data["mu_grid"][..., None]
    factor = 2*(1 + mu*radii)*np.exp(-mu*(radii-1))/data["alpha_direct"]
    ms = data["q_ms"][..., None]*factor - 1
    active = data["q_yms"][..., None]*factor - 1
    advantage = abs(active) - abs(ms)
    forward, reverse = sampled_reversals(advantage)
    if np.any(forward+reverse > 1) or np.any(reverse):
        raise ArithmeticError("unexpected ranking sequence: inspect the scan")
    grid = []
    for i, j in np.ndindex(forward.shape):
        point = ThinShellPoint(data["densities"][i], data["mus"][j])
        d = advantage[i, j]
        bracket = None
        if forward[i, j]:
            bracket = (radii[np.flatnonzero(d > 0)[-1]], radii[np.flatnonzero(d < 0)[0]])
        row = compare(point, (data["q_num"][i, j], bracket, data["alpha_direct"][i, j, -1]))
        row.update(ms_to_as=int(forward[i, j]), as_to_ms=int(reverse[i, j]),
                   min_abs_gap=float(np.min(abs(d))))
        grid.append(row)
    return grid, ms, active

def off_grid(values):
    return np.sqrt(values[:-1:2]*values[1::2])


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    data = load_scan()
    grid, ms, active = examine(data)
    save_rows("grid.csv", grid)
    print("Grid complete", score(grid, "radial_x"), flush=True)
    test = [compare(ThinShellPoint(d, m))
            for d in off_grid(data["densities"]) for m in off_grid(data["mus"])]
    save_rows("off_grid.csv", test)
    print("Off grid", score(test, "radial_x"), flush=True)
    summarize(grid, test, data, ms, active)


def summarize(grid, test, data, ms, active):
    """Summarize both sets; predictions and references are separately retained."""
    k = probe_index(data)
    far_margin = abs(data["q_ms"]/data["q_num"] - 1) - abs(data["q_yms"]/data["q_num"] - 1)
    margin = abs(active) - abs(ms)
    rank = margin > 0
    y = data["probe_radii"]
    q_eff = data["alpha_direct"] / (tail_force_cube(data)/data["q_num"][..., None])
    q_steps = np.diff(q_eff, axis=-1) / q_eff[..., :-1]
    counts = [dict(x=r, ms_wins=int(win.sum()), as_wins=int((gap < 0).sum()),
                   ties=int((gap == 0).sum()), example_ms_pct=100*em, example_as_pct=100*ea)
              for r, win, gap, em, ea in zip(y, np.moveaxis(rank, -1, 0),
                                              np.moveaxis(margin, -1, 0),
                                              ms[-1, -1], active[-1, -1])]
    save_rows("by_distance.csv", counts)
    roots = [row for row in grid if row["reference_x"] is not None]
    def in_bracket(row):
        return (row["bracket_low"] is not None and
                row["bracket_low"] <= row["reference_x"] <= row["bracket_high"])
    metrics = dict(
        scan_sha256=hashlib.sha256(SCAN_FILE.read_bytes()).hexdigest(),
        search=[LEFT, RIGHT], cells_per_region=CELLS, radii=len(y),
        as_better_charge=int(np.sum(far_margin > 0)), ms_better_near=int(rank[..., k].sum()),
        ms_then_as=int(sum(row["ms_to_as"] for row in grid)),
        as_then_ms=int(sum(row["as_to_ms"] for row in grid)),
        all_as=int((margin < 0).all(axis=-1).sum()), exact_ties=int((margin == 0).sum()),
        max_positive_relative_step=float(max(0., q_steps.max())),
        positive_steps=int(np.sum(q_steps > 0)),
        steps=int(q_steps.size), roots_in_brackets=int(sum(in_bracket(r) for r in roots)),
        min_x=min(row["reference_x"] for row in roots), max_x=max(row["reference_x"] for row in roots),
        example=grid[-1], grid=benchmark(grid), off_grid=benchmark(test))
    (OUTPUT/"metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False,
                                                  default=float)+"\n", encoding="utf-8")
    def table(group):
        return "\n".join(
            rf"{label} & {v['tp']} & {v['fn']} & {v['fp']} & {v['median_pct']:.4g} & {v['max_pct']:.4g} \\"
            for key, label in (("quadratic_as_x", r"$A=sQ_{\rm AS}$"),
                               ("quadratic_far_x", r"$A=sQ_{\rm num}$"),
                               ("coarse_x", r"$N=512$"), ("radial_x", r"$N=1024$"),
                               ("one_step_x", r"$k=1$"), ("anchored_x", r"$k=4$"),
                               ("eight_step_x", r"$k=8$"), ("minus_x", r"$-0.1\%$"),
                               ("plus_x", r"$+0.1\%$"))
            for v in [metrics[group][key]])

    values = dict(Switch=metrics["ms_then_as"], Fixed=metrics["all_as"],
                  Charge=metrics["as_better_charge"], Near=metrics["ms_better_near"],
                  Far=counts[probe_index(data, 5.)]["ms_wins"],
                  Left=f"{metrics['min_x']:.3f}", Right=f"{metrics['max_x']:.3f}",
                  Ref=f"{grid[-1]['reference_x']:.5f}", FEM=f"{grid[-1]['radial_x']:.5f}",
                  Anchor=f"{grid[-1]['anchored_x']:.5f}", Steps=metrics["positive_steps"],
                  PairCount=metrics["steps"], Noise=f"{1.e6*metrics['max_positive_relative_step']:.2f}",
                  Test=len(test), Held=metrics["off_grid"]["radial_x"]["positives"],
                  Worst=f"{metrics['grid']['radial_x']['max_pct']:.4f}",
                  WorstHeld=f"{metrics['off_grid']['radial_x']['max_pct']:.4f}",
                  GridTable=table("grid"), TestTable=table("off_grid"))
    (OUTPUT/"numbers.tex").write_text("% Generated by run_crossover.py\n" + "".join(
        rf"\newcommand{{\Cross{name}}}{{{value}}}"+"\n" for name, value in values.items()),
        encoding="utf-8")


if __name__ == "__main__":
    main()
