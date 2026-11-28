"""Prepare a portable slide-data snapshot from existing study results only.

Uses the standard library. Does not import or run a nonlinear solver.
Run from the repository version of this folder to refresh the snapshot.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import shutil


HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def contour(rows, column, threshold):
    """Interpolate log(alpha) against log(mu) separately at each density."""
    output = []
    for delta in sorted({row["density_contrast"] for row in rows}):
        points = sorted(
            (row for row in rows if row["density_contrast"] == delta),
            key=lambda row: row["mu_out"],
        )
        crossings = []
        for first, second in zip(points, points[1:]):
            lo, hi = first[column], second[column]
            if (lo >= threshold) == (hi >= threshold):
                continue
            fraction = math.log(threshold / lo) / math.log(hi / lo)
            mu = math.exp(
                math.log(first["mu_out"])
                + fraction * math.log(second["mu_out"] / first["mu_out"])
            )
            crossings.append({"mu_out": mu, "density_contrast": delta})
        if len(crossings) > 1:
            raise ValueError("More than one threshold crossing at a density")
        output.extend(crossings)
    return output


def main():
    data = HERE / "data"
    data.mkdir(exist_ok=True)
    metrics_path = RESULTS / "study_metrics.json"
    metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
    with (RESULTS / "local_force_scan.csv").open(encoding="utf-8", newline="") as stream:
        rows = [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]
    assert len(rows) == metrics["grid"]["total_points"] == 725
    threshold = metrics["detectability"]["threshold"]
    assert threshold == 0.01
    assert all(row["threshold"] == threshold for row in rows)
    fields = ["mu_out", "density_contrast", "log10_alpha"]
    write_csv(data / "force_map.csv", fields, [
        {fields[0]: row["mu_out"], fields[1]: row["density_contrast"],
         fields[2]: math.log10(row["alpha_direct_1p5R"])}
        for row in rows
    ])
    for column, name in [("alpha_direct_1p5R", "direct"), ("alpha_tail_1p5R", "tail")]:
        write_csv(data / f"contour_{name}.csv", fields[:2],
                  contour(rows, column, threshold))
    flips = [row for row in rows
             if (row["alpha_direct_1p5R"] >= threshold)
             != (row["alpha_tail_1p5R"] >= threshold)]
    assert len(flips) == metrics["detectability"]["models"]["numerical_charge_tail"]["mismatch_points"]
    write_csv(data / "threshold_flips.csv", fields[:2], [
        {key: row[key] for key in fields[:2]} for row in flips
    ])
    shutil.copy2(RESULTS / "force_distance_summary.csv", data / "distance_error.csv")
    shutil.copy2(RESULTS / "study_numbers.tex", data / "study_numbers.tex")
    labels = [
        ("surface_amplitude", "Surface-amplitude model"),
        ("center_point", "Center-point model"),
        ("finite_shell_volume", "Finite shell volume"),
        ("point_matched_shell", "Point + finite volume"),
        ("active_shell_integral", "Active-shell integral"),
    ]
    table = ("% Counts from the same surface-referenced charge comparison.\n"
             + r"\newcommand{\ProgressChargeRows}{%" + "\n")
    for key, label in labels:
        count = metrics["charge_approximations"][key]["points_within_10_percent"]
        median = 100 * metrics["charge_approximations"][key]["median_relative_error"]
        table += f"{label} & {median:.3g}" + r"\%" + f" & {count}/725 " + r"\\" + "\n"
    table += "}\n"
    (data / "charge_comparison.tex").write_text(table, encoding="utf-8")
    example = flips[0]
    example_macros = {
        "ExampleDelta": f"{example['density_contrast'] / 1e4:.2f}" + r"\times10^4",
        "ExampleMu": f"{example['mu_out']:.3f}",
        "ExampleTail": f"{example['alpha_tail_1p5R']:.5f}",
        "ExampleDirect": f"{example['alpha_direct_1p5R']:.5f}",
    }
    (data / "threshold_example.tex").write_text(
        "% Generated example; no nonlinear calculations performed.\n"
        + "".join(r"\newcommand{\%s}{%s}" % (key, value) + "\n"
                  for key, value in example_macros.items()),
        encoding="utf-8",
    )
    sources = ["local_force_scan.csv", "force_distance_summary.csv",
               "study_metrics.json", "study_numbers.tex"]
    provenance = {
        "numerical_scan_executed": False,
        "threshold": threshold,
        "points": len(rows),
        "tail_direct_mismatches": len(flips),
        "model_scope": "static spherical n=1, D -> 0, beta=Q_t=1",
        "source_sha256": {
            name: hashlib.sha256((RESULTS / name).read_bytes()).hexdigest()
            for name in sources
        },
        "contours": "log-log interpolation between stored grid points, not new BVP solves",
    }
    figures = HERE / "figures"
    figures.mkdir(exist_ok=True)
    provenance["figure_sha256"] = {}
    for name in ["force_validity_map.png", "detectability_map.png"]:
        source = HERE.parent / "figures" / name
        shutil.copy2(source, figures / name)
        provenance["figure_sha256"][name] = hashlib.sha256(source.read_bytes()).hexdigest()
    (data / "provenance.json").write_text(
        json.dumps(provenance, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(f"Prepared {len(rows)} stored points; {len(flips)} threshold flips; no scan.")


if __name__ == "__main__":
    main()
