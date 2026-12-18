"""Render the single-crossing figures from the frozen scan and crossover tables."""
from pathlib import Path
import csv
import os

ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "results" / ".mplconfig"))
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np


BLUE, ORANGE, INK = "#126590", "#BD501F", "#18374D"


def read_rows(filename):
    with (ROOT / "results" / "crossover" / filename).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def reversal(data, row, path):
    x = data["probe_radii"]
    mu, high, low, qnum = (data[k][-1, -1] for k in ("mu_grid", "q_ms", "q_yms", "q_num"))
    direct = data["alpha_direct"][-1, -1]
    local = direct / (2*(1+mu*x)*np.exp(-mu*(x-1)))
    center = .5*(low + high)
    cross = float(row["reference_x"])
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 3.9), layout="constrained")
    for ax in (a, b):
        ax.set_xscale("log")
        ax.set_xlim(1.02, 15)
        ax.set_xticks([1.05, 1.5, 2, 3, 5, 10, 15], ["1.05", "1.5", "2", "3", "5", "10", "15"])
        ax.minorticks_off()
        ax.set_xlabel(r"Distance from centre  $x=r/R$")
        ax.axvspan(1.02, cross, color=ORANGE, alpha=.055)
        ax.axvspan(cross, 15, color=BLUE, alpha=.05)
        ax.grid(axis="y", alpha=.18)
        ax.axvline(cross, color=INK, lw=1.2, ls=":")
    a.plot(x, local/qnum, color=INK, lw=2.6)
    a.set_title("(a)  Local charge and model amplitudes", loc="left")
    a.set_ylabel(r"Charge relative to $Q_{\rm num}$")
    a.set_ylim(.85, 1.84)
    for q, color, name in ((high, ORANGE, r"$Q_{\rm MS}$"), (low, BLUE, r"$Q_{\rm AS}$"),
                           (center, INK, "Midpoint")):
        a.axhline(q/qnum, color=color, lw=1.6, ls="--" if q == center else "-")
        a.text(12.8, q/qnum+.015, name, color=color, ha="right")
    a.plot(cross, center/qnum, "o", color=INK)
    a.text(1.32, 1.48, r"$Q_\nabla(x)$", color=INK, size=13)
    b.set_title("(b)  Opposite errors at the crossing", loc="left")
    b.set_ylabel("Signed force error (%)")
    b.axhline(0, color="#627587", lw=1)
    b.plot(x, 100*(high/local-1), color=ORANGE, lw=2.5, label="MS: shell volume")
    b.plot(x, 100*(low/local-1), color=BLUE, lw=2.5, label="AS: shell integral")
    b.plot(x, 100*(qnum/local-1), color="#616671", lw=1.7, ls="--", label=r"Using $Q_{\rm num}$")
    for q, color in ((high, ORANGE), (low, BLUE)):
        b.plot(cross, 100*(q/center-1), "o", color=color)
    b.set_ylim(-54, 32)
    b.legend(loc="lower right", frameon=False, fontsize=9)
    b.text(cross*.94, 23, rf"$x_\times={cross:.3f}$", ha="right", color=INK)
    fig.savefig(path/"cancellation.png")
    plt.close(fig)


def validation(rows, test, path):
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 4.0), layout="constrained",
                               gridspec_kw={"width_ratios": [1, 1.18]})
    a.set_title("(a)  Where rankings switch", loc="left")
    x, y, r = np.array([[float(row["mu"]), float(row["delta"]),
                         float(row["reference_x"] or "nan")] for row in rows]).T
    a.set(xscale="log", yscale="log", xlabel=r"Range parameter  $\mu=m_\infty R$",
          ylabel=r"Density contrast  $\delta$")
    missing = np.isnan(r)
    a.scatter(x[missing], y[missing], color="#D6DFE5", marker="s", s=24, linewidth=0,
              label="No switch in window")
    color = a.scatter(x[~missing], y[~missing], c=r[~missing], norm=LogNorm(1, 13),
                      cmap="viridis", marker="s", s=39, linewidth=0)
    cb = fig.colorbar(color, ax=a, pad=.02)
    cb.set_ticks([1, 2, 4, 8, 12], labels=["1", "2", "4", "8", "12"])
    cb.ax.set_title(r"$x_\times$", fontsize=11)
    a.legend(loc="lower left", fontsize=9, borderaxespad=.7, framealpha=.98)
    b.set_title("(b)  Accuracy at off-grid crossings", loc="left")
    for key, marker, color, label in (
        ("quadratic_far_x", "^", ORANGE, r"Quadratic, $Q_{\rm num}$"),
        ("radial_x", "o", BLUE, "Radial"),
        ("anchored_x", "x", "#6E418B", r"$20R$ sample")):
        values = [(float(v["reference_x"]), float(v[key])) for v in test if v["reference_x"] and v[key]]
        ref, predicted = np.array(values).T
        b.scatter(ref, np.abs(predicted/ref-1)*100, color=color, s=22, label=label,
                  marker=marker, alpha=.85)
    b.set(xlabel=r"Reference distance  $x_\times$", ylabel="Absolute relative error (%)",
          yscale="log")
    b.grid(axis="y", alpha=.22)
    b.legend(fontsize=9, frameon=False, loc="center", ncol=3, bbox_to_anchor=(.5, .72),
             handletextpad=.25, columnspacing=1.)
    fig.savefig(path/"crossing_validation.png")
    plt.close(fig)


def main():
    path = ROOT / "figures"
    path.mkdir(exist_ok=True)
    rows = read_rows("grid.csv")
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.titleweight": "bold", "axes.titlesize": 12,
                         "axes.titlecolor": INK, "axes.labelcolor": INK,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 200}):
        with np.load(ROOT/"results"/"thin_shell_scan.npz") as data:
            reversal(data, rows[-1], path)
        validation(rows, read_rows("off_grid.csv"), path)


if __name__ == "__main__":
    main()
