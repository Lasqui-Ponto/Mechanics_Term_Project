"""Plots for the published-pair comparison and the analytic density limit."""
import csv
from pathlib import Path
import os

ROOT = Path(__file__).resolve().parent
os.environ.setdefault("MPLCONFIGDIR", str(ROOT/"results"/".mplconfig"))
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, INK = "#126590", "#BD501F", "#18374D"


def table(name):
    with (ROOT/"results"/"reversal"/f"{name}.csv").open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def column(rows, name):
    return np.array([float(r[name]) for r in rows])


def panels(a, b, name):
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(color="#DFE6EA", lw=.6)
        ax.set_axisbelow(True)
        ax.legend(frameon=False, fontsize=10)
    plt.savefig(ROOT/"figures"/(name+".png"), dpi=240, facecolor="white")
    plt.close()


def counterexample():
    x = np.linspace(1, 5, 501)
    y = np.exp(1-x)
    g = 1+.1*y*(1-y)
    dg, ddg = .1*(2*y*y-y), .1*(y-4*y*y)
    gap = (ddg-2*(1+1/(x*(1+x)))*dg)/g
    roots = 1-np.log((1+np.array([1., -1.])/np.sqrt(2))/2)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 3.0), layout="constrained")
    a.axhline(0, lw=1, color=INK)
    a.plot(x, gap, color=BLUE, lw=2, label=r"$f'(u)-\mu^2$")
    b.plot(x, g, lw=2.4, color=INK, label=r"$Q_\nabla(x)$")
    b.axhline(1.0125, color=ORANGE, ls="--", lw=1.4, label="Midpoint")
    b.scatter(roots, [1.0125]*2, zorder=4, color=ORANGE, s=40)
    for x0, x1, color in [(1., roots[0], BLUE), (roots[0], roots[1], ORANGE), (roots[1], 5., BLUE)]:
        b.axvspan(x0, x1, color=color, alpha=.08)
    for ax in (a, b):
        ax.set(xlim=(1, 5), xlabel=r"$r/R$")
    a.set_title("(a) The curvature difference changes sign", loc="left")
    b.set_title("(b) The ranking switches twice", loc="left")
    panels(a, b, "two_switches")


def literature():
    rows = table("literature")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 3.65), layout="constrained")
    a.plot([4, 13], [4, 13], color="#687D88", lw=1.3, ls="--", label="Equal distances")
    for key, name, color, shape in (("grid", "Grid (17)", BLUE, "o"),
                                    ("midpoints", "Midpoints (12)", ORANGE, "^")):
        group = [r for r in rows if r["sample"] == key]
        x, y = column(group, "ms_as_x"), column(group, "lbu_bch_x")
        a.scatter(x, y, color=color, marker=shape, s=35, label=name)
        b.scatter(column(group, "delta_mid_pct"), 100*(1-y/x), color=color,
                  marker=shape, s=35, label=name)
    a.set(xlabel=r"MS–AS crossing $r_\times/R$", ylabel=r"LBU–BCH crossing $r_\times/R$",
          xlim=(4, 13), ylim=(4, 13))
    b.set(xlabel="Increase in midpoint charge (%)", ylabel="Decrease in crossing distance (%)")
    a.set_title("(a) Changing the two approximations", loc="left")
    b.set_title("(b) Effect of a small midpoint shift", loc="left")
    panels(a, b, "published_pair")


def scaling():
    rows = table("limit")
    mu = column(rows, "mu")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 3.65), layout="constrained")
    a.axhline(float(rows[0]["limit"]), color=INK, ls="--", lw=1.2, label="Limit 0.55209")
    for k, title, color, shape in (("ms_as", "MS–AS", BLUE, "o"),
                                    ("lbu_bch", "LBU–BCH", ORANGE, "x")):
        a.semilogx(mu, column(rows, k+"_fine_z"), marker=shape, color=color, ms=6,
                   mfc="white", label=title)
        b.loglog(mu, column(rows, k+"_prediction_pct"), marker=shape, color=color,
                 mfc="white", ms=6, label=title)
    b.loglog(mu, column(rows, "lbu_bch_mesh_pct"), "--", marker=".", color=INK,
             label="Mesh change (LBU–BCH)")
    a.set_title(r"(a) Radius in units of $1/m_\infty$", loc="left")
    b.set_title("(b) Limit prediction vs. mesh change", loc="left")
    a.set(ylabel=r"$m_\infty r_\times$", ylim=(.39,.565))
    b.set(ylabel="Relative difference (%)")
    for ax in (a, b):
        ax.set_xlabel(r"$\mu=m_\infty R$   ($\delta=\mu^{-4}$)")
        ax.invert_xaxis()
    panels(a, b, "dense_limit")


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.titleweight": "bold",
                         "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK})
    counterexample()
    literature()
    scaling()
