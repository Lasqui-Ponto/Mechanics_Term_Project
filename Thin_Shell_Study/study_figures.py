"""Shared English/Korean scientific figures from one numerical data product."""

from pathlib import Path
import json

import matplotlib as mpl
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np

from .study_analysis import probe_index, sampled_validity_radii, tail_force


ROOT = Path(__file__).resolve().parent
CASES = ("unscreened", "transition", "screened")
COLORS = ("#2b8cbe", "#f39c34", "#b2182b")
INK = "#16364B"
CURVES = ("#13638D", "#008478", "#B54B15")


TITLE = {"loc": "left", "color": INK, "weight": "bold", "fontsize": 12}


def _style_panel(ax, title):
    ax.set_title(title, **TITLE)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#DAE2E8", lw=.8)
    ax.tick_params(labelsize=10)
    ax.xaxis.label.set_size(11)
    ax.yaxis.label.set_size(11)


def _configure(language):
    family = "DejaVu Sans"
    if language == "ko":
        for font in (Path(r"C:\Windows\Fonts\NotoSansCJKkr-Regular.otf"),
                     Path(r"C:\Windows\Fonts\malgun.ttf")):
            if font.exists():
                fm.fontManager.addfont(str(font))
        available = {font.name for font in fm.fontManager.ttflist}
        family = next((name for name in ("Noto Sans CJK KR", "Noto Sans KR", "Malgun Gothic")
                       if name in available), None)
        if family is None:
            raise RuntimeError("Korean figures require Noto Sans CJK KR or Malgun Gothic")
    mpl.rcParams.update({"font.family": family, "font.size": 10,
                         "axes.titlesize": 11, "axes.labelsize": 10,
                         "legend.fontsize": 8, "figure.dpi": 140,
                         "savefig.dpi": 220, "savefig.bbox": "tight",
                         "axes.unicode_minus": False, "mathtext.fontset": "dejavusans"})


def _label(axis, label):
    axis.text(-.12, 1.04, label, transform=axis.transAxes, va="top", fontsize=11)


def _contour(axis, x, y, values, level, **kwargs):
    finite = np.asarray(values)[np.isfinite(values)]
    if finite.size and finite.min() < level < finite.max():
        axis.contour(x, y, values, levels=[level], **kwargs)


def _threshold_figure(mu, density, direct, tail, surface, center, threshold, ko):
    """Pair the global map with a log-grid zoom and the underlying sample values."""
    from matplotlib.patches import Rectangle

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13.4, 4.32),
                                  gridspec_kw={"width_ratios": [1, .97, 1.48]})
    fig.subplots_adjust(left=.058, right=.995, bottom=.16, top=.88, wspace=.226)
    x, y = np.log10(mu), np.log10(density)
    z = np.log10(direct)
    im = a.pcolormesh(x, y, z, cmap="viridis", shading="nearest")
    a.set_title((r"(a) 전체 격자: $\log_{10}\alpha_{\rm direct}$" if ko else
                 r"(a) Full grid: $\log_{10}\alpha_{\rm direct}$"), **TITLE)
    a.set(ylabel=r"$\delta=\rho_c/\rho_\infty$", xlabel=r"$\mu=m_\infty R$")
    a.set_xticks([-3, -2, -1, np.log10(.3)], ["0.001", "0.01", "0.1", "0.3"])
    a.set_yticks([2, 3, 4, 5], [rf"$10^{n}$" for n in (2, 3, 4, 5)])
    fig.colorbar(im, ax=a, pad=.035, fraction=.05, ticks=[-2, -1, 0])
    for axis in (a, b):
        axis.tick_params(labelsize=11)
        axis.xaxis.label.set_size(12)
    b.yaxis.tick_right()
    a.text(.055, .07, rf"$\alpha_\star={threshold:g}$", transform=a.transAxes, color=INK,
           fontsize=13, bbox=dict(fc="white", ec="none", pad=2.5))
    different = (surface >= threshold) != (center >= threshold)
    hits = np.flatnonzero(different)
    # For non-default thresholds, bound the number of printed rows but mark all
    # disagreements on the map. Rank by distance from the direct threshold.
    nearest = abs(z.ravel()[hits] - np.log10(threshold)).argsort()[:4]
    shown = hits[nearest]
    shown = shown[mu.ravel()[shown].argsort()]
    level = np.log10(threshold)
    if hits.size:
        dx, dy = np.diff(x[0]).mean(), np.diff(y[:, 0]).mean()
        bounds = []
        for coord, step in ((x, dx), (y, dy)):
            low, high = coord[different].min(), coord[different].max()
            bounds.append((max(coord.min()-.5*step, low-1.6*step),
                           min(coord.max()+.5*step, high+1.6*step)))
        ((x0, x1), (y0, y1)) = bounds
        a.add_patch(Rectangle((x0, y0), x1-x0, y1-y0, fill=False, ec="#FE9C49", lw=2.4, zorder=6))
    else:
        x0, x1, y0, y1 = x.min(), x.max(), y.min(), y.max()
    b.set(xlim=(x0, x1), ylim=(y0, y1), xlabel=r"$\mu=m_\infty R$")
    b.set_title("(b) 판정 경계 확대" if ko else "(b) Threshold region", **TITLE)
    b.scatter(x, y, color="#CAD4DC", s=12, lw=0)
    for values, color, ls, label in (
        (direct, INK, "-", "직접 계산" if ko else "Direct"),
        (tail, "#785091", ":", r"$Q_{\rm num}$"),
        (surface, "#BF5011", "--", r"$Q_{\rm surf}$"),
        (center, "#007B80", "-.", r"$Q_{\rm ctr}$"),
    ):
        # Contour in logarithmic coordinates, as in study_analysis._first_crossing.
        if values is direct:
            _contour(a, x, y, z, level, colors="white", linewidths=1.6, linestyles="solid")
        _contour(b, x, y, np.log10(values), level, colors=color, linewidths=2, linestyles=ls)
        b.plot([], [], color=color, ls=ls, lw=2, label=label)
    b.legend(loc="lower left", facecolor="white", framealpha=.96, fontsize=11, labelspacing=.3, handlelength=2.0, edgecolor="none")
    for axis, lo, hi, coords in ((b.xaxis, x0, x1, x[0]), (b.yaxis, y0, y1, y[:, 0])):
        ticks = coords[(coords >= lo) & (coords <= hi)]
        ticks = ticks[::max(1, int(np.ceil(len(ticks)/4)))]
        axis.set_ticks(ticks)
        axis.set_ticklabels([f"{10**v:.3g}" if axis is b.xaxis else f"{10**v:,.0f}" for v in ticks])
    b.scatter(x[different], y[different], color=INK, edgecolors="white", lw=1.1, s=76, zorder=5)
    for i, index in enumerate(shown):
        b.annotate("ABCD"[i], (x.flat[index], y.flat[index]), xytext=(-15, -13),
                   textcoords="offset points", ha="right", color=INK, fontsize=13, weight="bold",
                   bbox=dict(facecolor="white", edgecolor="none", pad=.5))
    c.axis("off")
    c.set_title((r"(c) 표시한 점의 $\alpha/\alpha_\star$" if ko else
                 r"(c) $\alpha/\alpha_\star$ at marked points"), **TITLE)
    headers = ["직접" if ko else "Direct", r"$Q_{\rm num}$", r"$Q_{\rm surf}$", r"$Q_{\rm ctr}$"]
    for j, label in enumerate(headers):
        c.text(j+.5, .15, label, color=INK, fontsize=13, ha="center", weight="bold")
    for i, index in enumerate(shown):
        c.text(-.19, i+.8, "ABCD"[i], ha="center", va="center", color=INK, weight="bold", fontsize=13)
        truth = direct.flat[index] >= threshold
        for j, values in enumerate((direct, tail, surface, center)):
            value = values.flat[index]
            flip = (value >= threshold) != truth
            c.add_patch(Rectangle((j, i+.34), 1, .92, ec="white", lw=1.6,
                                  fc="#FBE2CE" if flip else "#EDF3F6"))
            c.text(j+.5, i+.8, f"{value/threshold:.4f}", ha="center", va="center", fontsize=13.2,
                   color="#933900" if flip else INK, weight="bold" if flip else "normal")
    c.set(xlim=(-.4, 4), ylim=(4.9, -.35))
    note = "주황색: 직접 계산과 다른 판정" if ko else "Orange: opposite side of the threshold"
    if not hits.size:
        note = "두 근사식의 판정 일치" if ko else "Both models agree at every grid point"
    c.text(2, 4.65, note, ha="center", fontsize=11.5, color="#933900")
    return fig


def render_figures(data, metrics, references, language="en"):
    if language not in ("en", "ko"):
        raise ValueError("language must be en or ko")
    _configure(language)
    ko = language == "ko"
    out = ROOT / ("figures_ko" if ko else "figures")
    out.mkdir(exist_ok=True)
    density, mu = data["density_grid"], data["mu_grid"]
    density_label = r"밀도 대비 $\delta=\rho_c/\rho_\infty$" if ko else r"density contrast $\delta=\rho_c/\rho_\infty$"
    radius_label = r"반지름 $x=r/R$" if ko else r"radius $x=r/R$"
    case_labels = ["약한 차폐", "전이", "강한 차폐"] if ko else ["Weak", "Intermediate", "Strong"]
    description = json.dumps({"language": language,
                              "scan_fingerprint": str(data["fingerprint"]),
                              "threshold": metrics["detectability"]["threshold"],
                              "force_reference": "nonlinear local gradient"})

    def save(figure, name):
        figure.savefig(out / name, metadata={"Description": description})
        plt.close(figure)

    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 3.85), layout="constrained")
    for case, label, color, style in zip(CASES, case_labels, CURVES, ("-", "--", "-.")):
        a.plot(references["profile_x"], references[f"{case}_u"], color=color,
               lw=2.4, ls=style, label=label)
        x = references[f"{case}_charge_x"]
        amplitude = references[f"{case}_charge_A"]
        gradient = references[f"{case}_charge_G"]
        gap = 100*abs(gradient/amplitude - 1)
        b.plot(x, gap, color=color, lw=2.4, ls=style)
        b.plot(x[0], gap[0], "o", color=color, ms=6.5)
        b.annotate(f"{gap[0]:.3f}%", (x[0], gap[0]), xytext=(5, 6),
                   textcoords="offset points", color=color, weight="bold",
                   bbox=dict(facecolor="white", edgecolor="none", pad=.5))
    a.axvline(1, ls=":", color="#647F8D", lw=1.4)
    a.set(xlim=(0, 3), ylim=(-.035, 1.03), xlabel=radius_label, ylabel=r"$u=\phi/\phi_\infty$")
    a.legend(frameon=False, loc="lower right", fontsize=10.5)
    b.set(xscale="log", xlabel=radius_label, ylabel=r"$100\,|Q_\nabla/Q_A-1|$  [%]")
    b.set_xticks([7, 10, 20, 40, 80, 160], ["7", "10", "20", "40", "80", "160"])
    b.set_ylim(-.012, .40)
    for axis, title in ((a, "(a) 구 안팎의 장" if ko else "(a) Field inside and outside the source"),
                        (b, "(b) 두 추정값의 상대 차이" if ko else "(b) Amplitude vs. gradient estimates")):
        _style_panel(axis, title)
    save(fig, "profiles_and_charge_extraction.png")

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.15), sharex=True, sharey=True)
    norm = TwoSlopeNorm(vmin=-.35, vcenter=0, vmax=.35)
    for axis, key, title, label in zip(axes, ("q_kw", "q_center", "q_yms"),
                                       ([r"표면 진폭 $Q_{\rm surf}$", r"중심점 $Q_{\rm ctr}$", r"활성 껍질 $Q_{\rm AS}$"] if ko else
                                        [r"Surface amplitude $Q_{\rm surf}$", r"Center point $Q_{\rm ctr}$", r"Active shell $Q_{\rm AS}$"]), "abc"):
        image = axis.pcolormesh(mu, density, np.log10(data[key]/data["q_num"]), shading="auto", cmap="RdBu_r", norm=norm)
        _contour(axis, mu, density, abs(data[key]/data["q_num"]-1), .1, colors="black", linewidths=1.4)
        axis.contour(mu, density, data["epsilon"], levels=[.01,.1,.5],
                     colors=["#fdd49e", "#fc8d59", "#b30000"], linewidths=.8, linestyles="--")
        axis.set(xscale="log", yscale="log", xlabel=r"$\mu=m_\infty R$", title=title)
        _label(axis, label)
    axes[0].set_ylabel(density_label)
    cb_axis = fig.add_axes([.918,.18,.014,.68])
    fig.colorbar(image, cax=cb_axis).set_label(r"$\log_{10}(Q_{\rm model}/Q_{\rm num})$")
    fig.text(.49,-.01, r"검은 선: 10% 오차; 점선: $\epsilon_{\rm th}=0.01,0.1,0.5$" if ko else
             r"Black: 10% error; dashed: $\epsilon_{\rm th}=0.01,0.1,0.5$", ha="center")
    fig.subplots_adjust(left=.075,right=.895,bottom=.18,top=.9,wspace=.08)
    save(fig, "accuracy_atlas.png")

    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 3.9), layout="constrained")
    pv, active, numeric = data["q_point_ms"], data["q_yms"], data["q_num"]
    change = 100*(active/pv - 1)
    gain = 100*(abs(pv/numeric - 1) - abs(active/numeric - 1))
    a.scatter(mu, change, s=15, c=CURVES[0], linewidths=0, alpha=.65)
    a.set(xscale="log", yscale="log", xlabel=r"$\mu=m_\infty R$",
          ylabel=r"$100\,(Q_{\rm AS}/Q_{\rm PV}-1)$  [%]")
    a.set_xticks([.001, .003, .01, .03, .1, .3], ["0.001", "0.003", "0.01", "0.03", "0.1", "0.3"])
    med = np.median(change)
    a.axhline(med, ls="--", color=INK, lw=1.3)
    a.text(.025, med*1.35, ("중앙값 " if ko else "Median: ")+f"{med:.3g}%",
           transform=a.get_yaxis_transform(), color=INK)
    index = np.unravel_index(change.argmax(), change.shape)
    a.annotate(("최대 " if ko else "Max: ")+f"{change[index]:.3g}%", (mu[index], change[index]),
               xytext=(-9, 6), textcoords="offset points", ha="right", color=CURVES[0], weight="bold")
    a.margins(x=.06, y=.095)

    b.axhline(0, lw=1.2, color=INK)
    for select, color, marker in ((gain > 0, CURVES[0], "o"), (gain < 0, CURVES[2], "v")):
        b.scatter(mu[select], gain[select], color=color, s=22, marker=marker, alpha=.65, lw=0)
    b.set(xlabel=r"$\mu=m_\infty R$",
          ylabel=(r"$E^{Q}_{\rm PV}-E^{Q}_{\rm AS}$  [%p]" if ko else
                  r"$E^{Q}_{\rm PV}-E^{Q}_{\rm AS}$  [percentage points]"))
    for y, label, color in ((.82, "AS 오차가 작음" if ko else "AS closer", CURVES[0]),
                            (.205, "PV 오차가 작음" if ko else "PV closer", CURVES[2])):
        b.text(.04, y, label, transform=b.transAxes, weight="bold", color=color, fontsize=11)
    for axis, title in ((a, "(a) 가중치에 따른 예측값의 변화" if ko else "(a) Change in predicted charge"),
                        (b, "(b) 수치해에 더 가까운 근사식" if ko else "(b) Which estimate is more accurate?")):
        _style_panel(axis, title)
    save(fig, "charge_comparison.png")

    direct = data["alpha_direct"][...,probe_index(data)]
    tail = tail_force(data["q_num"],data)
    error = abs(tail/direct-1)
    validity = sampled_validity_radii(data)
    fig,axes = plt.subplots(1,3,figsize=(13.3,4.25))
    image = axes[0].pcolormesh(mu,density,100*error,shading="auto",cmap="YlOrRd",vmin=0)
    _contour(axes[0],mu,density,error,.1,colors="black",linewidths=1.3)
    fig.colorbar(image,ax=axes[0],pad=.02).set_label("국소 힘 오차 (%)" if ko else "local-force error (%)")
    image = axes[1].pcolormesh(mu,density,validity,shading="auto",cmap="viridis",vmin=1,vmax=max(2.5,np.nanmax(validity)))
    fig.colorbar(image,ax=axes[1],pad=.02).set_label(r"$r_{10,\rm sampled}/R$")
    titles = ([r"$1.5R$에서 점근 꼬리의 힘 오차", "10% 목표를 만족하는 첫 표본 거리"] if ko else
              [r"Tail-force error at $1.5R$", "First sampled 10% validity radius"])
    for axis,title,label in zip(axes[:2],titles,"ab"):
        axis.set(xscale="log",yscale="log",xlabel=r"$\mu=m_\infty R$",title=title)
        _label(axis,label)
    axes[0].set_ylabel(density_label)
    rows = metrics["distance_validity"]["by_radius"]
    r = [row["radius_over_R"] for row in rows]
    for key,label,color in (("max_relative_error","최대" if ko else "maximum","#b2182b"),
                             ("p90_relative_error","90백분위" if ko else "90th percentile","#ef8a62"),
                             ("median_relative_error","중앙값" if ko else "median","#2166ac")):
        axes[2].plot(r,[100*row[key] for row in rows],label=label,color=color,lw=2)
    axes[2].axhline(10,color="black",ls="--",lw=1,label="10% 목표" if ko else "10% target")
    axes[2].set(xscale="log",yscale="log",xlabel=r"$r/R$",
                ylabel="꼬리 공식의 힘 오차 (%)" if ko else "tail-force error (%)",
                title="거리별 오차" if ko else "Error versus distance")
    axes[2].legend(frameon=False,fontsize=8)
    axes[2].grid(alpha=.2,which="both")
    _label(axes[2],"c")
    fig.subplots_adjust(left=.065,right=.98,bottom=.17,top=.89,wspace=.42)
    save(fig,"force_validity_map.png")

    threshold = metrics["detectability"]["threshold"]
    surface,center = tail_force(data["q_kw"],data),tail_force(data["q_center"],data)
    save(_threshold_figure(mu, density, direct, tail, surface, center, threshold, ko),
         "detectability_map.png")

    v = metrics["verification"]
    fig,axes = plt.subplots(1,3,figsize=(13,3.95))
    axes[0].plot(v["weak_mus"],v["weak_analytic"],color="black",label="해석적 균일 구" if ko else "analytic sphere")
    axes[0].scatter(v["weak_mus"],v["weak_numeric"],color=COLORS[0],s=30,zorder=3,label="비선형 BVP" if ko else "nonlinear BVP")
    axes[0].set(xscale="log",xlabel=r"$\mu=m_\infty R$",ylabel=r"$Q$",
                title="약한 원천의 해석적 극한" if ko else "Weak-source analytic limit")
    charge = np.asarray(v["domain_charge"])
    tol = np.asarray(v["tolerance_charge"])
    axes[1].plot([0,1,2],abs(charge[:3]/charge[-1]-1),"o-",label=r"$x_{\max}=40,80,160$")
    axes[1].plot([0,1],abs(tol[:2]/tol[-1]-1),"s-",label=r"$\mathrm{tol}=3\cdot10^{-4},3\cdot10^{-5}$")
    axes[1].set_xticks([0,1,2],["낮음","중간","높음"] if ko else ["coarse","medium","fine"])
    axes[1].set(yscale="log",xlabel="해상도 단계" if ko else "resolution level",
                ylabel="최고 해상도 대비 상대 변화" if ko else "relative change from finest",
                title="수치 수렴" if ko else "Numerical convergence")
    axes[2].plot(references["plateau_x"],references["plateau_A"],label="진폭" if ko else "amplitude")
    axes[2].plot(references["plateau_x"],references["plateau_G"],ls="--",label="기울기" if ko else "gradient")
    axes[2].set(xlabel=radius_label,ylabel=r"$Q(x)$",title="꼬리 추정량 교차검사" if ko else "Tail-estimator cross-check")
    for axis,label in zip(axes,"abc"):
        axis.legend(frameon=False,fontsize=8)
        axis.grid(alpha=.2)
        _label(axis,label)
    fig.tight_layout()
    save(fig,"verification.png")
    print(f"rendered 6 figures: {out}",flush=True)
