"""Scientific plots of saved dimensional calculations; no scan on import."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def table(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def grid(rows, key):
    xs = np.unique([float(r["lambda_ev"]) for r in rows])
    ys = np.unique([float(r["beta"]) for r in rows])
    lookup = {(float(r["lambda_ev"]),float(r["beta"])):r for r in rows}
    values = np.array([[float(lookup[x,y][key]) for x in xs] for y in ys])
    return xs,ys,values


def boolean_grid(rows,key):
    return grid([{**r,key:float(str(r[key]).lower()=="true")} for r in rows],key)[2] > .5


def contour(ax,x,y,z,level,**kwargs):
    if np.ma.count(z) and float(np.ma.min(z)) < level < float(np.ma.max(z)):
        return ax.contour(x,y,z,levels=[level],**kwargs)


def scientific_tex(value):
    """Format a positive physical input without hard-coding its exponent."""
    if not np.isfinite(value) or value <= 0:
        raise ValueError("plotted reference values must be finite and positive")
    mantissa, exponent = f"{value:.6e}".split("e")
    mantissa = f"{float(mantissa):g}"
    power = rf"10^{{{int(exponent)}}}"
    return power if mantissa == "1" else rf"{mantissa}\times{power}"


def log_edges(samples):
    """Place cell faces halfway between neighboring samples on logarithmic axes."""
    u = np.log(samples)
    mid = (u[1:] + u[:-1])/2
    return np.exp(np.r_[2*u[0]-mid[0], mid, 2*u[-1]-mid[-1]])


def laboratory_projection(directory, m, dest):
    """Use one color scale for both ratios and resolve the limit at fixed Lambda."""
    from matplotlib.colors import TwoSlopeNorm

    lab = table(directory/"lab_projection.csv")
    upper = m["inputs"]["measurement"]["attractive_acceleration_upper_95_m_s2"]
    x, y, signal = grid(lab, "a_literature_scaled_m_s2")
    _, _, bias = grid(lab, "approximation_bias_over_reported_uncertainty")
    good = boolean_grid(lab, "scaling_checks_pass")
    ratios = [np.ma.log10(np.ma.masked_where(~good, v)) for v in (signal/upper, bias)]
    # White means equality. Include every valid sample, even in the tails.
    lo = min(-1, int(np.floor(min(z.min() for z in ratios))))
    hi = max(1, int(np.ceil(max(z.max() for z in ratios))))
    norm = TwoSlopeNorm(vcenter=0, vmin=lo, vmax=hi)
    colors = plt.get_cmap("RdBu_r", 1024)
    ink = "#16364B"
    fiducial = m["fiducial"]
    lam = 1000 * fiducial["lambda_ev"]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(13.3, 4.55), layout="constrained",
                                  gridspec_kw={"width_ratios": [1, .56, 1]})
    for ax, z, title in (
        (a, ratios[0], r"(a) Signal / upper limit  $S_{95}$"),
        (c, ratios[1], r"(c) Bias / uncertainty  $|a_{\rm thin}-a_{\rm num}|/u_{2015}$"),
    ):
        ax.set_title(title, loc="left", color=ink, weight="bold", fontsize=11.5)
        ax.set_facecolor("#C6CCD1")
        ax.set(xscale="log", yscale="log", xlabel=r"$\Lambda$ [meV]", ylabel=r"$\beta$")
        image = ax.pcolormesh(log_edges(1000*x), log_edges(y), z, cmap=colors, norm=norm)
        contour(ax, 1000*x, y, z, 0, colors="#142E41", linewidths=1.9)
        ax.set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.set_yticks(10.**np.arange(0, 8))
        ax.tick_params(labelsize=10)
    a.axvline(lam, color=ink, lw=1.25, ls="--")
    a.plot(lam, fiducial["published_beta_crossing"], "o", ms=7.5,
           markerfacecolor="white", markeredgecolor=ink, markeredgewidth=1.8)
    a.text(lam, .032, f"{lam:g}", transform=a.get_xaxis_transform(), ha="center",
           color=ink, bbox=dict(facecolor="white", edgecolor="none", pad=1.3))
    bar = fig.colorbar(image, ax=c, pad=.035, ticks=np.r_[np.arange(0,lo-1,-2)[::-1],
                                                        np.arange(1,hi+1)])
    bar.set_label(r"$\log_{10}$ ratio  (a, c)")
    bar.ax.tick_params(labelsize=10)

    # Use the saved roots, not the nearest pixels in the parameter scan.
    b.set_title(rf"(b) $\Lambda={lam:g}$ meV", loc="left", color=ink, weight="bold", fontsize=11.5)
    models = (("published", "3D apparatus", ink, "o"),
              ("sphere", "Nonlinear sphere", "#006B70", "s"),
              ("thin", "Thin shell", "#AB4714", "D"))
    limits = np.array([fiducial[key+"_beta_crossing"] for key, *_ in models])
    pad = .22*np.ptp(limits)
    b.set(xlim=(0, 1), ylim=(limits.min()-pad, limits.max()+pad),
          xticks=[], yticks=[], xlabel=r"$\beta$ at $a=a_{95}$")
    b.spines[["left", "bottom"]].set_visible(False)
    b.axvline(.075, lw=1.5, ymin=.05, ymax=.95, color="#B7C8D2")
    for value, (_, label, color, marker) in zip(limits, models):
        b.plot(.075, value, marker=marker, ms=8, color=color, mec="white", mew=.9)
        b.text(.17, value, label, va="bottom", fontsize=10.5, color=color)
        b.text(.17, value, f"{value:,.0f}", va="top", fontsize=13, weight="bold", color=color)
    fig.savefig(dest/"laboratory_projection.png", dpi=240)
    plt.close(fig)


def probe_response_plot(directory, m, profiles, dest):
    """Resolve the two probe signals near the reference position, away from the walls."""
    from .physical_model import PhysicalParameters, response_charge

    lab, probes = m["inputs"]["lab"], m["inputs"]["probes"]
    f = m["fiducial"]
    p = PhysicalParameters(f["lambda_ev"], f["beta"])
    r0 = (lab["source_radius_m"] + lab["near_surface_m"])*1e3
    r = profiles["radius_m"]*1e3
    radius = probes["bulk_radius_m"]*1e6
    q0 = f["bulk_charge"]
    rows = table(directory/"probe_response.csv")
    radii = np.array([float(row["radius_m"]) for row in rows])*1e6
    qs = np.array([float(row["charge"]) for row in rows])
    qt, _ = response_charge(p, profiles["field_ev"], probes["bulk_radius_m"],
                            probes["bulk_density_kg_m3"])
    atom = -profiles["acceleration_m_s2"]*1e7
    a0 = f["sphere_acceleration_m_s2"]*1e7
    blue, rust, ink = "#13638D", "#AE471A", "#16364B"
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.05), layout="constrained")
    for ax in (a, b):
        ax.grid(axis="y", color="#DAE2E8", lw=.8)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=10)
    a.set_title(rf"(a) Screening at $r={r0:g}$ mm", loc="left", weight="bold", color=ink)
    a.loglog(radii, qs, color=blue, lw=2.5)
    a.set(xlabel=r"Bulk probe radius [$\mu$m]", ylabel=r"Response $Q_t$", ylim=(qs.min()*.65, 1.45))
    a.text(.045, .82, r"Unscreened: $Q_t=1$", transform=a.transAxes, color=blue, fontsize=10.5)
    a.plot(radius, q0, "s", color=rust, ms=8, mec="white")
    a.annotate(rf"{radius:g} $\mu$m"+"\n"+rf"$Q_t={q0:.3f}$", (radius, q0),
               xytext=(13, -5), textcoords="offset points", color=rust, weight="bold")
    b.set_title("(b) Acceleration near the reference position", loc="left", weight="bold", color=ink)
    b.set(xlabel="Distance from source center [mm]",
          ylabel=r"Inward acceleration [$10^{-7}$ m s$^{-2}$]")
    span = min(3.3, .7*(r0-r.min()), .7*(r.max()-r0))
    near = (r >= r0-span) & (r <= r0+span)
    b.set(xlim=(r0-span, r0+span), ylim=(0, atom[near].max()*1.08))
    b.axvline(r0, color="#627E8C", ls=":", lw=1.4)
    b.text(r0, .92, f" {r0:g} mm", transform=b.get_xaxis_transform(), color=ink, ha="left")
    for signal, value, color, style, marker, label in (
        (atom, a0, blue, "-", "o", "Atom"),
        (qt*atom, q0*a0, rust, "--", "s", "Bulk probe"),
    ):
        b.plot(r, signal, color=color, ls=style, lw=2.5)
        b.plot(r0, value, marker, color=color, ms=8, mec="white")
        b.annotate(f"{label}: {value:.3f}", (r0, value), xytext=(10, 6),
                   textcoords="offset points", color=color, weight="bold", fontsize=10.5,
                   bbox=dict(facecolor="white", edgecolor="none", pad=1))
    fig.savefig(dest/"physical_probe_response.png", dpi=240)
    plt.close(fig)


def render(directory):
    directory = Path(directory)
    dest = directory.parents[1]/"figures_physical"
    dest.mkdir(exist_ok=True)
    m = json.loads((directory/"physical_metrics.json").read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,
                         "axes.titlesize":12,"axes.labelsize":11,
                         "savefig.dpi":180,"axes.spines.top":False,"axes.spines.right":False})
    reference_lambda_mev = 1000*m["inputs"]["elder2016"]["lambda_ev"]
    laboratory_projection(directory, m, dest)

    profiles=np.load(directory/"chamber_profiles.npz")
    r=profiles["radius_m"]
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.0),layout="constrained")
    axes[0].plot(r*100,profiles["empty_field_ev"],ls="--",c="#888888",label="Empty chamber")
    axes[0].plot(r*100,profiles["field_ev"],c="#2166ac",label="Source + gas + wall + air")
    axes[0].set(xlabel="Distance from source center [cm]",ylabel=r"$\phi$ [eV]",title="(a) Scalar field in the chamber")
    axes[0].legend(fontsize=9)
    axes[1].plot(r*100,-profiles["acceleration_m_s2"]*1e6,c="#2166ac",label="Direct nonlinear gradient")
    axes[1].plot(r*100,-profiles["thin_acceleration_m_s2"]*1e6,c="#d95f02",ls="--",label="Long-range thin shell")
    axes[1].axhline(0,color="gray",lw=.6)
    axes[1].set(xlabel="Distance from source center [cm]",ylabel=r"Acceleration toward source [$\mu$m s$^{-2}$]",title="(b) Radial acceleration")
    axes[1].legend(fontsize=9)
    for ax in axes:
        ax.axvline(m["inputs"]["lab"]["source_radius_m"]*100,color="gray",ls=":")
        ax.axvline((m["inputs"]["lab"]["source_radius_m"]+m["inputs"]["lab"]["near_surface_m"])*100,color="#555555",ls=":")
        ax.grid(alpha=.16)
    fig.savefig(dest/"dimensional_profiles.png");plt.close(fig)

    probe_response_plot(directory, m, profiles, dest)

    solar=table(directory/"solar_diagnostic.csv")
    solar_inputs=m["inputs"]["solar"]
    llr_uncertainty=solar_inputs["llr_quoted_uncertainty"]
    llr_label=scientific_tex(llr_uncertainty)
    x,y,eta=grid(solar,"eta")
    ratio=np.abs(eta)/llr_uncertainty
    good=boolean_grid(solar,"long_range_screened")
    fig,ax=plt.subplots(figsize=(7.8,4.8),layout="constrained")
    ax.set_facecolor("#dedede")
    im=ax.pcolormesh(x*1000,y,np.ma.masked_where(~good,np.log10(np.maximum(ratio,1e-99))),vmin=-8,vmax=3,cmap="RdBu_r",shading="nearest",rasterized=True)
    for key,color,style in [("eta","black","-"),("eta_low_density","#d95f02","--"),("eta_high_density","#2166ac",":")]:
        _,_,v=grid(solar,key)
        contour(ax,x*1000,y,np.ma.masked_where(~good,np.abs(v)/llr_uncertainty),1,colors=[color],linestyles=style,linewidths=1.5)
    ax.axvline(reference_lambda_mev,color="gray",ls="--",lw=.8)
    ax.set(xscale="log",yscale="log",xlabel=r"$\Lambda$ [meV]",ylabel=r"$\beta$",title="Earth-Moon differential solar acceleration")
    fig.colorbar(im,ax=ax,label=rf"$\log_{{10}}(|\eta_{{EM}}| / {llr_label})$")
    density_label=scientific_tex(solar_inputs["environment_density_kg_m3"])
    factors=solar_inputs["environment_density_factors"]
    ax.legend(handles=[Line2D([],[],color=c,ls=s,label=l) for c,s,l in [
        ("black","-",rf"$\rho_{{env}}={density_label}$ kg m$^{{-3}}$"),
        ("#d95f02","--",f"{factors[0]:g} x assumed density"),("#2166ac",":",f"{factors[2]:g} x assumed density")]],loc="lower right",fontsize=9)
    fig.savefig(dest/"solar_observability.png");plt.close(fig)

    gm=table(directory/"gm_degeneracy.csv")
    x=np.array([float(r["radius_au"]) for r in gm])
    fig,ax=plt.subplots(figsize=(8.2,3.6),layout="constrained")
    ax.plot(x,[float(r["universal_residual_over_newton"]) for r in gm],lw=2,label="Universal inverse-square term after fitting GM",c="#2166ac")
    ax.plot(x,[float(r["finite_range_residual_over_newton"]) for r in gm],lw=2,label="Finite-range example after fitting GM",c="#d95f02")
    ax.set(xlabel="Radius [au]",ylabel=r"Residual acceleration / $a_N$",title="Force residuals after fitting GM")
    ax.legend(fontsize=9);ax.grid(alpha=.15)
    fig.savefig(dest/"gm_degeneracy.png");plt.close(fig)

    validation_plot(directory, m, dest)


def validation_plot(directory, metrics, dest):
    """Separate the spherical literature test from the apparatus mesh audit."""
    history = table(directory/"benchmark_refinement.csv")
    n = np.array([int(r["cells_per_region"]) for r in history])
    accel = np.array([float(r["acceleration_m_s2"]) for r in history])/1.e-10
    reference = metrics["benchmarks"]["published_acceleration_m_s2"]/1.e-10
    base = metrics["numerical"]["cells_per_region"]
    blue, rust, ink = "#13638D", "#AE471A", "#16364B"
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 4.05), layout="constrained")
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#DAE2E8", lw=.8)
        ax.tick_params(labelsize=10)
    a.set_title("(a) Spherical benchmark", loc="left", color=ink, weight="bold")
    a.set_xscale("log", base=2)
    a.plot(n, accel, "o-", color=blue, lw=2.1, ms=6.2, label="Four-region finite volume")
    a.axhline(reference, ls="--", color=rust, lw=1.7, label=f"Elder et al. (2016): {reference:.1f}")
    a.set_xticks(n, [str(t) for t in n])
    a.set(xlabel="Cells per region", ylabel=r"Inward acceleration [$10^{-10}$ m s$^{-2}$]")
    a.margins(x=.075, y=.22)
    a.legend(loc="center right", bbox_to_anchor=(1., .48), fontsize=10, frameon=False)
    for i, align, offset in [(0, "left", (9, -5)), (-1, "right", (0, 9))]:
        a.annotate(f"{accel[i]:.4f}", (n[i], accel[i]), xytext=offset,
                   textcoords="offset points", ha=align, color=blue, weight="bold")

    audit = table(directory/"mesh_audit.csv")
    lams = np.array([float(r["lambda_ev"]) for r in audit])*1.e3
    changes = np.array([float(r["acceleration_relative_change"]) for r in audit])*100
    betas = np.array([float(r["beta"]) for r in audit])
    fid = ((lams == 1.e3*metrics["fiducial"]["lambda_ev"]) &
           (betas == metrics["fiducial"]["beta"]))
    corner = (np.isin(lams, [lams.min(), lams.max()]) &
              np.isin(betas, [betas.min(), betas.max()]) & ~fid)
    b.set_title(f"(b) Separate mesh audit: {base} to {2*base} cells", loc="left",
                color=ink, weight="bold")
    b.set_xscale("log")
    for mask, label, color, marker in (
        (corner, "Grid corners", blue, "s"),
        (~(corner | fid), "Near the upper limit", "#128071", "o"),
        (fid, "Reference point", rust, "D"),
    ):
        b.scatter(lams[mask], changes[mask], label=label, color=color, marker=marker, s=48)
    b.set(xlabel=r"$\Lambda$ [meV]", ylabel="Relative change in acceleration [%]",
          ylim=(0, changes.max()*1.15))
    b.set_xticks([.1, .3, 1., 3., 10.], ["0.1", "0.3", "1", "3", "10"])
    b.legend(loc="upper right", fontsize=9.5, frameon=False)
    j = changes.argmax()
    b.annotate(f"{changes[j]:.3f}%", (lams[j], changes[j]), xytext=(9, -3),
               textcoords="offset points", ha="left", color=ink, weight="bold")
    fig.savefig(dest/"physical_validation.png", dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    render(Path(__file__).resolve().parent/"results"/"physical")
