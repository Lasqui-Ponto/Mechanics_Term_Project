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


def render(directory):
    directory = Path(directory)
    dest = directory.parents[1]/"figures_physical"
    dest.mkdir(exist_ok=True)
    m = json.loads((directory/"physical_metrics.json").read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,
                         "axes.titlesize":12,"axes.labelsize":11,
                         "savefig.dpi":180,"axes.spines.top":False,"axes.spines.right":False})
    upper = m["inputs"]["measurement"]["attractive_acceleration_upper_95_m_s2"]
    reference_lambda_mev = 1000*m["inputs"]["elder2016"]["lambda_ev"]
    lab = table(directory/"lab_projection.csv")
    x,y,signal = grid(lab,"a_literature_scaled_m_s2")
    _,_,sphere = grid(lab,"a_sphere_m_s2")
    _,_,thin = grid(lab,"a_thin_m_s2")
    good = boolean_grid(lab,"scaling_checks_pass")
    fig,axes = plt.subplots(1,2,figsize=(12.4,4.6),layout="constrained")
    ax=axes[0]
    ax.set_facecolor("#dedede")
    z=np.ma.masked_where(~good,np.log10(signal/upper))
    im=ax.pcolormesh(x*1000,y,z,cmap="RdBu_r",vmin=-4,vmax=2,shading="nearest",rasterized=True)
    for zz,color,style in [(signal,"black","-"),(sphere,"#f0a202","--"),(thin,"#7b3294",":")]:
        contour(ax,x*1000,y,np.ma.masked_where(~good,zz),upper,colors=[color],linestyles=style,linewidths=1.8)
    ax.axvline(reference_lambda_mev,color="#555555",lw=.8,ls="--")
    ax.set(title="(a) Signal / 2015 acceleration limit",xlabel=r"$\Lambda$ [meV]",ylabel=r"$\beta=M_{Pl}/M_c$")
    fig.colorbar(im,ax=ax,label=r"$\log_{10}(a_{\rm published\ scaling}/a_{95})$")
    axes[0].legend(handles=[Line2D([],[],c=c,ls=s,label=l) for c,s,l in [
        ("black","-","Published 3D scaling"),("#f0a202","--","Spherical nonlinear"),("#7b3294",":","Spherical thin shell")]],fontsize=8,loc="lower left")
    ax=axes[1]
    _,_,bias=grid(lab,"approximation_bias_over_reported_uncertainty")
    z=np.ma.masked_where(~good,np.log10(np.maximum(bias,1e-20)))
    ax.set_facecolor("#dedede")
    im=ax.pcolormesh(x*1000,y,z,cmap="magma",vmin=-5,vmax=1,shading="nearest",rasterized=True)
    contour(ax,x*1000,y,z,0,colors="cyan",linewidths=1.3)
    ax.set(title="(b) Thin-shell bias / measurement uncertainty",xlabel=r"$\Lambda$ [meV]",ylabel=r"$\beta$")
    fig.colorbar(im,ax=ax,label=r"$\log_{10}(|a_{thin}-a_{sphere}|/u_{2015})$")
    for ax in axes: ax.set_xscale("log");ax.set_yscale("log")
    fig.savefig(dest/"laboratory_projection.png");plt.close(fig)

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

    qrows=table(directory/"probe_response.csv")
    radii=np.array([float(row["radius_m"]) for row in qrows])
    qs=np.array([float(row["charge"]) for row in qrows])
    fig,axes=plt.subplots(1,2,figsize=(11.5,3.9),layout="constrained")
    axes[0].loglog(radii*1e6,qs,c="#2166ac",lw=2)
    probes=m["inputs"]["probes"]
    probe_radius_um=probes["bulk_radius_m"]*1e6
    axes[0].scatter([probe_radius_um],[m["fiducial"]["bulk_charge"]],c="#d95f02",zorder=5,label=f"{probe_radius_um:g} um bulk probe")
    axes[0].axhline(1,color="gray",ls="--",label="Unscreened response")
    axes[0].set(xlabel="Silica-like probe radius [um]",ylabel=r"Calculated $Q_t$",title="(a) Probe size and screening")
    axes[0].legend(fontsize=9)
    axes[1].plot(r*100,-profiles["acceleration_m_s2"]*1e6,label="Unscreened atom",c="#2166ac")
    from .physical_model import PhysicalParameters,response_charge
    fiducial=PhysicalParameters(m["fiducial"]["lambda_ev"],m["fiducial"]["beta"])
    qt,_=response_charge(fiducial,profiles["field_ev"],probes["bulk_radius_m"],probes["bulk_density_kg_m3"])
    axes[1].plot(r*100,-qt*profiles["acceleration_m_s2"]*1e6,label="Bulk: local thin-shell response",c="#d95f02")
    axes[1].axhline(0,color="gray",lw=.6)
    axes[1].set(xlabel="Distance from source center [cm]",ylabel=r"Acceleration toward source [$\mu$m s$^{-2}$]",title="(b) Atom and bulk-probe acceleration")
    axes[1].legend(fontsize=9)
    for ax in axes: ax.grid(alpha=.16)
    fig.savefig(dest/"physical_probe_response.png");plt.close(fig)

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

    # Validation chart is generated from actual audit results, not mock data.
    b=m["benchmarks"]
    fig,axes=plt.subplots(1,2,figsize=(10.8,3.8),layout="constrained")
    axes[0].bar(["Published\nrounded","Independent\nfinite volume"],[b["published_acceleration_m_s2"]/1e-10,b["acceleration_m_s2"]/1e-10],color=["#888888","#2166ac"],width=.55)
    axes[0].set(ylabel=r"Acceleration [$10^{-10}$ m s$^{-2}$]",title="(a) Elder et al. spherical benchmark")
    audit=table(directory/"mesh_audit.csv")
    changes=np.array([float(row["acceleration_relative_change"]) for row in audit])*100
    axes[1].bar(np.arange(1,len(changes)+1),changes,color="#2166ac")
    axes[1].set(xlabel="Audited physical parameter point",ylabel="Force change on doubling resolution [%]",title="(b) Independent refinement of the new solver")
    fig.savefig(dest/"physical_validation.png");plt.close(fig)


if __name__ == "__main__":
    render(Path(__file__).resolve().parent/"results"/"physical")
