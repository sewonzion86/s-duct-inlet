"""Mass flow, recovery and distortion of one steady run, with a figure.

    python scripts/post.py cases/bli2_mid bli2_mid "Coarse mesh, back-pressure +300"

Writes rep_<tag>.png and rep_<tag>.json into the current folder. Needs numpy, matplotlib and meshio.
"""
import glob, re, sys, json
import numpy as np
import meshio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

U0, NU, RHO, THK, H_IN, OFF, LD = 50.0, 1.5e-5, 1.225, 0.01, 0.06, 0.15, 0.6
sm = lambda t: 3 * t * t - 2 * t ** 3
lower = lambda x: -OFF * sm(np.clip(x / LD, 0, 1))
upper = lambda x: H_IN - OFF * sm(np.clip(x / LD, 0, 1))


def load(vtu):
    m = meshio.read(vtu)
    pts = m.points.astype(float); hx = m.cells[0].data
    P8 = pts[hx]
    q = P8[P8[:, :, 2] < 0.005].reshape(len(hx), 4, 3)[:, :, :2]
    c = q.mean(1, keepdims=True)
    q = np.take_along_axis(q, np.argsort(np.arctan2(q[:, :, 1] - c[:, :, 1], q[:, :, 0] - c[:, :, 0]), axis=1)[:, :, None], axis=1)
    d = {k: v[0].astype(float) for k, v in m.cell_data.items()}
    d["xc"], d["yc"], d["quads"] = P8[:, :, 0].mean(1), P8[:, :, 1].mean(1), q
    return d


def latest_vtu(case):
    return sorted(glob.glob(f"{case}/VTK/*_*/internal.vtu"), key=lambda p: int(re.findall(r"_(\d+)/internal", p)[0]))[-1]


def column(d, x0, y0, y1):
    xc, yc = d["xc"], d["yc"]
    i = np.where((yc >= y0) & (yc <= y1) & (np.abs(xc - x0) < 0.03))[0]
    xn = xc[i][np.argmin(np.abs(xc[i] - x0))]
    i = i[np.abs(xc[i] - xn) < 1e-6]
    return i[np.argsort(yc[i])], xn


def phi_flow(case, name):
    tdir = sorted(glob.glob(f"{case}/[0-9]*"), key=lambda s: float(s.split("/")[-1]))[-1]
    t = open(f"{tdir}/phi").read(); i = t.index(f"    {name}\n")
    mm = re.search(r"value\s+nonuniform List<scalar>\s*\n?(\d+)\s*\(([^)]*)\)", t[i:i + 400000])
    return abs(np.array(mm.group(2).split(), float).sum()) / THK


def analyze(d, q_phi=None):
    U, p, xc, yc = d["U"], d["p"], d["xc"], d["yc"]
    um = np.hypot(U[:, 0], U[:, 1]); pt = p + 0.5 * um ** 2; d["pt"] = pt; d["um"] = um
    PT0 = pt[column(d, -1.5, 0.3, 0.9)[0]].mean()
    ia, _ = column(d, 1.395, -0.2, -0.05)
    ya = yc[ia] + 0.15; ua = U[ia, 0]; dy = np.gradient(ya)
    q_col = (ua * dy).sum()
    PR = (pt[ia] * ua * dy).sum() / q_col / PT0
    uav = q_col / dy.sum(); qav = 0.5 * uav ** 2
    cs = np.cumsum(dy); hh = cs[-1] / 6; pa = (pt[ia] * dy).sum() / dy.sum()
    vals = []
    for c0 in np.linspace(0, cs[-1] - hh, 80):
        s = (cs > c0) & (cs <= c0 + hh)
        if s.any(): vals.append((pt[ia] * dy)[s].sum() / dy[s].sum())
    DC = (pa - min(vals)) / qav
    ii, _ = column(d, 0.0025, 0.0, H_IN)
    wi = U[ii, 0] * np.gradient(yc[ii])
    lowE = wi[pt[ii] < 0.95 * PT0].sum() / wi.sum()
    ib, xb = column(d, -0.5, 0.0, 0.9)
    yb, ub = yc[ib], U[ib, 0]; ue = ub[yb > 0.3].mean()
    d99 = yb[np.argmax(ub >= 0.99 * ue)]
    q = d["quads"]
    cf = {}
    for name, sel, dist in [("plate", (xc < 0) & (yc < 1.5 * yc[xc < 0].min()), yc),
                            ("duct floor", (xc > 0) & (xc <= 1.4) & (yc - lower(xc) < 2e-5) & (yc - lower(xc) > 0), yc - lower(xc)),
                            ("duct ceiling", (xc > 0) & (xc <= 1.4) & (upper(xc) - yc < 2e-5) & (upper(xc) - yc > 0), upper(xc) - yc)]:
        i = np.where(sel)[0]; i = i[np.argsort(xc[i])]
        cf[name] = (xc[i], 2 * NU * np.sign(U[i, 0]) * um[i] / dist[i] / U0 ** 2)
    q_use = q_phi if q_phi is not None else q_col
    res = dict(q_aip_m2s=float(q_use), q_aip_column=float(q_col), mdot_kg_s_per_m=float(RHO * q_use),
               mdot_kg_s_for_10cm_span=float(RHO * q_use * 0.1),
               capture_height_mm=float(1000 * q_use / U0), MFR=float(q_use / (U0 * H_IN)),
               PR=float(PR), DC60_2D=float(DC), lowEnergy_fraction=float(lowE), PT_ref=float(PT0),
               p_inlet=float(np.mean(p[column(d, -1.99, 0.3, 0.9)[0]])), U_aip_avg=float(uav),
               delta99_mm=float(1000 * d99), minUx_duct=float(U[(xc > 0) & (yc < 0.058) & (yc > -0.2), 0].min()),
               plate_Cf_at_x_minus1=float(np.interp(-1.0, cf["plate"][0], cf["plate"][1])))
    return res, cf, (ya, pt[ia] / PT0, ii, ib)


def figure(d, res, cf, aux, title, path):
    q, xc, yc = d["quads"], d["xc"], d["yc"]
    PT0 = res["PT_ref"]
    fig, axs = plt.subplots(5, 1, figsize=(11, 16), gridspec_kw=dict(height_ratios=[1, 1, 1, 1, 1.05]))

    def fld(ax, val, cmap, lab, lo, hi, xl, yl):
        pc = PolyCollection(q, array=val, cmap=cmap, edgecolors="face", linewidths=0.15); pc.set_clim(lo, hi)
        ax.add_collection(pc); ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal")
        plt.colorbar(pc, ax=ax, label=lab, shrink=0.85, pad=0.01); ax.set_ylabel("y [m]")
    fld(axs[0], d["um"], "turbo", "|U| [m/s]", 0, 70, (-0.25, 1.45), (-0.2, 0.17))
    axs[0].set_title(title + f"\nmass flow = {res['mdot_kg_s_per_m']:.3f} kg/s per m span | capture ratio {res['MFR']:.3f} | PR_AIP {res['PR']:.3f} | DC60(2D) {res['DC60_2D']:.2f}", fontsize=10)
    fld(axs[1], d["pt"] / PT0, "viridis", "p_t / p_t,ref", 0, 1.02, (-0.25, 1.45), (-0.2, 0.17))
    from matplotlib.colors import TwoSlopeNorm
    pc = PolyCollection(q, array=d["U"][:, 0], cmap="RdBu_r", edgecolors="face", linewidths=0.15)
    pc.set_norm(TwoSlopeNorm(vmin=-20, vcenter=0, vmax=70))
    axs[2].add_collection(pc); axs[2].set_xlim(-0.05, 0.75); axs[2].set_ylim(-0.17, 0.09); axs[2].set_aspect("equal")
    plt.colorbar(pc, ax=axs[2], label="u_x [m/s]  (blue = reverse flow)", shrink=0.85, pad=0.01); axs[2].set_ylabel("y [m]")
    axs[2].set_title("Zoom on lip and bend: axial velocity (reverse flow shown blue)", fontsize=9)
    fld(axs[3], d["p"] / (0.5 * U0 ** 2), "coolwarm", "p / (0.5 U_inf^2)", -1.5, 1.2, (-0.25, 1.45), (-0.2, 0.17))
    ax = axs[4]
    xp, cfp = cf["plate"]
    ax.plot(xp[xp > -1.95], cfp[xp > -1.95], "C0", label="plate Cf (first cell)")
    xx = np.linspace(-1.9, -0.05, 50); ax.plot(xx, 0.0592 * (U0 * (xx + 2) / NU) ** -0.2, "k--", lw=1, label="turbulent flat-plate 0.0592 Re_x^-0.2")
    ax.set_ylim(0, 0.006); ax.set_xlim(-2, 0.05); ax.grid(alpha=.3)
    ax.set_xlabel("x [m]  (plate; inlet lip at x = 0)"); ax.set_ylabel("Cf"); ax.legend(fontsize=8, loc="upper right")
    ya, ptn, _, _ = aux
    a2 = ax.inset_axes([0.55, 0.06, 0.3, 0.3]); a2.plot(ptn, ya * 1000, "r"); a2.set_title("AIP p_t/p_t,ref vs height [mm]", fontsize=7)
    a2.tick_params(labelsize=7); a2.set_xlim(0, 1.1); a2.grid(alpha=.3)
    plt.tight_layout(); plt.savefig(path, dpi=100); plt.close(fig)


if __name__ == "__main__":
    case, tag, title = sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else sys.argv[2]
    d = load(latest_vtu(case))
    qp = phi_flow(case, "aip")
    res, cf, aux = analyze(d, qp)
    res["tag"], res["cells"] = tag, int(len(d["xc"]))
    res["mass_balance_err_pct"] = float(100 * (phi_flow(case, "inlet") - phi_flow(case, "outlet") - qp) / phi_flow(case, "inlet"))
    log = open(f"{case}/log.simpleFoam").read()
    res["iterations"] = int(re.findall(r"^Time = (\d+)", log, re.M)[-1])
    figure(d, res, cf, aux, title, f"rep_{tag}.png")
    json.dump(res, open(f"rep_{tag}.json", "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("cells", "iterations", "mdot_kg_s_per_m", "MFR", "PR", "DC60_2D", "minUx_duct", "mass_balance_err_pct", "plate_Cf_at_x_minus1")}))
