"""Mass flow and recovery against time for the unsteady run:  python scripts/urans_post.py cases/bli2_mid_urans"""
import glob, re, sys, json
import numpy as np
import meshio

C = sys.argv[1]
U0, H_IN = 50.0, 0.06
rows = []
files = sorted(glob.glob(f"{C}/VTK/*_*/internal.vtu"), key=lambda p: int(re.findall(r"_(\d+)/internal", p)[0]))
for f in files:
    t = 0.005 * (len(rows) + 1)
    m = meshio.read(f)
    pts = m.points.astype(float); hx = m.cells[0].data
    cd = {k: v[0].astype(float) for k, v in m.cell_data.items()}
    U, p = cd["U"], cd["p"]
    xc = pts[hx][:, :, 0].mean(1); yc = pts[hx][:, :, 1].mean(1)
    pt = p + 0.5 * (U[:, 0] ** 2 + U[:, 1] ** 2)

    def col(x0, y0, y1):
        i = np.where((yc >= y0) & (yc <= y1) & (np.abs(xc - x0) < 0.03))[0]
        xn = xc[i][np.argmin(np.abs(xc[i] - x0))]
        i = i[np.abs(xc[i] - xn) < 1e-6]
        return i[np.argsort(yc[i])]

    PT0 = pt[col(-1.5, 0.3, 0.9)].mean()
    ia = col(1.395, -0.2, -0.05); ya = yc[ia]; dy = np.gradient(ya); ua = U[ia, 0]
    q = (ua * dy).sum(); PR = (pt[ia] * ua * dy).sum() / q / PT0
    duct = (xc > 0.0) & (yc < 0.058) & (yc > -0.2)
    ext = (xc > 0.0) & (xc < 1.0) & (yc > 0.07) & (yc < 0.09)
    rows.append((t, q / (U0 * H_IN), PR, U[duct, 0].min(), U[ext, 0].min()))
a = np.array(rows)
np.savetxt("urans_series.txt", a, header="t MFR PR minUx_duct minUx_ext")
w = a[:, 0] >= a[-1, 0] - 0.06
print(f"snapshots: {len(a)}  t = {a[0,0]:.3f} .. {a[-1,0]:.3f} s")
print("first :  MFR=%.4f PR=%.4f" % (a[0, 1], a[0, 2]))
print("last  :  MFR=%.4f PR=%.4f" % (a[-1, 1], a[-1, 2]))
print("window mean: MFR=%.4f PR=%.4f | PR peak-to-peak=%.5f MFR p-p=%.5f" %
      (a[w, 1].mean(), a[w, 2].mean(), np.ptp(a[w, 2]), np.ptp(a[w, 1])))
print("min Ux duct (all t)=%.2f  min Ux near cowl=%.2f" % (a[:, 3].min(), a[:, 4].min()))
