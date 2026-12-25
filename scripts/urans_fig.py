"""Mean and fluctuating speed of the unsteady run. Run urans_post.py first."""
import glob,re,numpy as np,meshio,json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm
C="cases/bli2_mid_urans"
fs=sorted(glob.glob(f"{C}/VTK/*_*/internal.vtu"),key=lambda p:int(re.findall(r"_(\d+)/internal",p)[0]))
sel=fs[-20:]
Us=[];Ps=[]
for f in sel:
    m=meshio.read(f); Us.append(m.cell_data["U"][0].astype(float)); Ps.append(m.cell_data["p"][0].astype(float))
pts=m.points.astype(float); hx=m.cells[0].data
P=pts[hx]; z=P[:,:,2]; 
quads=[]
for i in range(len(hx)):
    pp=P[i][P[i][:,2]<=P[i][:,2].min()+1e-9][:,:2]
    c=pp.mean(0); o=np.argsort(np.arctan2(pp[:,1]-c[1],pp[:,0]-c[0])); quads.append(pp[o])
Us=np.array(Us); Um=Us.mean(0); Ur=Us.std(0)
Ux_m=Um[:,0]; Ux_r=Ur[:,0]; Ux_last=Us[-1][:,0]
a=np.loadtxt("urans_series.txt")
fig=plt.figure(figsize=(14,11)); gs=fig.add_gridspec(3,2,height_ratios=[1,1,1])
ax=fig.add_subplot(gs[0,:]); ax.plot(a[:,0],a[:,2],"C0",label="PR (total-pressure recovery)"); ax.set_ylabel("PR"); ax.set_xlabel("t [s]"); ax.grid(alpha=.3)
a2=ax.twinx(); a2.plot(a[:,0],a[:,1],"C3",label="MFR"); a2.set_ylabel("MFR (capture ratio)")
ax.set_title("URANS coarse mesh, back-pressure +300: AIP PR and MFR vs time (restart from RANS)")
ax.axvspan(a[-20,0],a[-1,0],color="y",alpha=.2)
def panel(g,vals,cm,title,lab,norm=None,vmin=None,vmax=None):
    ax=fig.add_subplot(g); pc=PolyCollection(quads,array=vals,cmap=cm,edgecolors="face",linewidths=.15)
    if norm: pc.set_norm(norm)
    else: pc.set_clim(vmin,vmax)
    ax.add_collection(pc); ax.set_xlim(-0.05,1.45); ax.set_ylim(-0.19,0.1); ax.set_aspect("equal")
    ax.set_title(title,fontsize=10); plt.colorbar(pc,ax=ax,label=lab,shrink=.8,pad=.01); ax.set_xlabel("x [m]"); return ax
panel(gs[1,0],Ux_last,"RdBu_r","instantaneous u_x, t=0.30 s","u_x [m/s]",norm=TwoSlopeNorm(vmin=-25,vcenter=0,vmax=70))
panel(gs[1,1],Ux_m,"RdBu_r","mean u_x (t=0.20-0.30 s)","u_x [m/s]",norm=TwoSlopeNorm(vmin=-25,vcenter=0,vmax=70))
panel(gs[2,0],Ux_r,"viridis","RMS of u_x (t=0.20-0.30 s)","u_x' [m/s]",vmin=0,vmax=15)
sp=np.hypot(Um[:,0],Um[:,1]); panel(gs[2,1],sp,"turbo","mean |U|","|U| [m/s]",vmin=0,vmax=60)
plt.tight_layout(); plt.savefig("rep_urans_mid.png",dpi=110)
w=a[:,0]>=0.2
rev=(Ux_m<0)&(np.array([q.mean(0)[1] for q in quads])<0.058)&(np.array([q.mean(0)[0] for q in quads])>0)
json.dump(dict(window="0.20-0.30 s",MFR_mean=a[w,1].mean(),PR_mean=a[w,2].mean(),PR_std=a[w,2].std(),PR_min=a[w,2].min(),PR_max=a[w,2].max(),
 mdot_kg_s_per_m=1.225*a[w,1].mean()*50*0.06,minUx_mean_duct=float(Ux_m[np.array([q.mean(0)[1] for q in quads])<0.058].min()),reverse_cells_mean=int(rev.sum())),open("rep_urans_mid.json","w"),indent=1)
print(open("rep_urans_mid.json").read())
