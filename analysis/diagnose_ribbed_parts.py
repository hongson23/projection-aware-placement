"""E7 Ed diagnostics (NOT reviewed): per part, per run (seed 8101-8103, u5/p4/p8): difference due to housing or to pairs, by size/thin/hole; voxel HD before<->after on the same grid."""
import json, numpy as np, sys
from scipy import ndimage as ndi
from scipy.stats import spearmanr
h=0.05; MM=10.0; T_SHELL=0.3; DELM=np.sqrt(3)*h
SP=json.load(open("../../../e7mini/dac_ta_e7mini_tl0.65.json")); SHELL=SP["vo"]
META={("ck_t"+r["id"]):r for r in json.load(open("../../../e7mini/ket_qua/chon_40_kt_hop_le.json"))["chon"]}
def sd_box(P,c,b):
    q=np.abs(P-np.array(c))-np.array(b); return np.linalg.norm(np.maximum(q,0),axis=-1)+np.minimum(q.max(-1),0)
def sd_cylinder(P,c,r,z0,z1):
    d1=np.linalg.norm(P[:,:2]-np.array(c[:2]),axis=-1)-r; d2=np.abs(P[:,2]-(z0+z1)/2)-(z1-z0)/2
    return np.minimum(np.maximum(d1,d2),0)+np.linalg.norm(np.stack([np.maximum(d1,0),np.maximum(d2,0)],-1),axis=-1)
def phi_vo(P):
    f0=sd_box(P,[0,0,0],SHELL["nua_canh"]); fg=np.full(len(P),-1e9); ft=np.full(len(P),-1e9)
    for g in SHELL["gan"]: fg=np.maximum(fg,-sd_box(P,g["tam"],g["nua"]))
    for t in SHELL["tru"]: ft=np.maximum(ft,-sd_cylinder(P,t["tam"],t["r"],t["z"][0],t["z"][1]))
    f=np.maximum(np.maximum(f0,fg),ft); nguon=np.where((fg>=f0)&(fg>=ft),1,np.where(ft>=f0,2,0)); return f,nguon
def hd_vox(a,b):
    if not a.any() or not b.any(): return float("nan")
    da=ndi.distance_transform_edt(~b)[a].max(); db=ndi.distance_transform_edt(~a)[b].max(); return float(max(da,db)*h*MM)
ROWS=[]
for s in (8101,8102,8103):
  for a in ("u5","p4","p8"):
    id_=f"e7_ed_{a}_{s}"; D=json.load(open(f"do/{id_}.json")); T=json.load(open(f"kq/{id_}/thong_tin.json")); ch=T["bao_cao_bo_tri"]["cau_hinh_chon"]
    a_pred="p4" if a=="p8" else a
    dbf=f"chan_doan/db/{a_pred}_{s}_k{ch}/thong_tin_dubao.json"
    try: PARTS=json.load(open(dbf))["ket_qua"]["goc"]["bo_phan"] if (a!="p8" or ch<4) else {}
    except FileNotFoundError: PARTS={}
    z=np.load(f"kq/{id_}/dau_hop.npz")
    for k,ct in D["chi_tiet"].items():
        shp=tuple(int(x) for x in z[f"{k}__shp"]); n=int(np.prod(shp)); lo=z[f"{k}__lo"].astype(float)
        mt=np.unpackbits(z[f"{k}__truoc"])[:n].astype(bool).reshape(shp); ms=np.unpackbits(z[f"{k}__sau"])[:n].astype(bool).reshape(shp)
        khac=mt&~ms; them=ms&~mt
        idx=np.argwhere(khac); P=(idx+lo)*h; fv,cmpt=phi_vo(P) if len(P) else (np.zeros(0),np.zeros(0,int))
        in_shell_band=fv+T_SHELL+DELM>-1e-9
        tt=T["tu_the"][k]; me=META[tt["khuon"]]; Vt=mt.sum()*h**3
        r_in=ndi.distance_transform_edt(mt).max()*h if mt.any() else 0
        ROWS.append(dict(s=s,a=a,k=k,khuon=tt["khuon"],s_co=tt["s"],V=Vt,lost=khac.sum()*h**3,them=int(them.sum()),
            lost_vo=float(in_shell_band.sum())*h**3,lost_gan=float((in_shell_band&(cmpt==1)).sum())*h**3,lost_tru=float((in_shell_band&(cmpt==2)).sum())*h**3,lost_thanh=float((in_shell_band&(cmpt==0)).sum())*h**3,
            HD=ct["HD_mm"],HDvox=hd_vox(mt,ms) if khac.any() else 0.0,RR=ct["roi_rac"]["HD_mm"],b1g=ct["roi_rac"]["b1_goc"],
            topo_doi=(ct["topo"][:2]!=ct["topo_sau"][:2]) if ct["topo"] else None,
            day_rel=me["do_day_p50"]/35.0,r_in_mm=r_in*MM,Dhat=(PARTS.get(k) or [None])[0],doi_tac=(PARTS.get(k) or [None,None,None])[2]))
json.dump(ROWS,open("chan_doan/chi_tiet_ed.json","w"))
import collections
def tong(rs,f): return sum(r[f] for r in rs)
print("== totals per run: lost% , share due to housing (rib/boss/wall), share due to pairs; HD max (mm) and part; source of HD max")
for s in (8101,8102,8103):
  for a in ("u5","p4","p8"):
    rs=[r for r in ROWS if r["s"]==s and r["a"]==a]; V=tong(rs,"V"); L=tong(rs,"lost")
    m=max(rs,key=lambda r:r["HD"] or 0); mv=max(rs,key=lambda r:r["HDvox"] or 0)
    print(s,a,"lost%%=%.2f vo=%.2f (gan %.2f tru %.2f thanh %.2f) cap=%.2f | HDmax=%.2f %s Dhat=%s doi_tac=%s lost_i=%.1f%% vo_i=%.0f%% | HDvox max=%.2f %s | them_vox=%d"%(
      100*L/V,100*tong(rs,"lost_vo")/V,100*tong(rs,"lost_gan")/V,100*tong(rs,"lost_tru")/V,100*tong(rs,"lost_thanh")/V,100*(L-tong(rs,"lost_vo"))/V,
      m["HD"],m["khuon"],None if m["Dhat"] is None else round(m["Dhat"]*MM,2),m["doi_tac"],100*m["lost"]/m["V"],100*m["lost_vo"]/max(m["lost"],1e-12),mv["HDvox"],mv["khuon"],tong(rs,"them")))
print("== by group (sum over 3 seeds): lost% within group; part count")
for a in ("u5","p4","p8"):
  rs=[r for r in ROWS if r["a"]==a]; Vs=np.array([r["V"] for r in rs]); q=np.quantile(Vs,[1/3,2/3])
  for ten,f in (("nho",lambda r:r["V"]<=q[0]),("vua",lambda r:q[0]<r["V"]<=q[1]),("lon",lambda r:r["V"]>q[1]),("mong(r_in<1mm)",lambda r:r["r_in_mm"]<1.0),("day(r_in>=1mm)",lambda r:r["r_in_mm"]>=1.0),("co_lo",lambda r:r["b1g"]>=1),("khong_lo",lambda r:r["b1g"]==0)):
    g=[r for r in rs if f(r)]; print(a,ten,len(g),"lost%%=%.2f pen_total=%.2f shell=%.2f pair=%.2f HDmax=%.2f"%(100*tong(g,"lost")/tong(g,"V"),100*tong(g,"lost")/Vs.sum(),100*tong(g,"lost_vo")/Vs.sum(),100*(tong(g,"lost")-tong(g,"lost_vo"))/Vs.sum(),max(r["HD"] or 0 for r in g)))
print("== Dhat (predicted) ~ measured HD (mm), Spearman, per method")
for a in ("u5","p4"):
  rs=[r for r in ROWS if r["a"]==a and r["Dhat"] is not None and r["HD"] is not None]
  print(a,len(rs),spearmanr([r["Dhat"] for r in rs],[r["HD"] for r in rs]),"median HD/Dhat (Dhat>h):",np.median([r["HD"]/(r["Dhat"]*MM) for r in rs if r["Dhat"]>h]))
  for t in ("mang","nho_cung_loai"):
    g=[r for r in rs if r["doi_tac"]==t]; print("   doi_tac",t,len(g),"lost_vo/lost=%.2f"%(tong(g,"lost_vo")/max(tong(g,"lost"),1e-12)),"Dhat tv %.2f HD tv %.2f"%(np.median([r["Dhat"]*MM for r in g]),np.median([r["HD"] for r in g])))
print("== measured HD vs voxel HD (same grid), difference")
d=[abs(r["HD"]-r["HDvox"]) for r in ROWS if r["HD"] is not None and r["lost"]>0]; print("median |HD-HDvox| mm",np.median(d),"max",max(d))
print("== top 8 parts with the largest HD per method")
for a in ("u5","p4"):
  for r in sorted([r for r in ROWS if r["a"]==a],key=lambda r:-(r["HD"] or 0))[:8]:
    print(a,r["s"],r["k"],r["khuon"],"HD=%.2f HDvox=%.2f RR=%.2f lost=%.1f%% vo=%.0f%%(gan %.0f%%) Dhat=%s %s r_in=%.2fmm b1g=%d topo_doi=%s"%(r["HD"],r["HDvox"],r["RR"] or -1,100*r["lost"]/r["V"],100*r["lost_vo"]/max(r["lost"],1e-12),100*r["lost_gan"]/max(r["lost"],1e-12),None if r["Dhat"] is None else round(r["Dhat"]*MM,2),r["doi_tac"],r["r_in_mm"],r["b1g"],r["topo_doi"]))
