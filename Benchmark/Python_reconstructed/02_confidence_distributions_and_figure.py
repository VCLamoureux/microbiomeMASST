"""Inspect the benchmark distributions in a diagnostic plot. Use make_fig8.py for the five-panel Supplementary Figure 8."""
import csv,os,json,collections
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from config import *; from common import *
keys=file_keys(FILE_INFO); D={}
for lib,sub in LIBS:
    dm=collections.Counter(); cos=collections.Counter(); ions=collections.Counter(); d=VOLUME+sub
    for fn in os.listdir(d):
        if not fn.endswith("_matches.tsv"): continue
        with open(os.path.join(d,fn),newline='',encoding='utf-8',errors='replace') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                m=USI.match(row.get("USI") or "")
                if not m or (m.group(1)+"\x00"+strip_ext(os.path.basename(m.group(2)))) not in keys: continue
                try: x=float(row["Delta Mass"]); c=float(row["Cosine"]); p=int(float(row["Matching Peaks"]))
                except Exception: continue
                dm[round(x,2)+0.0]+=1
                if abs(x)>0: continue
                cos[round(c,2)]+=1; ions[min(p,15)]+=1
    D[lib]=(dm,cos,ions)
dm=collections.Counter(); cos=collections.Counter(); ions=collections.Counter()
with open(ENVEDA_HITS,newline='',encoding='utf-8',errors='replace') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row.get("matched")!="TRUE" or not (row.get("INCHIKEY") or "").strip(): continue
        cos[round(float(row["cosine"]),2)]+=1; ions[min(int(float(row["matching_peaks"])),15)]+=1
with open(ENVEDA_RAW,encoding='utf-8',errors='replace') as f:
    f.readline()
    for line in f:
        p=line.rstrip('\n').split('\t')
        if not p[0]: break      # duplicate block without feature_id starts here
        if (p[4]+"\x00"+strip_ext(os.path.basename(p[5]))) in keys: dm[round(float(p[1]),2)+0.0]+=1
D["enveda"]=(dm,cos,ions)
G=json.load(open(OUT+"threshold_grid.json"))
K=["nacyl_lipids","bilelib19","carnitine_synthetic","enveda"]
LAB={"nacyl_lipids":"N-acyl lipids","bilelib19":"Bile acids","carnitine_synthetic":"Synthetic carnitines","enveda":"Enveda (negative control)"}
COL={"nacyl_lipids":"#1b9e77","bilelib19":"#d95f02","carnitine_synthetic":"#7570b3","enveda":"#555555"}
fig,ax=plt.subplots(2,2,figsize=(7.2,6.2)); bins=np.round(np.arange(0.70,1.0001,0.01),2)
for k in K:
    c=D[k][1]; t=sum(c.values()); ax[0,0].step(bins,[100*c.get(b,0)/t for b in bins],where='mid',color=COL[k],ls='--' if k=='enveda' else '-',label=LAB[k])
for i,k in enumerate(K):
    c=D[k][2]; t=sum(c.values()); y=[100*c.get(n,0)/t for n in range(4,12)]+[100*sum(v for n,v in c.items() if n>=12)/t]
    ax[0,1].bar(np.arange(9)+(i-1.5)*0.2,y,0.2,color=COL[k])
xs=np.round(np.arange(-0.05,0.0501,0.01),2)
for k in K:
    c=D[k][0]; t=sum(c.values()); y=[100*c.get(round(x,2)+0.0,0)/t for x in xs]
    ax[1,0].plot(xs,[v if v>0 else np.nan for v in y],marker='o',ms=3,color=COL[k],ls='--' if k=='enveda' else '-')
cs=[0.70,0.75,0.80,0.85,0.90,0.95]
for k in K:
    for n,ls in ((4,'-'),(6,':')):
        y=[G[k]["%.2f_%d"%(c,n)]["pct_standardized"] for c in cs]; ax[1,1].plot(cs,[v if v>0 else np.nan for v in y],marker='o',ms=3,color=COL[k],ls=ls)
ax[1,0].set_yscale('log'); ax[1,1].set_yscale('log'); ax[0,0].legend(frameon=False,fontsize=7)
for a,t in zip(ax.flat,["a  Cosine similarity","b  Matched fragment ions","c  Precursor delta mass","d  Threshold sensitivity"]): a.set_title(t,loc='left',fontweight='bold')
fig.tight_layout(); fig.savefig(OUT+"benchmark_diagnostics.pdf")
