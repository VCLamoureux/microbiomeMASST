"""Supplementary Table S18. Retrieval across cosine x matched-ion thresholds for all four libraries.
A spectrum counts as retrieved only if ONE match meets both criteria (conjunctive), with delta mass = 0,
in a microbiomeMASST file. Reports % structures with >=1 retrieved spectrum and the one-spectrum
standardized rate. Validation: at (0.70, 4) reproduces S11 exactly (77.44/74.93, 92.76/65.51, 24.88/19.09, 2.80/0.68)."""
import csv,os,json,collections
from config import *; from common import *
GRID=[(c,p) for p in (4,5,6,7,8) for c in (0.70,0.75,0.80,0.85,0.90,0.95)]
keys=file_keys(FILE_INFO); OUTD={}
def finish(name,sp2st,qper,ms):
    res={}
    for g in GRID:
        m=collections.Counter(sp2st[s] for s in ms[g] if s in sp2st)
        S=list(qper)
        res["%.2f_%d"%g]={"structures_queried":len(S),"structures_matched":sum(1 for s in S if m[s]),
            "pct_any":100*sum(1 for s in S if m[s])/len(S),
            "pct_standardized":100*sum(min(m[s],qper[s])/qper[s] for s in S)/len(S),
            "spectra_matched":len(ms[g])}
    OUTD[name]=res; print(name,res["0.70_4"])
for lib,sub in LIBS:
    a2s={}; q=collections.Counter()
    with open(SUMMARY_DIR+lib+"_per_accession.tsv",newline='',encoding='utf-8') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            sk=(row.get("structure_key") or "").strip()
            if sk and sk!="NA": a2s[row["accession"]]=sk; q[sk]+=1
    d=VOLUME+sub; ms={g:set() for g in GRID}
    for fn in os.listdir(d):
        if not fn.endswith("_matches.tsv"): continue
        acc=fn.split("_")[-2]
        with open(os.path.join(d,fn),newline='',encoding='utf-8',errors='replace') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                try:
                    if abs(float(row["Delta Mass"]))>0: continue
                    c=float(row["Cosine"]); p=int(float(row["Matching Peaks"]))
                except Exception: continue
                m=USI.match(row.get("USI") or "")
                if not m or (m.group(1)+"\x00"+strip_ext(os.path.basename(m.group(2)))) not in keys: continue
                for g in GRID:
                    if c>=g[0] and p>=g[1]: ms[g].add(acc)
    finish(lib,a2s,q,ms)
q={}
with open(SUMMARY_DIR+"enveda_spectrum_multiplicity_by_structure.tsv",newline='') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row["INCHIKEY"].strip(): q[row["INCHIKEY"].strip()]=int(row["n_query_spectra"])
f2s={}; ms={g:set() for g in GRID}
with open(ENVEDA_HITS,newline='',encoding='utf-8',errors='replace') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        ik=(row.get("INCHIKEY") or "").strip()
        if row.get("matched")!="TRUE" or not ik or not row.get("feature_id"): continue   # rows without feature_id are duplicates (see README)
        c=float(row["cosine"]); p=int(float(row["matching_peaks"])); f2s[row["feature_id"]]=ik
        for g in GRID:
            if c>=g[0] and p>=g[1]: ms[g].add(row["feature_id"])
finish("enveda",f2s,q,ms)
os.makedirs(OUT,exist_ok=True); json.dump(OUTD,open(OUT+"threshold_grid.json","w"),indent=1)
