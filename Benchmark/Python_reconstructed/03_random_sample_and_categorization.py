"""Supplementary Table S20. Sample 50 retrieved structures and export their representative spectra. GNPS2 searches and annotation review were separate steps. Ties in cosine are resolved by more matched ions, then input row order."""
import csv,os,re,json,random,collections,math
from config import *; from common import *
NONSAMPLE=re.compile(r'(?:^|[^a-z])(blank|blk|blnk|solvent|qc|pool|pooled|sqc|iqc|std|standard|standards|calib|mix)(?:[^a-z]|$)',re.I)
S=collections.defaultdict(lambda:{"hits":0,"ds":set(),"files":set(),"best":None,"meta":None})
with open(ENVEDA_HITS,newline='',encoding='utf-8',errors='replace') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        ik=(row.get("INCHIKEY") or "").strip()
        if row.get("matched")!="TRUE" or not ik: continue
        c=float(row["cosine"]); p=int(float(row["matching_peaks"])); d=S[ik]
        d["hits"]+=1; d["ds"].add(row["dataset"]); d["files"].add((row["dataset"],row["sample_name"]))
        if d["best"] is None or (c,p)>d["best"][0]:
            d["best"]=((c,p),"mzspec:%s:%s:scan:%s"%(row["dataset"],row["file"],row["scan"]),row["feature_id"],row.get("PEPMASS"),row.get("ADDUCT"))
        if d["meta"] is None: d["meta"]={k:row.get(k) for k in ("TITLE","MOLECULAR_FORMULA","SMILES","ENAMINE CATALOG ID")}
random.seed(20261117)
sample=random.sample(sorted(S),50)
os.makedirs(OUT,exist_ok=True)
json.dump([{"inchikey":k,**S[k]["meta"],"n_hits":S[k]["hits"],"n_datasets":len(S[k]["ds"]),"best_cosine":S[k]["best"][0][0],
            "best_ions":S[k]["best"][0][1],"best_usi":S[k]["best"][1],"feature_id":S[k]["best"][2],
            "pepmass":S[k]["best"][3],"adduct_label":S[k]["best"][4]} for k in sample],open(OUT+"random_sample_50.json","w"),indent=1)
def wilson(x,n,z=1.96):
    p=x/n; den=1+z*z/n; c=p+z*z/(2*n); h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n)); return 100*(c-h)/den,100*(c+h)/den
print("S20 sample written. Wilson CI example for 2/50",wilson(2,50))
