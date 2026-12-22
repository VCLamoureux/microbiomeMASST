"""Enveda monomer and dimer check using the full metadata export. The queried subset for Supplementary Table S11 has a separate denominator."""
import csv,re,collections
from config import *; from common import *
M={'C':12.0,'H':1.0078250319,'N':14.0030740052,'O':15.9949146221,'S':31.97207069,'P':30.97376151,'F':18.99840320,'Cl':34.96885271,'Br':78.9183376,'I':126.904468,'Si':27.9769265,'B':11.0093055,'Se':79.9165218}
def mono(f):
    m=0.0
    for el,n in re.findall(r'([A-Z][a-z]?)(\d*)',f):
        if el not in M: return None
        m+=M[el]*(int(n) if n else 1)
    return m
H=1.00727646688; NA=22.98922; NH4=18.033823; K=38.963158
POS={'M+H':lambda m:m+H,'M+Na':lambda m:m+NA,'M+NH4':lambda m:m+NH4,'M+K':lambda m:m+K,'2M+H':lambda m:2*m+H,'2M+Na':lambda m:2*m+NA,'2M+NH4':lambda m:2*m+NH4,'2M+K':lambda m:2*m+K}
NEG={'M-H':lambda m:m-H,'M+Cl':lambda m:m+34.969402,'2M-H':lambda m:2*m-H}
matched=set()
with open(ENVEDA_HITS,newline='',encoding='utf-8',errors='replace') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        if row.get("matched")=="TRUE" and (row.get("INCHIKEY") or "").strip(): matched.add(row["feature_id"])
tot=collections.Counter(); mt=collections.Counter()
with open(ENVEDA_META,newline='',encoding='utf-8',errors='replace') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        m=mono(row.get("MOLECULAR_FORMULA") or "")
        try: pm=float(row["PEPMASS"])
        except Exception: continue
        if m is None: cls="unparsed"
        else:
            d,k=min((abs(fn(m)-pm),k) for k,fn in (NEG if "Negative" in (row.get("IONIZATION_MODE") or "") else POS).items())
            cls=("dimer" if k.startswith("2M") else "monomer") if d<=0.01 else "unassigned"
        tot[cls]+=1; mt[cls]+=row["SCANS"] in matched
for c in tot: print(c,tot[c],mt[c],"%.4f%%"%(100*mt[c]/tot[c]))
