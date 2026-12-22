"""Recalculate the two annotated pairwise comparisons for modified Fig. 3b.
Python 3, standard library only. Run from any location with the two source TSVs beside this file.
"""
import csv,math
from pathlib import Path
root=Path(__file__).resolve().parent
def read(n):
 with open(root/n,encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(n,rows):
 with open(root/n,'w',encoding='utf-8',newline='') as f:
  w=csv.writer(f,delimiter='\t');w.writerows(rows)
s=read('spectra.tsv')
p=read('fragment_peaks.tsv')
def v(uid):
 return [(float(t['Fragment_mz']),float(t['Intensity'])) for t in p if t['Spectrum']==uid]
summary=[['Query_feature','Query_mz','Query_RT_min','Enalapril_node','Enalapril_mz','Enalapril_RT_min','Delta_mz_query_minus_reference','Modified_cosine','Matched_peaks_including_precursor','Matched_peaks_excluding_precursor','Tolerance_Da','Comparison_type']]
matches=[['Query_feature','Enalapril_node','Query_fragment_mz','Reference_fragment_mz','Applied_shift_Da','Residual_Da','Contribution_to_score','Precursor_pair']]
q=s[0]; a=v(q['Spectrum']);T=0.02
assert len(a)==14
for ref in s[1:]:
 b=v(ref['Spectrum']); shift=float(ref['Spectrum_precursor_mz'])-float(q['Spectrum_precursor_mz'])
 norm=math.sqrt(sum(y for x,y in a)*sum(y for x,y in b))
 pairs=[]
 for i,(x,y) in enumerate(a):
  for j,(xx,yy) in enumerate(b):
   d=min((0.,shift),key=lambda u:abs(xx-x-u))
   if abs(xx-x-d)<=T:pairs.append((math.sqrt(y*yy)/norm,i,j,d,xx-x-d))
 u=set();w=set();score=0.;precursor=0
 for weight,i,j,d,err in sorted(pairs,reverse=True):
  if i in u or j in w:continue
  u.add(i);w.add(j);score+=weight
  isprec=int(abs(a[i][0]-float(q['Spectrum_precursor_mz']))<=T and abs(b[j][0]-float(ref['Spectrum_precursor_mz']))<=T)
  precursor+=isprec
  matches.append([q['Node'],ref['Node'],a[i][0],b[j][0],round(d,8),round(err,8),weight,isprec])
 dm=float(q['Feature_mz'])-float(ref['Feature_mz'])
 summary.append([q['Node'],q['Feature_mz'],q['RT_min'],ref['Node'],ref['Feature_mz'],ref['RT_min'],round(dm,10),round(score,10),len(u),len(u)-precursor,T,'Pairwise spectral comparison'])
write('Figure_3b_comparisons.tsv',summary)
write('matched_peaks.tsv',matches)
