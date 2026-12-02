"""Combine published mouse log-rank results (no imputed or digitized event times)."""
from pathlib import Path
import csv, json, xml.etree.ElementTree as ET
from scipy import stats
root=Path(__file__).resolve().parent
# Numeric bounds are transcribed from the printed panels / verified caption. A '<' is retained.
rows=[
 ('lifespan','female',52,51,51,51,'0.0004','<0.0001'),
 ('lifespan','male',52,52,52,51,'0.0283','0.0006'),
 ('pooled','female',100,98,98,98,'<0.0001','<0.0001'),
 ('pooled','male',121,120,121,120,'0.0009','<0.0001')]
fields=['population','sex','n_control','n_rapa','n_tram','n_both','p_versus_rapa','p_versus_tram','iut_upper','holm_upper','is_strict_bound']
with (root/'reported_comparisons.tsv').open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(fields)
 for pop in ('lifespan','pooled'):
  part=[row for row in rows if row[0]==pop]
  pvals=[max(float(p.lstrip('<')) for p in r[-2:]) for r in part]
  order=sorted(range(2),key=lambda i:pvals[i]); h=[0.0,0.0]
  h[order[0]]=min(1,2*pvals[order[0]]); h[order[1]]=max(h[order[0]],pvals[order[1]])
  for row,p,hv in zip(part,pvals,h):
   strict=(pop=='pooled' and row[1]=='female')
   w.writerow([*row,p,hv,strict])
# Median lifespan increase relative to parent derived from rounded pooled percentages vs control.
print({'female_relative_to_rapa':1.349/1.174-1,'male_relative_to_rapa':1.274/1.166-1})
print((root/'reported_comparisons.tsv').read_text())

