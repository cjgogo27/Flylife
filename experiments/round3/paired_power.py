from pathlib import Path
import csv
from scipy import stats
import numpy as np
def power(n,d,alpha):
 crit=stats.t.ppf(1-alpha/2,n-1)
 ncp=np.sqrt(n)*d
 return stats.nct.sf(crit,n-1,ncp)+stats.nct.cdf(-crit,n-1,ncp)
out=Path(__file__).resolve().parent/'paired_power.tsv'
with out.open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(('standardized_paired_effect','number_of_tests','power','required_complete_donors'))
 for m in (1,2,4):
  for d in (.5,.8):
   for target in (.8,.9):
    n=next(n for n in range(3,500) if power(n,d,.05/m)>=target)
    w.writerow([d,m,target,n])
print(out.read_text())

