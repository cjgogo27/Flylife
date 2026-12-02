import urllib.request as ur, concurrent.futures as cf, json, pathlib
urls={'ebi':'https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-16089','info':'https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-16089/info','geo':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297984&targ=self&form=text&view=brief','geo_counts':'https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE297984&format=file&file=GSE297984_raw_counts_GRCh38.p13_NCBI.tsv.gz','ena':'https://www.ebi.ac.uk/ena/portal/api/filereport?accession=E-MTAB-16089&result=read_run&fields=run_accession,sample_title,fastq_bytes&format=tsv'}
def visit(it):
 k,u=it
 try:
  with ur.urlopen(u, timeout=25) as r: b=r.read()
  pathlib.Path('inputs/'+k).write_bytes(b); print(k,len(b),ascii(b[:80]),flush=True)
  if k=='ebi':
   def walk(t):
    if isinstance(t, dict):
     if 'path' in t:yield t['path']
     for v in t.values():yield from walk(v)
    elif isinstance(t,list):
     for v in t:yield from walk(v)
   print('FILES',list(walk(json.loads(b)))[:34],flush=True)
 except Exception as e: print(k,type(e).__name__,str(e),flush=True)
with cf.ThreadPoolExecutor(max_workers=6) as ex: list(ex.map(visit,urls.items()))
