import requests, xml.etree.ElementTree as E
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parent
r=E.parse(base/'paper.xml')
for f in r.iter('fig'):
 if ''.join(f.find('label').itertext()).startswith('Fig. 2'):
  print(str([(q.tag,q.attrib) for q in f.iter() if 'graphic' in q.tag]));print(" ".join("".join(f.itertext()).split())[:1250])
def get(u):
 try:
  a=requests.get(u,timeout=18);print(a.status_code,u,a.content[:12],flush=True)
  if a.content[:4]==b'%PDF':
   (base/'published.pdf').write_bytes(a.content)
  elif a.content[:4]==b'\x89PNG':
   (base/'figure2.png').write_bytes(a.content)
  elif 'list-type' in u and a.status_code==200:
   print([t.text for t in E.fromstring(a.content).iter() if t.tag.endswith('Key')][:45],flush=True)
 except Exception as e: print(str(e)[:190])
urls=['https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs43587-025-00876-4/MediaObjects/43587_2025_876_Fig2_HTML.png','https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/?list-type=2&prefix=PMC12270913.1/','https://europepmc.org/articles/PMC12270913/bin/43587_2025_876_Fig2_HTML.jpg','https://europepmc.org/articles/PMC12270913?pdf=render']
with ThreadPoolExecutor(max_workers=4) as e: list(e.map(get,urls))

