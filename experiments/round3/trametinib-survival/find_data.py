import requests, xml.etree.ElementTree as ET
from pathlib import Path
base=Path(__file__).resolve().parent
u="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12270913/fullTextXML"
r=requests.get(u,timeout=35);r.raise_for_status()
root=ET.fromstring(r.content); (base/"paper.xml").write_bytes(r.content)
for s in root.iter('supplementary-material'):
 print(s.get('id'), ' '.join(''.join(s.itertext()).split())[:240], [(e.tag, dict(e.attrib)) for e in s.iter() if any(k.endswith('href') for k in e.attrib)][:2])
for s in root.iter('p'):
 t=' '.join(''.join(s.itertext()).split())
 if 'cages' in t and ('random' in t or 'housed' in t): print(t[:1100])

