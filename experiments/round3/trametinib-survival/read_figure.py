from pathlib import Path
import requests, fitz
p=Path(__file__).resolve().parent
url="https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC12270913.1/PMC12270913.1.pdf"
v=requests.get(url,timeout=60);v.raise_for_status()
assert v.content.startswith(b"%PDF")
(p/"published.pdf").write_bytes(v.content)
pdf=fitz.open(stream=v.content,filetype="pdf")
for no,page in enumerate(pdf):
 text=page.get_text()
 if ("acts additively" in text or "Survival" in text and "ifespan cohort" in text) and (no<6 or no>10):
  (p/f"page{no+1}_text.txt").write_text(text,encoding="utf-8")
  print(no+1,text[:500])

