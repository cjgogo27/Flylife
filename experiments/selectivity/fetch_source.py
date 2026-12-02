"""Extract non-image OOXML worksheet contents via HTTP Range from NCBI public archives."""
import concurrent.futures
import io
from pathlib import Path
import struct
import zipfile
import zlib

import requests

FILENAME = "41467_2019_11174_MOESM3_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC6642166.1/" + FILENAME


def fetch_range(first, last):
    r = requests.get(URL + f"?slice={first}-{last}", headers={"Range": f"bytes={first}-{last}"}, timeout=45)
    r.raise_for_status()
    if r.status_code != 206:
        raise RuntimeError("Archive endpoint did not honor HTTP Range")
    return r.content, int(r.headers["Content-Range"].split("/")[-1])


def extract():
    last, size = fetch_range(386504926-65536, 386504926-1)
    eocd_pos = last.rfind(b"PK\x05\x06")
    if eocd_pos<0:
        raise ValueError("Missing ZIP central directory")
    directory_size, start = struct.unpack_from("<LL", last, eocd_pos+12)
    if start>=size-len(last):
        directory=last[start-(size-len(last)):start-(size-len(last))+directory_size]
    else:
        directory,_=fetch_range(start,start+directory_size-1)
    eocd = bytearray(last[eocd_pos:])
    struct.pack_into("<L",eocd,16,0)
    # Supply just the directory to ZipFile to enumerate package entries.
    members=zipfile.ZipFile(io.BytesIO(directory+eocd)).infolist()
    wanted=[i for i in members if i.filename in {"xl/workbook.xml","xl/_rels/workbook.xml.rels","xl/sharedStrings.xml"} or i.filename.startswith("xl/worksheets/sheet") and i.filename.endswith(".xml")]
    def get(i):
        raw,_=fetch_range(i.header_offset, i.header_offset+30+len(i.filename.encode())+i.compress_size+1023)
        name_size,extra_size=struct.unpack_from("<HH",raw,26)
        offset=30+name_size+extra_size
        data=raw[offset:offset+i.compress_size]
        content=zlib.decompress(data,-15) if i.compress_type==8 else data
        assert zlib.crc32(content)==i.CRC
        return i.filename,content
    target=Path(__file__).resolve().parent/"source_worksheet_xml.zip"
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        items=sorted(pool.map(get,wanted))
    with zipfile.ZipFile(target,"w",compression=zipfile.ZIP_DEFLATED) as out:
        for name,content in items:
            info=zipfile.ZipInfo(name)
            info.compress_type=zipfile.ZIP_DEFLATED
            out.writestr(info,content)
    print("Downloaded and CRC-verified",len(wanted),"XML entries from",size,"source bytes")


if __name__=="__main__":
    extract()

