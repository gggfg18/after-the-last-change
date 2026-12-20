"""Optional acquisition with requests: fetch just the first waveform, validate ZIP CRC."""
from pathlib import Path
import requests
import hashlib,struct,zlib
ROOT=Path(__file__).resolve().parent
URL="https://repository.tugraz.at/api/records/92dkj-78y77/files/CHIP4_0_0Mrad.zip/content"
MEMBER="0_0Mrad/ARRAY4/RTN/VDD 600/0/A0.Wfm.csv"
def fetch():
    with requests.get(URL,headers={"Range":"bytes=0-3511625","Accept-Encoding":"identity"},stream=True,timeout=60) as response:
        response.raise_for_status()
        b=response.raw.read(3511626)
    k=0
    while k+30<len(b):
        sig,vers,flag,kind,_,_,crc,n,size,j,e=struct.unpack_from('<IHHHHHIIIHH',b,k)
        if sig!=0x04034b50 or flag&8:raise ValueError('Unexpected ZIP format')
        name=b[k+30:k+30+j].decode()
        k+=30+j+e
        if name==MEMBER:
            raw=zlib.decompress(b[k:k+n], -15)
            if len(raw)!=size or zlib.crc32(raw)!=crc or crc!=2951994511: raise ValueError('CRC or size mismatch')
            print(name,size,hashlib.sha256(raw).hexdigest())
            return raw
        k+=n
    raise ValueError('Waveform not found')
if __name__=="__main__":
    (ROOT/"trace.csv").write_bytes(fetch())
