"""Download unmodified IsoMiRmap code, included terms and miRBase v22 bundle from a pinned Git tree."""
from pathlib import Path
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha1
import json,time
ROOT=Path(__file__).resolve().parent
PIN='08ef5d4e6f9c5408e5152abf7cd063ba73cc516d'
OUT=ROOT/'work'/'iso'
def get(x):
    p=x['path']
    assert not p.startswith('/') and '..' not in p
    dst=OUT/p
    dst.parent.mkdir(parents=True,exist_ok=True)
    url='https://raw.githubusercontent.com/TJU-CMC-Org/isoMiRmap/'+PIN+'/'+p
    for i in range(4):
        try:
            b=dst.read_bytes() if dst.exists() else urlopen(url,timeout=80).read()
            assert len(b)==x['size']
            assert sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()==x['sha']
            dst.write_bytes(b)
            print('Verified',p,len(b),flush=True)
            return
        except Exception as e:
            print(e)
            time.sleep(2**i)
    raise RuntimeError(url)
if __name__=='__main__':
    spec=json.loads((ROOT/'pins.json').read_text())
    assert spec['sha']==PIN and not spec['truncated']
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(get,[x for x in spec['tree'] if x['type']=='blob' and not x['path'].startswith(('MappingBundles/miRCarta','Example/'))]))
