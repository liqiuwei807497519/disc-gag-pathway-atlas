"""Download the public FinnGen R13 outcome and verify against the GCS object digest."""
from pathlib import Path
import base64,concurrent.futures,hashlib,json,os,time
import requests
def download(dest):
    dest=Path(dest);name='summary_stats/finngen_R13_M13_INTERVERTEB.gz';bucket='finngen-public-data-r13'
    meta=requests.get(f'https://storage.googleapis.com/storage/v1/b/{bucket}/o/'+requests.utils.quote(name,safe=''),timeout=35).json()
    size=int(meta['size']);expected=base64.b64decode(meta['md5Hash']).hex()
    if dest.exists() and dest.stat().st_size==size and hashlib.file_digest(dest.open('rb'),'md5').hexdigest()==expected:return
    cache=dest.parent/'fg_chunks';cache.mkdir(exist_ok=True);step=8*1024**2
    def grab(i):
        start=i*step;end=min(start+step,size)-1;p=cache/f'{i:04}.part'
        if p.exists() and p.stat().st_size==end-start+1:return p
        for attempt in range(4):
            try:
                res=requests.get(f'https://storage.googleapis.com/{bucket}/{name}?chunk={i}',headers={'Range':f'bytes={start}-{end}'},timeout=(12,65))
                res.raise_for_status()
                assert res.status_code==206 and res.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/') and len(res.content)==end-start+1
                p.write_bytes(res.content);return p
            except Exception:
                if attempt==3:raise
                time.sleep(1+attempt)
    n=(size+step-1)//step
    with concurrent.futures.ThreadPoolExecutor(8)as pool:files=list(pool.map(grab,range(n)))
    h=hashlib.md5();tmp=dest.with_suffix('.partial')
    with tmp.open('wb')as f:
        for p in files:
            blob=p.read_bytes();h.update(blob);f.write(blob)
    assert h.hexdigest()==expected and tmp.stat().st_size==size
    tmp.replace(dest);(dest.parent/'FinnGen receipt.json').write_text(json.dumps({k:meta[k]for k in ['name','bucket','size','md5Hash','generation']},indent=2))
    print('FinnGen verified:',size,expected,flush=True)
if __name__=='__main__':
    import sys
    download(sys.argv[1])

