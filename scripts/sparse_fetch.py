"""Create a sparse local mirror of a remote file, fetching byte ranges in parallel.
Unfetched regions are zero-filled; callers may fetch more ranges on demand."""
import concurrent.futures, os, sys, time, urllib.request
URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233278/suppl/GSE233278_OUD_Striatum_refined_all_SeuratObj_N16.h5Seurat'
TOTAL=2184877487
OUT='results/_cache_validation/h5seurat_sparse.h5Seurat'
CHUNK=1<<20

def ensure():
    if not os.path.exists(OUT):
        with open(OUT,'wb') as f:
            f.seek(TOTAL-1); f.write(b'\0')
    return os.path.getsize(OUT)

def fetch(ci, dest=OUT):
    s=ci*CHUNK; e=min(TOTAL,s+CHUNK)
    with open(dest,'r+b') as f:
        f.seek(s)
        if f.read(e-s) == bytes(e-s) and sum(f.read(0))==0:
            pass
    req=urllib.request.Request(URL,headers={'Range':f'bytes={s}-{e-1}','User-Agent':'Mozilla/5.0'})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req,timeout=120) as r:
                data=r.read()
            if len(data)!=e-s: raise OSError(f'short {len(data)}')
            with open(dest,'r+b') as f:
                f.seek(s); f.write(data)
            return ci,len(data)
        except Exception as ex:
            if attempt==2: return ci,0
            time.sleep(2)

if __name__=='__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 128
    assert ensure()==TOTAL
    t=time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=32) as ex:
        out=list(ex.map(fetch,range(n)))
    ok=sum(1 for _,b in out if b>0)
    print(f'fetched {ok}/{n} chunks, {sum(b for _,b in out)/1048576:.1f} MB, {time.time()-t:.1f}s', flush=True)
