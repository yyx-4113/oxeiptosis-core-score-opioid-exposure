"""Targeted h5Seurat probe via HTTP Range: visit ONLY known Seurat paths, no full-tree walk."""
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from http_range_file import HttpRangeFile
import h5py
URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233278/suppl/GSE233278_OUD_Striatum_refined_all_SeuratObj_N16.h5Seurat'
OUT=Path('results/_cache_validation/h5seurat_structure.json')
f=HttpRangeFile(URL, chunk=1<<20, timeout=180)
t=time.time()
h=h5py.File(f,'r')
out={}
def keys(path):
    try: return list(h[path].keys())
    except Exception as e: return ['ERR:'+type(e).__name__+':'+str(e)[:80]]
def dinfo(path):
    try:
        o=h[path]; return {'shape':list(o.shape),'dtype':str(o.dtype),'chunks':list(o.chunks) if o.chunks else None}
    except Exception as e: return {'ERR':type(e).__name__+':'+str(e)[:100]}
for p in ['assays','meta.data','cell.names','active.ident','assays/RNA','assays/RNA/counts','assays/RNA/counts/data','assays/RNA/counts/features']:
    out[p]={'keys':keys(p),'dinfo':dinfo(p)}
    print(p,out[p],flush=True)
    OUT.write_text(json.dumps(out,indent=1),encoding='utf-8')
print('DONE',round(time.time()-t,1),'s',len(f.cache),'req',flush=True)
