import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from http_range_file import HttpRangeFile
import h5py
URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233278/suppl/GSE233278_OUD_Striatum_refined_all_SeuratObj_N16.h5Seurat'
f=HttpRangeFile(URL, chunk=1<<20, timeout=180)
h=h5py.File(f,'r')
out={}
def probe(p):
    try:
        o=h[p]
        if isinstance(o,h5py.Dataset):
            r={'shape':list(o.shape),'dtype':str(o.dtype),'chunks':list(o.chunks) if o.chunks else None}
            if 'string' in str(o.dtype) or o.dtype.kind in 'OSU':
                r['sample']=[str(x) for x in o[:5]]
        else: r={'keys':list(o.keys())}
    except Exception as e: r={'ERR':type(e).__name__+':'+str(e)[:100]}
    out[p]=r; print(p,r,flush=True)
    Path('results/_cache_validation/h5seurat_more.json').write_text(json.dumps(out,indent=1),encoding='utf-8')
for p in ['assays/RNA/features','assays/RNA/features/ids','assays/RNA/features/names',
          'assays/RNA/counts/indices','assays/RNA/counts/indptr',
          'meta.data/Treatment','meta.data/Monkey','meta.data/Pair','meta.data/orig.ident']:
    probe(p)
print('DONE',len(f.cache),flush=True)
