import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from http_range_file import HttpRangeFile
import h5py
url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233278/suppl/GSE233278_OUD_Striatum_refined_all_SeuratObj_N16.h5Seurat'
t=time.time(); f=HttpRangeFile(url, chunk=1<<20, timeout=180); h=h5py.File(f,'r')
out={}
def desc(name,obj):
    if isinstance(obj,h5py.Dataset):
        out[name]={'kind':'dataset','shape':list(obj.shape),'dtype':str(obj.dtype),'chunks':list(obj.chunks) if obj.chunks else None}
    else:
        out[name]={'kind':'group'}
h.visititems(desc)
Path('results/_cache_validation/h5seurat_structure.json').write_text(json.dumps(out,indent=1),encoding='utf-8')
print('elapsed',round(time.time()-t,1),'requests',len(f.cache),'nodes',len(out))
for k,v in out.items():
    if v['kind']=='dataset' and ('meta.data' in k or k.count('/')<=3): print(k,v)
