"""Stream only HDF5 data/index chunks overlapping public IN CSR rows."""
import json,sys,hashlib,time
import requests
from urllib3.exceptions import HTTPError as TransportError
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
B=Path(__file__).resolve().parent
G=B.parent/'tauopathy_cross_disease_gate_v1_20261210'
sys.path.insert(0,str(G))
import range_h5 as rh
rh.BASE=B
from range_h5 import Range,decode,dump,attr,var_targets
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def preflight():
    pr=json.loads((B/'plan_freeze_receipt.json').read_text(encoding='utf-8-sig'))
    assert sha(B/'PLAN.md')==pr['plan_sha256']
def integer(x):
    return np.isfinite(x).all() and (x>=0).all() and np.array_equal(x,np.rint(x))
preflight()
ref=json.loads((G/'checkpoint.json').read_text(encoding='utf-8-sig'))['rexach']
url=ref['h5ad']; length=4993733632; et=ref['etag']
meta=Range('rexach_meta',url,length,et,[G/'range_pages/rexach'],block=1<<18,cap=160<<20)
from resumable_range import ResumableMixin
class Bulk(ResumableMixin, Range):
    def get(self,lo,hi):
        n=hi-lo+1
        for i in range(4):
            with self.lock:
                if self.attempt_bytes+n>self.cap:raise RuntimeError('Bounded verified range cap')
                self.attempt_bytes+=n
            rec={'requested':[lo,hi]}
            try:
                if not hasattr(self.tl,'session'):self.tl.session=rh.session()
                with self.tl.session.get(self.url,headers={'Range':f'bytes={lo}-{hi}','If-Match':self.etag,'Accept-Encoding':'identity'},stream=True,timeout=(12,65)) as q:
                    rec.update(status=q.status_code,etag=q.headers.get('ETag'),content_range=q.headers.get('Content-Range'))
                    if q.status_code in [429,500,502,503,504]:q.raise_for_status()
                    if q.status_code!=206 or rec['etag']!=self.etag or rec['content_range']!=f'bytes {lo}-{hi}/{self.length}':
                        raise ValueError(f'Unexpected pinned HTTP range: {rec}')
                    b=q.raw.read(n)
                    if len(b)!=n:raise OSError('short body')
                    rec['body_bytes']=n
                    return b
            except (requests.RequestException,TransportError,OSError) as e:
                rec['error']=repr(e)
                if i==3:raise
                time.sleep(i+1)
            finally:
                with self.lock:self.requests.append(rec)
raw=Bulk('rexach_raw',url,length,et,[],block=8<<20,cap=4700<<20)
state='failed'; error=None
try:
    meta.pin()
    with h5py.File(meta,'r',rdcc_nbytes=32<<20) as f:
        o=f['obs']; fields=['cell_type','ct_subcluster','library_id','donor_id','disease','sex','tissue','assay']
        meta.prefetch([o[k]['codes'] for k in fields if isinstance(o[k],h5py.Group)])
        v={k:decode(o[k]) for k in fields}
        where=np.flatnonzero(v['cell_type']=='inhibitory interneuron')
        assert len(where)==39002 and attr(f['raw/X'],'encoding-type')=='csr_matrix'
        rx=pd.read_csv(G/'rexach2024_libraries_snapshot.csv')
        src=pd.read_csv(G/'rexach2024_donor_region_snapshot.csv')
        assert (rx.s1_join_status=='verified').all() and rx.library_id.is_unique and src.library_ids.is_unique
        assert np.array_equal(np.isin(np.arange(len(v['cell_type'])),where), np.char.find(v['ct_subcluster'].astype(str),'-inhibitory-')>=0)
        m=rx.set_index('library_id')
        for k in fields[3:]:
            assert np.array_equal(v[k],m.loc[v['library_id'],k].to_numpy()),k
        libs=v['library_id'][where]
        assert np.array_equal(np.char.partition(v['ct_subcluster'][where].astype(str),'-')[:,0],m.loc[libs,'region'].to_numpy())
        var=var_targets(f)['raw/var']
        target=[var['hits'][g]['rows'][0] for g in ['ZNF335','ANKLE2']]
        assert all(var['hits'][g]['n']==1 for g in ['ZNF335','ANKLE2'])
        p=f['raw/X/indptr'][:].astype('int64')
        n,pcol=attr(f['raw/X'],'shape')
        assert n==432555 and n+1==len(p) and pcol==var['n_features'] and np.all(np.diff(p)>=0)
        xg=f['raw/X']; ranges={}
        lo,hi=p[where],p[where+1]
        assert (hi>lo).all() and p[-1]==len(xg['data'])==len(xg['indices'])
        # HDF5 chunk-directory traversal on small HTTP pages exceeded its
        # cumulative cap. Use the pinned raw CSR physical suffix envelope.
        # First raw/data chunk offset independently read by probe_rexach_layout.
        point=xg['data'].id.get_chunk_info_by_coord((0,))
        assert point.byte_offset==2147240359
        needed=set(range(point.byte_offset//raw.block,(length-1)//raw.block+1))
        for k in ['indices','data']:
            d=xg[k]; assert d.chunks and d.ndim==1
            ci=np.unique(np.concatenate([np.arange(a,b+1) for a,b in zip(lo//d.chunks[0],(hi-1)//d.chunks[0])]))
            ranges[k]=dict(selected_chunks=len(ci),total_chunks=(len(d)-1)//d.chunks[0]+1,chunk_entries=d.chunks[0])
        print('selected raw CSR:',ranges,'physical suffix pages:',len(needed),flush=True)
        dump('rexach_range_selection.json',dict(ranges=ranges,physical_pages=len(needed),page_bytes=raw.block,rows=len(where),
             transport='pinned partial H5AD suffix beginning at first raw CSR data chunk; no normalized X counts used',first_raw_data_byte=point.byte_offset))
    raw.pin()
    todo=[k for k in sorted(needed) if not (raw.dir/f'{k}.page').exists()]
    print('new pages',len(todo),'planned bytes',len(todo)*raw.block,flush=True)
    with ThreadPoolExecutor(16) as pool:
        for i,_ in enumerate(pool.map(raw.page,todo),1):
            if i%16==0:print('raw pages',i,'/',len(todo),flush=True)
    depth=np.zeros(len(where),dtype='i8')
    counts=np.zeros((len(where),2),dtype='i8')
    offsets=np.r_[0,np.cumsum(hi-lo)]
    with h5py.File(raw,'r',rdcc_nbytes=24<<20) as f:
        xg=f['raw/X']
        # Chunk-adjacent rows are merged to avoid redundant decompression.
        for j in range(0,len(where),384):
            k=min(j+384,len(where)); aa,bb=int(lo[j]),int(hi[k-1])
            starts=(lo[j:k]-aa); stops=(hi[j:k]-aa)
            pick=np.repeat(starts-offsets[j:k]+offsets[j],stops-starts)+np.arange(offsets[k]-offsets[j])
            idx=xg['indices'][aa:bb][pick]
            x=xg['data'][aa:bb][pick]
            assert integer(x) and (idx>=0).all() and (idx<pcol).all()
            boundaries=offsets[j:k]-offsets[j]
            # CSR within-row ordering need not be sorted. Enforce at most one per target.
            depth[j:k]=np.add.reduceat(x.astype('i8'),boundaries)
            for t,g in enumerate(target):
                w=idx==g
                assert np.add.reduceat(w.astype('i8'),boundaries).max()<=1
                counts[j:k,t]=np.add.reduceat(np.where(w,x,0).astype('i8'),boundaries)
            if j%3840==0:print('validated rows',k,flush=True)
    assert (depth>=counts.sum(axis=1)).all()
    per=pd.DataFrame(dict(h5ad_row=where,library_id=libs,library_raw_sum=depth,ZNF335_UMI=counts[:,0],ANKLE2_UMI=counts[:,1]))
    per['ZNF335_positive_nuclei']=(per.ZNF335_UMI>0).astype(int)
    per['ANKLE2_positive_nuclei']=(per.ANKLE2_UMI>0).astype(int)
    agg=per.groupby('library_id')[list(per.columns[2:])].sum()
    agg['n_inhibitory']=per.groupby('library_id').size()
    d=rx.merge(src[['library_ids','gate20']],left_on='library_id',right_on='library_ids',validate='one_to_one').merge(agg,left_on='library_id',right_index=True,how='left',validate='one_to_one')
    cols=list(agg.columns)
    d[cols]=d[cols].fillna(0).astype('int64')
    assert len(d)==101 and d.donor_id.nunique()==40 and np.array_equal(d.n_IN,d.n_inhibitory)
    assert np.array_equal(d.gate20,d.n_inhibitory>=20) and d.gate20.sum()==98 and d[d.gate20].donor_id.nunique()==39
    assert d.groupby('donor_id')[['group','sex','age_years_s1']].nunique().max().eq(1).all()
    assert np.array_equal(d[cols].sum().to_numpy(),np.r_[per[list(per.columns[2:])].sum().to_numpy(),len(per)])
    per.to_csv(B/'rexach2024_in_nuclei.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    d.rename(columns=dict(age_years_s1='age',s1_site='site',assay='chemistry')).drop(columns=['library_ids']).to_csv(B/'rexach2024_in_counts.csv',index=False)
    dump('rexach_extraction_receipt.json',dict(state='PASS',selected_rows=len(where),selected_stored_entries=int(offsets[-1]),features=var,total_library_umi=int(depth.sum()),donor_region_records=len(d),gate20=int(d.gate20.sum()),input_sha256={k:sha(G/k) for k in ['checkpoint.json','rexach2024_libraries_snapshot.csv','rexach2024_donor_region_snapshot.csv','rexach2024_paper_table_s1.xlsx']},outputs={k:sha(B/k) for k in ['rexach2024_in_nuclei.csv.gz','rexach2024_in_counts.csv']}))
    state='PASS'
except BaseException as exc:
    error=repr(exc);raise
finally:
    meta.receipt(state,error);raw.receipt(state,error)

