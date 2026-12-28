from pathlib import Path
import sys,os,importlib.util,csv,json,hashlib
sys.dont_write_bytecode=True
import h5py,numpy as np
B=Path(__file__).resolve().parent
P=B.parent/'PsychAD_direct_crosswalk_v1_20261125'
spec=importlib.util.spec_from_file_location('pinned',P/'read_current.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.B=B
class Remote(m.Cached):
    def page(self,k):
        p=P/'pages'/f'{k}.page'
        if p.is_file():
            d=p.read_bytes()
            assert len(d)==min(self.block,self.length-k*self.block)
            return d
        return super().page(k)
S=['IN_ADARB2','IN_LAMP5_LHX6','IN_LAMP5_RELN','IN_PVALB','IN_PVALB_CHC','IN_SST','IN_VIP']
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
    w=P/'verified_crosswalk.npz'
    assert sha(w)==json.loads((P/'independent_review.json').read_text())['crosswalk_sha256']
    with np.load(w,allow_pickle=False) as d:
        row,don,g=[d[x] for x in ('current_row','donor_id','group')]
    order=row.argsort(); row,don,g=row[order],don[order],g[order]
    assert len(row)==344503 and np.all(np.diff(row)>0)
    z=Remote()
    receipt={}
    try:
        with h5py.File(z,'r',rdcc_nbytes=16<<20) as f:
            obs=f['obs']; fields=['subclass','Source','donor_id','disease','AD','Control','class']
            cats={k:obs[k]['categories'].asstr()[:] for k in fields}
            z.prefetch([obs[k]['codes'] for k in fields])
            out={}
            for k in fields:
                v=obs[k]['codes'][:][row]; assert np.all(v>=0),k
                out[k]=cats[k][v]
            assert np.array_equal(don,out['donor_id'])
            assert np.all(out['class']=='IN')
            assert np.array_equal(np.where(g==1,'Alzheimer disease','normal'),out['disease'])
            assert np.array_equal(m.flags(out['AD'],True),g==1) and np.array_equal(m.flags(out['Control'],True),g==0)
            assert np.array_equal(m.flags(out['AD'],False),g==0) and np.array_equal(m.flags(out['Control'],False),g==1)
        assert set(out['subclass'])==set(S),sorted(set(out['subclass'])-set(S))
        ds,ix=np.unique(don,return_inverse=True)
        amounts=np.zeros((596,7),dtype=int); group=[]; src=[]
        for j,s in enumerate(S):np.add.at(amounts[:,j],ix,out['subclass']==s)
        for j in range(len(ds)):
            mask=ix==j
            assert len(set(g[mask]))==1 and len(set(out['Source'][mask]))==1
            group.append('AD' if g[mask][0] else 'Control');src.append(str(out['Source'][mask][0]))
        nn=amounts.sum(1); pct=amounts/nn[:,None]
        assert len(ds)==596 and nn.sum()==344503 and min(nn)>=20
        with (B/'donor_subclass_proportions.csv').open('w',newline='',encoding='utf-8') as u:
            wr=csv.writer(u);wr.writerow(['donor','group','Source','n_inhibitory',*[s+'_n' for s in S],*S]);wr.writerows(zip(ds,group,src,nn,*amounts.T,*pct.T))
        with (B/'source_distribution.csv').open('w',newline='',encoding='utf-8') as u:
            wr=csv.writer(u);wr.writerow(['Source','group','donors','nuclei'])
            for s in sorted(set(src)):
                for a in ['AD','Control']:
                    ix2=(np.asarray(src)==s)&(np.asarray(group)==a)
                    wr.writerow([s,a,int(sum(ix2)),int(sum(nn[ix2]))])
        receipt.update(status='PASS',rows=len(row),donors=len(ds),mismatch=0,ETag=z.etag,new_network_bytes=z.bytes,
           distribution={s:{'median':float(np.median(pct[:,i])),'zero':float(np.mean(pct[:,i]==0))}
                         for i,s in enumerate(S)})
    except Exception as e:
        receipt.update(status='failed',error=repr(e),new_network_bytes=z.bytes)
        raise
    finally:
        (B/'metadata_review.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt,flush=True)
if __name__=='__main__':main()
