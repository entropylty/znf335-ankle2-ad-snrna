from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
B=Path(__file__).resolve().parent; R=B.parents[1]
D=R/'results/PsychAD_two_gene_counts_v1_20261125'
C=R/'results/PsychAD_direct_crosswalk_v1_20261125'
E=R/'results/AD_pair_external_gate_v1_20261124'
SRC=(D,C,E)
donor=D/'donor_counts.csv'
cross=C/'verified_crosswalk.npz'

def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
def protected():
    # Full path/size/mtime inventory plus byte hashes of files used for this analysis.
    files=(donor,cross,D/'coverage_report.md',D/'extraction_receipt.json',D/'review.json',
           C/'independent_review.json',E/'SCOPE.md',R/'AGENTS.md',R/'research summary.md')
    return dict(file_sha={p.relative_to(R).as_posix():sha(p) for p in files},
                inventory={p.relative_to(R).as_posix():[p.stat().st_size,p.stat().st_mtime_ns]
                           for d in SRC for p in d.rglob('*') if p.is_file()})

def main():
    assert not (B/'PLAN.md').exists()
    x=pd.read_csv(donor); k=['ZNF335_UMI','ANKLE2_UMI']
    assert len(x)==x.donor.nunique()==596 and x.group.value_counts().to_dict()=={'AD':332,'Control':264}
    assert not x.isna().any().any() and x.age.between(0,130).all() and set(x.sex)=={'male','female'}
    assert len(set(x.assay))==1
    for nm in k+['library_raw_sum','n_inhibitory','ZNF335_positive_nuclei','ANKLE2_positive_nuclei']:
        t=x[nm].to_numpy(); assert np.array_equal(t,np.rint(t)) and (t>=0).all()
    assert x.library_raw_sum.min()>0 and x.n_inhibitory.min()>=20 and x.n_inhibitory.sum()==344503
    assert (x[k].sum(axis=1)<=x.library_raw_sum).all()
    zero=x[k].eq(0).all(axis=1)
    assert zero.sum()==1 and x.loc[zero,'group'].eq('AD').all()
    rec=js(D/'extraction_receipt.json'); gate=js(D/'review.json'); cr=js(C/'independent_review.json')
    assert rec['state']=='PASS_extraction' and gate['status']=='PASS' and cr['status']=='PASS'
    assert 'PASS'==cr['status'] and cr['crosswalk_sha256']==sha(cross)==rec['parent_sha256']
    assert sha(donor)==rec['files']['donor_counts.csv']==gate['hashes']['donor_counts.csv']
    with np.load(cross,allow_pickle=False) as z:
        assert len(z['census_coordinate'])==len(np.unique(z['census_coordinate']))==344503
        zdf=pd.DataFrame(dict(donor=z['donor_id'],group=np.where(z['group']==1,'AD','Control'),
                              age=z['age'],sex=z['sex'],assay=z['assay'],raw=z['raw_sum']))
        for var in ('age','sex','assay','group'):
            assert zdf.groupby('donor')[var].nunique().eq(1).all()
        a=zdf.groupby('donor').agg(group=('group','first'),age=('age','first'),sex=('sex','first'),assay=('assay','first'),
                                 n_inhibitory=('raw','size'),library_raw_sum=('raw','sum'))
        y=x.set_index('donor').loc[a.index,a.columns]
        for var in a:assert np.array_equal(y[var],a[var]),var
    vals=[]
    ageq={}
    for group,g in x.groupby('group',sort=True):
        ageq[group]=g.age.quantile([.05,.95]).tolist()
        for m in ('age','n_inhibitory','library_raw_sum'):
            v=g[m]
            qs=v.quantile([.05,.25,.5,.75,.95])
            vals.append(dict(group=group,variable=m,n=len(g),mean=v.mean(),sd=v.std(ddof=1),min=v.min(),p05=qs.iloc[0],
                             q25=qs.iloc[1],median=qs.iloc[2],q75=qs.iloc[3],p95=qs.iloc[4],max=v.max()))
        for sex in ('female','male'):
            vals.append(dict(group=group,variable='sex_'+sex,n=int((g.sex==sex).sum()),proportion=float((g.sex==sex).mean())))
        vals.append(dict(group=group,variable='both_zero_UMI',n=int(g[k].eq(0).all(axis=1).sum())))
        vals.append(dict(group=group,variable='total_nuclei',n=int(g.n_inhibitory.sum())))
    lo=max(q[0] for q in ageq.values()); hi=min(q[1] for q in ageq.values())
    mask=x.age.between(lo,hi)
    for g in ('AD','Control'):
        vals.append(dict(group=g,variable='in_shared_age_window',n=int(sum(mask&(x.group==g)))))
    pd.DataFrame(vals).to_csv(B/'donor_baseline_summary.csv',index=False,encoding='utf-8-sig')
    # Freeze numerical df=3 natural spline (2 interior knots plus intercept constraint), source-only.
    knots=x.age.quantile([1/3,2/3]).tolist()
    info=dict(age_p05_p95=ageq,overlap=[lo,hi],overlap_counts=x.loc[mask,'group'].value_counts().to_dict(),
              spline_bounds=[float(x.age.min()),float(x.age.max())],spline_interior=knots)
    dump(B/'baseline_metadata.json',info)
    dump(B/'protected_before.json',protected())
    print(json.dumps(info),flush=True)
if __name__=='__main__':main()
