from pathlib import Path
import json, hashlib
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
from models import run, slots, BM, REG, planned_comps
from coverage import G, q

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'rexach_acceptance_20261211'
def load(n): return json.loads((ROOT/n).read_text(encoding='utf-8-sig'))
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def dump(n,obj): (OUT/n).write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf-8')
def csv(n,obj): pd.DataFrame(obj).to_csv(OUT/n,index=False)

def coverage():
    plan, rec = load('plan_freeze_receipt.json'),load('rexach_extraction_receipt.json')
    assert sha(ROOT/'PLAN.md')==plan['plan_sha256'] and (ROOT/'PLAN.md').stat().st_size==plan['bytes']
    assert rec['state']=='PASS' and all(sha(ROOT/n)==s for n,s in rec['outputs'].items())
    counts, nuclei = (ROOT/'rexach2024_in_counts.csv', ROOT/'rexach2024_in_nuclei.csv.gz')
    d,p = pd.read_csv(counts),pd.read_csv(nuclei)
    assert len(p)==rec['selected_rows']==39002 and p.h5ad_row.is_unique and p.h5ad_row.between(0,432554).all() and pd.api.types.is_integer_dtype(p.h5ad_row)
    assert len(d)==rec['donor_region_records']==101 and d.donor_id.nunique()==40 and d.library_id.is_unique and not d.duplicated(['donor_id','region']).any()
    assert set(p.library_id)==set(d.library_id)
    cols=['library_raw_sum',*[g+'_UMI' for g in G],*[g+'_positive_nuclei' for g in G]]
    for f in (d,p):
        a=f[cols].to_numpy(); assert np.isfinite(a).all() and (a>=0).all() and (a==np.rint(a)).all() and (a[:,1:3].sum(axis=1)<=a[:,0]).all()
    for g in G: assert p[g+'_positive_nuclei'].eq(p[g+'_UMI'].gt(0)).all()
    assert d.n_IN.eq(d.n_inhibitory).all() and d.gate20.eq(d.n_inhibitory.ge(20)).all()
    agg=p.groupby('library_id')[cols].sum().assign(n_inhibitory=p.groupby('library_id').size())
    pd.testing.assert_frame_equal(d.set_index('library_id')[agg.columns].sort_index(),agg.sort_index(),check_dtype=False)
    assert d.library_raw_sum.sum()==p.library_raw_sum.sum()==rec['total_library_umi']==350897733
    assert d.groupby('donor_id')[['age','sex','group']].nunique(dropna=False).eq(1).all().all()
    assert d.groupby('region').chemistry.unique().map(lambda a: a.tolist()).to_dict()=={'BA4':["10x 3' v2"],'INS':["10x 3' v3"],'V1':["10x 3' v2"]}
    assert d.s1_join_status.eq('verified').all() and d.age.eq(pd.to_numeric(d.age_years_s1_source_value)).all() and d.sex.map({'male':'M','female':'F'}).eq(d.s1_sex).all()
    for g,gid in zip(G,['ENSG00000198026','ENSG00000176915']): assert rec['features']['hits'][g]['index_values']==[gid]
    e=d[d.gate20].copy()
    assert len(e)==rec['gate20']==98 and e.donor_id.nunique()==39
    assert e.groupby('region').group.value_counts().to_dict()=={(r,g):n for r,nn in zip(REG,[(10,10,8,8),(10,10,8,10),(5,6,6,7)]) for g,n in zip(BM,nn)}
    d['mean_umi_per_nucleus']=d.library_raw_sum/d.n_inhibitory
    d['double_zero']=d[[g+'_UMI' for g in G]].eq(0).all(axis=1)
    d['double_positive']=d[[g+'_UMI' for g in G]].gt(0).all(axis=1)
    for g in G:
        d[g+'_detected']=d[g+'_UMI'].gt(0); d[g+'_positive_nucleus_fraction']=d[g+'_positive_nuclei']/d.n_inhibitory
    gs={}
    for (r,g),a in d.groupby(['region','group']):
        v=a[a.gate20]; n=len(v); detected={k:int(v[k+'_detected'].sum()) for k in G}
        ds=p.loc[p.library_id.isin(v.library_id),'library_raw_sum']; complete=bool(np.isfinite(v.age).all() and v.sex.isin(['male','female']).all())
        gs[r+'/'+g]=dict(region=r,group=g,n_total=len(a),n=n,n_nuclei=int(v.n_inhibitory.sum()),detect=detected,
            detect_fraction={k:i/n for k,i in detected.items()},zero_fraction={k:(n-i)/n for k,i in detected.items()},
            double_positive=int(v.double_positive.sum()),double_zero=int(v.double_zero.sum()),double_zero_fraction=float(v.double_zero.mean()),
            covariates_complete=complete,library_raw_sum_total=int(v.library_raw_sum.sum()),library_raw_sum_q1_median_q3=q(v.library_raw_sum),
            library_raw_sum_min_max=[int(v.library_raw_sum.min()),int(v.library_raw_sum.max())],
            mean_per_nucleus_depth_by_record_q1_median_q3=q(v.mean_umi_per_nucleus),per_nucleus_depth_q1_median_q3=q(ds),
            target_umi_total={k:int(v[k+'_UMI'].sum()) for k in G},
            released=bool(complete and v.library_raw_sum.gt(0).all() and all(i>=5 and i/n>=.8 for i in detected.values())))
    gate=dict(state='PASS_audit_gate_applied',plan_sha256=plan['plan_sha256'],input_sha256={counts.name:sha(counts),nuclei.name:sha(nuclei), 'rexach_extraction_receipt.json':sha(ROOT/'rexach_extraction_receipt.json')},
      n_nuclei=len(p), total_umi=int(p.library_raw_sum.sum()), n_records=len(d), n_eligible=len(e),eligible_nuclei=int(e.n_inhibitory.sum()),n_donors=int(e.donor_id.nunique()),
      n_all_regions=int(e.groupby('donor_id').region.nunique().eq(3).sum()), per_library_aggregation_match=True, groups={'rexach':gs})
    dump('rexach2024_coverage_audit.json',gate)
    csv('rexach2024_per_record_coverage.csv',d[['library_id','donor_id','region','group','gate20','n_inhibitory','library_raw_sum','mean_umi_per_nucleus','double_zero','double_positive',*cols[1:],*[g+s for g in G for s in ['_detected','_positive_nucleus_fraction']]]])
    for x in gs.values(): print(x['region'],x['group'],x['n'],x['detect'],x['double_zero'],x['released'],flush=True)
    return e,gate

def model(b,gate):
    est, diag, cor, sites = [],[],[],[]
    comps=planned_comps(BM)
    for reg in REG:
        bb=b[b.region==reg]
        for name,ext,mode in [('primary' if reg=='INS' else 'region_sensitivity',None,'QP'),('logCPM_OLS',None,'OLS'),('site_adjusted','site','QP')]:
            rr,dd=run(bb,'rexach',reg,name,BM,comps,gate,extra=ext,mode=mode)
            if name=='primary': slots(rr,False,reg)
            est+=rr; diag+=dd
        ct=pd.crosstab(bb.group,bb.site)
        for gg,ss in bb.groupby('group'):
            x=np.log2(1e6*ss[[k+'_UMI' for k in G]].to_numpy()/ss.library_raw_sum.to_numpy()[:,None]+.5)
            r=float(spearmanr(x[:,0],x[:,1]).statistic) if np.std(x,axis=0).min()>0 else np.nan
            cor.append(dict(region=reg,group=gg,n=len(ss),r=r,status='descriptive_only'))
            for site in ct.columns:
                sites.append(dict(region=reg,group=gg,site=site,n=int(ct.loc[gg,site]),shared_with_control=bool(ct.loc[gg,site] and ct.loc['Control',site])))
    rr,dd=run(b,'rexach','Joint','donor_clustered_CR1',BM,comps,gate,joint=True)
    est+=rr; diag+=dd
    assert len(est)==130 and len(diag)==20 and len(cor)==12
    csv('rexach2024_all_models.csv',est); csv('rexach2024_model_diagnostics.csv',diag); csv('rexach2024_coexp.csv',cor); csv('rexach2024_site_overlap.csv',sites)
    print(pd.DataFrame(est).groupby(['model','region','status']).size().to_string(),flush=True)

if __name__=='__main__':
    OUT.mkdir(exist_ok=False)
    model(*coverage())
