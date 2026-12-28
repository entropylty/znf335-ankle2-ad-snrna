from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,time
B=Path(__file__).resolve().parent
def read(name):return json.loads((B/name).read_text(encoding='utf-8-sig'))
def sha(name):
    with (B/name).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def write(name,x):
    (B/name).write_text(json.dumps(x,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf-8')
G=['ZNF335','ANKLE2']
def q(x):return list(map(float,np.quantile(x,[.25,.5,.75])))
def main():
    pr=read('plan_freeze_receipt.json')
    assert sha('PLAN.md')==pr['plan_sha256']
    counts={}; audit={}; log={}
    for label,prefix,countfile,cellfile in [
      ('psychad','psychad','psychad_cross_disease_counts.csv','psychad_in_nuclei.csv.gz'),
      ('rexach','rexach','rexach2024_in_counts.csv','rexach2024_in_nuclei.csv.gz')]:
        e=read(prefix+'_extraction_receipt.json'); assert e['state']=='PASS'
        assert all(sha(f)==s for f,s in e['outputs'].items())
        d=pd.read_csv(B/countfile,dtype={'donor_id':str}); p=pd.read_csv(B/cellfile,dtype={'donor_id':str})
        raw=['library_raw_sum',*[g+'_UMI' for g in G],*[g+'_positive_nuclei' for g in G]]
        key='donor_id' if label=='psychad' else 'library_id'
        assert d[key].is_unique
        row='h5ad_row'
        assert p[row].is_unique and len(p)==(409171 if label=='psychad' else 39002)
        assert set(p[key]).issubset(set(d[key]))
        for f in [p,d]:
            vals=f[raw].to_numpy()
            assert np.isfinite(vals).all() and (vals>=0).all() and np.array_equal(vals,np.rint(vals))
            assert (vals[:,1]+vals[:,2]<=vals[:,0]).all()
        if label=='psychad':
            assert p.census_coordinate.is_unique and len(d)==694
            assert d.groupby('group').size().to_dict()==dict(AD=332,Control=264,FTD=10,LBD=32,VaD=27,tauopathy=29)
            assert np.array_equal(d.filter(regex='^IN_').sum(axis=1),d.n_inhibitory)
            d['region']='DLPFC'
        else:
            assert len(d)==101 and d.donor_id.nunique()==40 and d[d.gate20].donor_id.nunique()==39
            assert d[d.gate20].groupby(['region','group']).size().to_dict()=={
                ('BA4','AD'):10,('BA4','Control'):10,('BA4','PSP'):10,('BA4','PiD-bvFTD'):8,
                ('INS','AD'):10,('INS','Control'):8,('INS','PSP'):10,('INS','PiD-bvFTD'):8,
                ('V1','AD'):5,('V1','Control'):7,('V1','PSP'):6,('V1','PiD-bvFTD'):6}
            assert d.groupby('region').chemistry.nunique().eq(1).all()
        a=p.groupby(key)[raw].sum();a['n_inhibitory']=p.groupby(key).size()
        a=a.reindex(d[key],fill_value=0)
        assert np.array_equal(a,d[raw+['n_inhibitory']])
        assert np.array_equal(d.gate20,d.n_inhibitory>=20)
        assert int(d.n_inhibitory.sum())==len(p)
        counts[label]={'count_table':countfile,'count_sha256':sha(countfile),'per_nucleus_table':cellfile,'per_nucleus_sha256':sha(cellfile),'donors':int(d.donor_id.nunique()),'rows':len(d),'rows_eligible':int(d.gate20.sum()),'nuclei':len(p),'eligible_nuclei':int(d.loc[d.gate20,'n_inhibitory'].sum()),'per_record_aggregation_match':True}
        audit[label]={}
        for (reg,grp),x in d.groupby(['region','group']):
            v=x[x.gate20]; n=len(v)
            nz={g:int((v[g+'_UMI']>0).sum()) for g in G}
            both=int((v[[g+'_UMI' for g in G]]>0).all(axis=1).sum())
            dz=int((v[[g+'_UMI' for g in G]]==0).all(axis=1).sum())
            complete=bool(v.sex.isin(['male','female']).all() and np.isfinite(v.age).all())
            released=bool(complete and (v.library_raw_sum>0).all() and all(s>=5 and s/n>=.80 for s in nz.values()))
            inferential_role=('exploratory' if label=='psychad' and grp=='FTD' else 'sensitivity' if label=='rexach' and reg!='INS' else 'main')
            selected=p[p[key].isin(v[key])]
            record=dict(group=grp,region=reg,n_total=len(x),n=n,n_nuclei=int(v.n_inhibitory.sum()),detect=nz,
                detect_fraction={g:s/n for g,s in nz.items()},zero_fraction={g:1-s/n for g,s in nz.items()},
                double_positive=both,double_zero=dz,double_zero_fraction=dz/n,covariates_complete=complete,
                library_raw_sum_total=int(v.library_raw_sum.sum()),library_raw_sum_q1_median_q3=q(v.library_raw_sum),
                library_raw_sum_min_max=[int(v.library_raw_sum.min()),int(v.library_raw_sum.max())],
                mean_per_nucleus_depth_by_record_q1_median_q3=q(v.library_raw_sum/v.n_inhibitory),
                per_nucleus_depth_q1_median_q3=q(selected.library_raw_sum),
                target_umi_total={g:int(v[g+'_UMI'].sum()) for g in G},released=released,inferential_role=inferential_role)
            audit[label][reg+'/'+grp]=record
            print(label,reg,grp,'n=',n,'detected=',nz,'double zero=',dz,'release=',released,flush=True)
        for g in G:
            d[g+'_detected']=d[g+'_UMI']>0
            d[g+'_positive_nucleus_fraction']=d[g+'_positive_nuclei']/d.n_inhibitory
        d['double_zero']=(d[[g+'_UMI' for g in G]]==0).all(axis=1)
        d['mean_umi_per_nucleus']=d.library_raw_sum/d.n_inhibitory
        d[['donor_id','region','group','gate20','n_inhibitory','library_raw_sum','mean_umi_per_nucleus','double_zero',*[g+s for g in G for s in ['_detected','_positive_nucleus_fraction']]]].to_csv(B/(label+'_per_record_coverage.csv'),index=False)
    x=dict(state='PASS_audit_gate_applied', plan_sha256=pr['plan_sha256'],criteria=dict(min_nuclei=20,min_detected_per_gene=5,min_detected_fraction_per_gene=.8,keep_double_zero=True),counts=counts,groups=audit)
    write('coverage_audit.json',x)
if __name__=='__main__':main()

