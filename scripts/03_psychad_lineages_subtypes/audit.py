from pathlib import Path
import numpy as np, pandas as pd, hashlib,json,os
os.chdir(Path(__file__).resolve().parent)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
plan=sha('PLAN.md')
assert plan==Path('PLAN.sha256').read_text().split()[0]=='ca0aeb6da2e8b00e402aa8e751f1f53be6f9b99418e3caeae8b672cb7befb7d3'
assert __debug__
genes=['ZNF335','ANKLE2']
L='IN EN Micro Astro Oligo OPC'.split()
S='IN_ADARB2 IN_LAMP5_LHX6 IN_LAMP5_RELN IN_PVALB IN_PVALB_CHC IN_SST IN_VIP'.split()
P=['lineage','in_subclass']
u=[g+'_UMI' for g in genes]
fields=['n_nuclei','library_raw_sum']+u+[g+'_positive_nuclei' for g in genes]
history=['../PsychAD_two_gene_models_v1_20261127/primary_results.csv','../PsychAD_subclass_and_depth_sensitivity_v1_20261128/donor_subclass_proportions.csv','../PsychAD_two_gene_counts_v1_20261125/donor_counts.csv']
receipt=Path('data/psychad_lineages_colab_receipt.json')
for f in history+[receipt]: assert sha(f) in Path('PLAN.md').read_text(encoding='utf8'),f
rec=json.loads(receipt.read_text())
for f,h in rec['outputs'].items():assert sha(Path('data')/f)==h
a,b=[pd.read_csv('data/psychad_596_donor_'+k+'_counts.csv') for k in P]
d=a[a.lineage=='IN'].sort_values('donor_id').set_index('donor_id')
ids=d.index
assert len(d)==596 and d.group.value_counts().to_dict()=={'AD':332,'Control':264}
assert set(d.sex)=={'male','female'} and a.n_nuclei.sum()==2486206
def equal(x,y): pd.testing.assert_frame_equal(x.sort_index(),y.sort_index(),check_dtype=False,check_names=False,check_exact=True)
meta=['group','age','sex']
old=pd.read_csv(history[2]).set_index('donor').rename(columns={'n_inhibitory':'n_nuclei'})
equal(d[meta+fields],old[meta+fields])
wide=pd.read_csv(history[1]).set_index('donor')
equal(b.pivot(index='donor_id',columns='subclass',values='n_nuclei').fillna(0)[S],wide[[s+'_n' for s in S]].rename(columns=lambda x:x[:-2]))
def nuclei():
 z=pd.read_csv('data/psychad_596_in_nuclei_with_subclass.csv.gz')
 assert len(z)==344503==z.census_coordinate.nunique()==z.h5ad_row.nunique() and not z.isna().any().any()
 assert (d.group.loc[z.donor_id].values==z.group.values).all()
 z['n_nuclei']=1
 z['library_raw_sum']=z.raw_sum
 for g in genes:z[g+'_positive_nuclei']=(z[g+'_UMI']>0).astype(int)
 equal(z.groupby(['donor_id','subclass'])[fields].sum(),b.set_index(['donor_id','subclass'])[fields])
 equal(z.groupby('donor_id')[fields].sum(),d[fields])
 return z
sets={}
for f,key,labels,prefix in [(a,'lineage',L+['PVM','Adaptive','Mural','Endo'],P[0]),(b,'subclass',S,P[1])]:
 assert set(f[key])==set(labels) and not f.duplicated(['donor_id',key]).any() and not f.isna().any().any()
 assert (f[fields]>=0).all().all() and (f.library_raw_sum>0).all()
 equal(f[['donor_id']+meta].drop_duplicates().set_index('donor_id'),d[meta])
 rows=[]
 for k in labels:
  x=f[f[key]==k].set_index('donor_id').sort_index()
  y=sets[k]=x[x.n_nuclei>=20]
  r={key:k,'total_nuclei':x.n_nuclei.sum(),'n_any':len(x),'n_absent':596-len(x),'n_ge20':len(y),'n_AD_ge20':sum(y.group=='AD'),'n_Ctrl_ge20':sum(y.group=='Control'),'nuclei_ge20':y.n_nuclei.sum(),'median_depth_ge20':y.library_raw_sum.median(),'median_nuclei_ge20':y.n_nuclei.median(),'both_detect_ge20':(y[u]>0).all(axis=1).mean()}
  for g in genes:r[g+'_detect_ge20']=(y[g+'_UMI']>0).mean()
  rows.append(r)
 if __name__=='__main__':pd.DataFrame(rows).to_csv(prefix+'_coverage_audit.csv',index=False)
if __name__=='__main__':
 z=nuclei()
 print('PASS: plan, receipt, historical IN, 596 x 7, per-nucleus aggregates',len(z),len(ids))