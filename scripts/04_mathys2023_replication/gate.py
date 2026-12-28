from pathlib import Path as P
import hashlib,json
def sha(f):return hashlib.sha256(P(f).read_bytes()).hexdigest()
def check():
 assert sha('PLAN.md')==P('PLAN.sha256').read_text().split()[0]=='a9aae7e1487e9c18b192c9afc064efa557aa62a933a01af9d5e7dd2033a1b07d'
 z=P('inputs.sha256').read_text(encoding='utf8')
 assert P('PLAN.md').read_text(encoding='utf8').endswith(z)
 for row in z.splitlines():
  v,f=row.split('  ');assert sha(f)==v,f
 for f,v in json.loads(next(P('data').glob('*.json')).read_text())['outputs'].items():assert sha(P('data')/f)==v
check()
import pandas as pd,numpy as np
h=P('../drylab_light_recon_v1_20261215')
def raw(f):return h/'raw'/f
genes=['ZNF335','ANKLE2'];cats='VIP SST PVALB LAMP5 PAX6'.split()
lib='library_raw_sum';nc='n_nuclei';ct='cell_type_high_resolution'
fields=[nc,lib]+[g+'_UMI' for g in genes]+[g+'_positive_nuclei' for g in genes]
def src(name):return 'data/mathys2023_in_'+name
d=pd.read_csv(src('donor_counts.csv'),index_col=0)
u=pd.read_csv(src('donor_celltype_counts.csv'))
pb=pd.read_table(src('donor_pseudobulk_full.tsv.gz'),index_col=0,keep_default_na=False)
assert pb.shape==(33538,423) and pb.index.is_unique and d.index.is_unique and set(pb)==set(d.index) and len(d)==423
assert pb.values.dtype.kind in 'iu' and pb.values.min()>=0
pb=pb[d.index]
delta=np.vstack([pb.sum().values,pb.loc[genes].values])-d[fields[1:4]].values.T
assert not delta.any() and d[nc].sum()==329699
mp=pd.read_excel(raw('Inhibitory_neuron_subclass_assignment_PFC.xlsx'))
assert len(mp)==25 and set(mp.iloc[:,0])==set(u[ct]) and set(mp.subclass)==set(cats) and not u.duplicated(['subject',ct]).any()
u['subclass']=u[ct].map(mp.set_index(mp.columns[0]).subclass)
assert u.subclass.notna().all() and set(u.subject)==set(d.index)
agg=u.groupby(['subject','subclass'])[fields].sum()
sub={c:agg.xs(c,level=1).reindex(d.index,fill_value=0) for c in cats}
assert (sum(sub.values())==d[fields]).all().all()
m=pd.read_table(raw('individual_metadata_deidentified.tsv'),index_col=0)
o=pd.read_csv(raw('Study_Participant_Overlap_deidentified.csv'),index_col=0)
b=pd.read_table(raw('batch.tsv'))
assert len(m)==len(o)==427 and m.index.is_unique and o.index.is_unique and set(m.index)==set(o.index)==set(b.subject.dropna())>=set(d.index)
assert (o.Mathys_Cell_2023==o.index).all() and o.Mathys_Nature_2024.nunique()==o.Mathys_Nature_2024.count()==48
assert len(b)==480 and b.batch.nunique()==15
m['AD']=m.Pathologic_diagnosis_of_AD.map({'yes':1,'no':0})
m['overlap']=o.Mathys_Nature_2024.notna()
m['batches']=b.groupby('subject').batch.agg(lambda x:';'.join(sorted(set(x))))
m['single']=b.groupby('subject').batch.nunique()==1
assert (~m.single).sum()==50 and not m[['AD','age_death','msex']].isna().any().any()
m=m.join(d[[nc,lib]])
for c in cats:m[c]=sub[c][nc]/d[nc]
m['S1']=m[nc]>=20
m['A']=m.S1&m.pmi.notna()
m['S4']=m.A&~m.overlap
m['S5']=m.A&m.single
m=m.sort_index()
I=d.index[m.A.loc[d.index]]
assert len(I)==416 and m.loc[I].AD.sum()==231 and m.S1.sum()==417 and m[m.S1].AD.sum()==232
cv=pd.read_csv(h/'module6_coverage.csv')
programs={}
for line in (h/'PLAN.md').read_text(encoding='utf8').splitlines():
 if line.startswith(('- Nuclear_','- GABAergic_','- E14_5:')):
  k,v=line[2:].split(': ')
  programs[k]=v.replace('NUP358','RANBP2').split()
  for cohort in ['MTG','PFC']:assert programs[k]==cv[(cv.cohort==cohort)&(cv.program==k)].gene.tolist()
assert list(map(len,programs.values()))==[11,24,16,8]
qc=dict(shape=list(pb.shape),max_abs_delta=abs(delta).max(axis=1).tolist(),nuclei=int(d[nc].sum()),mapped=int(u[nc].sum()),unmatched=0,types=25,observed_donor_type_rows=len(u),unlinked_runs=int(b.subject.isna().sum()),multi_batch=50,overlap48_IN=int(m.loc[d.index].overlap.sum()),overlap48_A=int(m[m.A].overlap.sum()),multi_A=int((~m[m.A].single).sum()),S4_remaining=int(m[m.S4].overlap.sum()),detection417=(d.loc[d[nc]>=20,fields[2:4]]>0).mean().to_dict())
if __name__=='__main__':
 print(qc);print(m[['S1','A','S4','S5']].sum())
 print([(c,(sub[c].loc[I,nc]>=20).sum()) for c in cats])
 print(set(sum(programs.values(),[]))-set(pb.index))
