from pathlib import Path
import numpy as np,pandas as pd,hashlib,json,re
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from scipy.spatial import cKDTree
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
assert sha('PLAN.md')==Path('PLAN.sha256').read_text().split()[0]
sets={k:v.replace('NUP358','RANBP2').split() for k,v in re.findall(r'^- (\w+): (.+)$',Path('PLAN.md').read_text(encoding='utf8'),re.M)}
axis=['ZNF335','ANKLE2']
exclude=set(sum(sets.values(),axis))
assert len(sets)==4 and all(not set(axis)&set(g) for g in sets.values())
def Z(a):return (a-a.mean(axis=0))/a.std(axis=0,ddof=1)
def fit(y,v,c,off=None):
 X=np.column_stack((np.ones(len(y)),v,c)).astype(float); y=np.array(y,float)
 df=len(y)-X.shape[1]
 assert np.linalg.matrix_rank(X)==X.shape[1]
 if off is None:
  b=np.linalg.lstsq(X,y,rcond=None)[0];mu=X@b; w=np.ones(len(y));s=1
 else:
  b=np.zeros(X.shape[1]);b[0]=np.log(y.sum()/np.exp(off).sum());s=np.log(2)
  for _ in range(80):
   mu=np.exp(off+X@b)
   step=np.linalg.solve(X.T@(X*mu[:,None]),X.T@(y-mu));b+=step
   if np.max(abs(step))<1e-13:break
  assert np.max(abs(step))<1e-11
  mu=w=np.exp(off+X@b)
 A=np.linalg.solve(X.T@(X*w[:,None]),X.T)
 h=w*(X*A.T).sum(1)
 se=np.linalg.norm(A[1]*(y-mu)/(1-h))/s;beta=b[1]/s
 d=t.ppf(.975,df)*se
 return dict(n=len(y),df=df,beta=beta,se=se,low=beta-d,high=beta+d,p=2*t.sf(abs(beta/se),df),maxhat=h.max())
def save(rows,path):
 d=pd.DataFrame(rows);d['holm']=d.groupby('family').p.transform(lambda x:multipletests(x,method='holm')[1])
 d['support']=(d.holm<.05)&((d.beta>0)&(d.percentile>=95) if 'percentile' in d else d.beta<0)
 d.to_csv(path,index=False);print(d[['cohort','model','outcome','beta','p','holm']+(['percentile'] if 'percentile' in d else [])].round(6).to_string(index=False))
M=Path('../AD_link_followup_v1');P=Path('../GSE183068_broad_v1');src=Path('../../data/source')
cps=next((src/'SEA_AD/phenotypes').glob('*local_cps*xlsx'))
cp=pd.read_excel(cps,'Gabitto 2024',index_col=0)
assert cp.index.is_unique and 'Gabitto 2024 (MTG)' in str(pd.read_excel(cps).values.tolist())
cp.to_csv('module5_official_CPS.csv')
rng=np.random.default_rng(20261215)
r5=[];r6=[];null=[];matches=[];files=[cps];coverage=[]
for co,root,prefix,n in [('MTG',M,'MTG_GABAergic',83),('PFC',P,'Inhibitory_neurons__primary',44)]:
 mt=co=='MTG';cf=root/(prefix+'_counts.tsv.gz');mf=root/(prefix+'_metadata.csv')
 genes=M/'genes.csv' if mt else src/'GSE183068/GSM5550450_Gan_1.features.tsv.gz'
 files.extend([cf,mf,genes])
 manifest=pd.read_csv(root/'artifact_manifest.csv')
 for f in [cf,mf]:assert manifest.loc[manifest.path.str.endswith(f.name),'sha256'].item()==sha(f)
 raw=pd.read_csv(cf,sep='\t',index_col=0)
 m=pd.read_csv(mf).set_index('sample_id' if mt else 'GSM')
 assert len(m)==n==len(raw.columns) and raw.index.is_unique and m.index.is_unique and set(raw)==set(m.index)
 raw=raw[m.index];lib=raw.sum().to_numpy()
 ann=pd.read_csv(genes,index_col=0).symbol if mt else pd.read_csv(genes,index_col=0,sep='\t',header=None)[1]
 assert ann.index.is_unique and raw.index.isin(ann.index).all()
 cnt=raw.groupby(ann.reindex(raw.index)).sum().T
 if mt:
  assert np.array_equal(lib,m.raw_library_UMIs) and m.donor.nunique()==83
  m['CPS']=cp.loc[m.donor,'CPS'].values
  assert m.CPS.notna().all()
  cp.assign(in_MTG83=cp.index.isin(m.donor)).to_csv('module5_alignment.csv')
  c=np.column_stack([Z(m[['age','rin','pmi']]),m.sex=='Male'])
  fr=m.filter(regex='^fraction__')
  assert fr.shape[1]==9 and np.allclose(fr.sum(axis=1),1)
  for model in ['QP','OLS','QP_comp','OLS_comp']:
   for g in axis:
    qp=model.startswith('QP')
    y=cnt[g] if qp else np.log2(1+1e6*cnt[g]/lib)
    r5.append(dict(cohort=co,model=model,outcome=g,family=model,**fit(y,m.CPS,c if '_' not in model else np.c_[c,Z(fr.iloc[:,:8])],np.log(lib) if qp else None)))
 else:
  c=np.column_stack([Z(m.age),m.sex=='M',m.genotype=='WT'])
  ref=pd.read_csv(P/'target_coverage.csv').query("key=='Inhibitory_neurons__primary'").pivot(index='GSM',columns='gene',values='UMI')
  assert np.array_equal(cnt[axis],ref.loc[m.index,axis])
 c=np.c_[c,Z(np.log(lib))]
 L=np.log2(1+1e6*cnt.div(lib,axis=0));L=L.loc[:,L.std()>1e-12]
 z=Z(L);sc=z[axis].copy();sc['AxisScore']=sc.mean(axis=1)
 D=Z(np.column_stack([L.mean(),(L>0).mean()]))
 pool=np.where(~L.columns.isin(exclude))[0];tree=cKDTree(D[pool])
 for prog,geneset in sets.items():
  gs=[g for g in geneset if g in L]
  coverage.extend(dict(cohort=co,program=prog,gene=g,available=g in gs) for g in geneset)
  assert len(gs)>=len(geneset)*(.8 if prog!='E14_5' else 1)
  ids=L.columns.get_indexer(gs)
  near=pool[tree.query(D[ids],k=100)[1]]
  draw=np.empty((1000,len(ids)),int)
  for i in range(1000):
   seen=set()
   for j,opts in enumerate(near):
    k=opts[rng.integers(100)]
    while k in seen:k=opts[rng.integers(100)]
    seen.add(k);draw[i,j]=k
  for j,g in enumerate(gs):
   a=np.array([L.mean().loc[g],(L[g]>0).mean()])
   v=L.iloc[:,draw[:,j]].values
   matches.append([co,prog,g,*a,v.mean(),(v>0).mean(),np.linalg.norm(D[draw[:,j]]-D[ids[j]],axis=1).mean()])
  sc[prog]=z[gs].mean(axis=1)
  background=z.values[:,draw].mean(axis=2)
  btab=pd.DataFrame(dict(cohort=co,program=prog,iteration=np.arange(1,1001),genes=[';'.join(L.columns[u]) for u in draw]))
  for pred in (['ZNF335'] if prog=='E14_5' else ['AxisScore']+axis):
   v=sc[pred];stat=fit(sc[prog],v,c)
   X=np.c_[np.ones(n),v,c];b0=np.linalg.lstsq(X,background,rcond=None)[0][1]
   btab[pred]=b0
   r6.append(dict(cohort=co,model=pred,outcome=prog,family='E14_5' if prog=='E14_5' else co+'_'+pred,size=len(gs),**stat,percentile=100*np.mean(b0<stat['beta']),emp_p=(1+sum(b0>=stat['beta']))/1001,null_mean=b0.mean(),null_sd=b0.std(ddof=1)))
  null.append(btab)
 sc.to_csv(co+'_scores.csv')
pd.concat(null).to_csv('module6_background.csv.gz',index=False)
pd.DataFrame(coverage).to_csv('module6_coverage.csv',index=False)
pd.DataFrame(matches,columns='cohort program gene mean_log detection matched_mean_log matched_detection mean_match_distance'.split()).to_csv('module6_matching.csv',index=False)
pd.DataFrame([dict(path=str(f.resolve()),sha256=sha(f)) for f in files]).to_csv('local_inputs.csv',index=False)
save(r5,'module5_seaad_cps_results.csv');save(r6,'module6_programs.csv')
