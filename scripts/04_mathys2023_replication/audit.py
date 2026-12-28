from models import *
import sys,scipy,matplotlib,platform
from PIL import Image
def read(k):return pd.read_csv('mathys2023_'+k+'.csv',float_precision='round_trip')
def dump(f,o):P(f).write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
checks={}
def test(k,outcome):
 checks[k]=bool(outcome)
 assert outcome,k
def near(a,b):return np.allclose(a,b,atol=1e-10,rtol=0)
check()
test('input_SHA12_and_PLAN_and_receipt',True)
test('PB_full_totals_and_axis',qc['max_abs_delta']==[0,0,0] and pb.shape==(33538,423))
test('celltype_sum_and_mapping',qc['mapped']==329699 and qc['unmatched']==0 and len(mp)==25)
test('donor_gates',m.A.sum()==416 and m.S1.sum()==417 and m.loc[m.A,'AD'].sum()==231)
test('no_overlap_S4',not m[m.S4].overlap.any() and m.S4.sum()==368)
test('single_only_S5',m[m.S5].single.all() and m.S5.sum()==366)
test('historical_and_summary_hashes',sha('../../research summary.md')==P('inputs.sha256').read_text().splitlines()[-1][:64])
A=read('primary_de');B=read('coexpression');C=read('subclass_de');H=read('subclass_heterogeneity');S=read('subclass_standardization');LO=read('subclass_loso')
D=read('background_specificity');E=read('mechanism_programs')
for nm,tab,n in zip(['A','B','C','H','S','LO','D','E'],[A,B,C,H,S,LO,D,E],[12,4,10,2,2,10,6,36]):
 test(nm+'_rows_finite',len(tab)==n and np.isfinite(tab.select_dtypes('number')).all().all())
test('primary_exact',list(A.model.unique())==['A','S1','S2','S3','S4','S5'] and list(A.n[::2])==[416,417,416,416,368,366])
test('Holm_A',near(A.Holm2,A.groupby('model').P.transform(holm)))
test('Holm_C',all(near(v.Holm10,holm(v.P)) and near(v.Holm5,v.groupby('gene').P.transform(holm)) for v in [C,LO]) and all(near(v.Holm2,holm(v.P)) for v in [H,S]))
test('Holm_E',near(E.Holm3,E.groupby(['group','family']).P.transform(holm)))
test('E_gate',all(E.dual_gate==((E.beta>0)&(E.Holm3<.05)&(E.percentile>=95))))
q=A.iloc[:2]
decision='未判定'
if (q.beta<0).all() and (q.Holm2<.05).any():decision='正式双降复现' if (q.Holm2<.05).all() else '部分支持'
elif (q.lo.values>np.array([-.096,-.129])).all():decision='实质性不复现（PsychAD 预设效应幅度）'
bs=np.load('coexpression_draws.npz')
for r in B.itertuples():
 key=r.group+r.adjust;v=bs[key];u=bs[key+'_loo']
 test('B_'+key,len(v)==5000 and len(u)==r.n and near(np.quantile(v,[.025,.975]),[r.lo,r.hi]) and near([min(u),max(u)],[r.loo_min,r.loo_max]))
pairs=read('D_pairs');fitD=read('D_fits').set_index('gene');matches=read('D_matching')
test('D_distinct_1000',len(pairs)==len(set(tuple(sorted(p)) for p in pairs[['ref1','ref2']].values))==1000 and all(pairs.ref1!=pairs.ref2))
y,a,s=expression(I)
pool=np.flatnonzero((a[:,1]>=.2)&(s>0)&~np.isin(names,genes))
test('D_pool',all(D.pool==len(pool)))
scores=-fitD.beta/fitD.SE
test('D_target_A',near(scores.loc[genes],-q.beta/q.SE))
refs=[]
for j,g in enumerate(genes):
 ids=matches[matches.target==g].neighbor.tolist()
 test('D_neighbors_'+g,len(set(ids))==100 and set(pairs['ref'+str(j+1)])<=set(ids)==set(names[nearest(pool,a,g)[0]]))
 refs.append(scores.loc[ids].values)
refs.append(np.minimum(scores.loc[pairs.ref1].values,scores.loc[pairs.ref2].values))
test('D_Tdual',near(refs[-1],pairs.Tdual) and near(D.observed.iloc[2],min(scores.loc[genes])))
for lvl,mask in levels():
 idx=I[mask];x=Xmat(idx,group=lvl!='All',depth=True)
 Y=pb.loc[fitD.index,idx].div(d.loc[idx,lib],axis=1).T.rank().values
 Q=np.linalg.qr(x)[0];R=np.corrcoef((Y-Q@(Q.T@Y)).T)
 arr=R[fitD.index.get_indexer(pairs.ref1),fitD.index.get_indexer(pairs.ref2)]
 test('D_rho_'+lvl,near(arr,pairs['rho_'+lvl]) and near(R[fitD.index.get_loc(genes[0]),fitD.index.get_loc(genes[1])],D.observed.iloc[len(refs)]))
 refs.append(arr)
test('D_percentiles',near([np.mean(x<y)*100 for x,y in zip(refs,D.observed)],D.percentile))
test('D_equals_B',near(D.observed.iloc[-2:],B[B.adjust=='base'].r))
cov=read('E_coverage');eb=pd.read_csv('E_background.csv.gz',float_precision='round_trip')
mat=read('E_matching')
test('E_frozen',len(cov)==177 and set(cov[~cov.available].gene)=={'NUP62'} and pb.loc['NUP62'].sum()==0)
test('E_background_rows',len(eb)==12000 and not eb.duplicated(['group','program','draw']).any())
err=[]
for lvl,mask in levels():
 Y,a,s=expression(I[mask]);Z=(Y-a[:,0,None])/np.where(s==0,1,s)[:,None]
 controls=Xmat(I[mask],group=lvl!='All')
 pool=np.flatnonzero((s>0)&~np.isin(names,genes+sum(programs.values(),[]))&(names!=''))
 axis=Z[[gid(g) for g in genes]]
 for pr in programs:
  subset=eb[(eb.group==lvl)&(eb.program==pr)]
  avail=cov[(cov.group==lvl)&(cov.program==pr)&cov.available].gene.tolist()
  sets=[r.split(';') for r in subset.genes]
  ok=all(len(set(v))==len(v)==len(avail) for v in sets)
  for j,member in enumerate(avail):
   candidates=mat[(mat.group==lvl)&(mat.target==member)].neighbor
   ok=ok and set(v[j] for v in sets)<=set(candidates)==set(names[nearest(pool,a,member)[0]])
  test('sets_'+lvl+pr,ok and len(sets)==1000)
  M=Z[np.array([[gid(g) for g in lst] for lst in sets])].mean(1)
  for name,V in zip(['AxisScore']+genes,[axis.mean(0),*axis]):
   row=E[(E.group==lvl)&(E.program==pr)&(E.predictor==name)].iloc[0]
   residual=resid(controls,V)
   estimates=M@residual/(residual@residual)
   err.append(np.max(np.abs(estimates-subset[name].values)))
   assert near(np.mean(estimates<row.beta)*100,row.percentile)
test('E_all_36000_background_slopes_and_percentiles',max(err)<1e-10)
cross=pd.read_csv('crosscheck_python_vs_R.csv')
nr=len(cross[['table','id']].drop_duplicates());mx=cross.abs_diff.max()
test('independent_R',nr==72 and len(cross)==796 and not cross.isna().any().any() and mx<1e-10 and near(abs(cross.Python-cross.R),cross.abs_diff))
audit=json.loads(P('figure_check.json').read_text())
test('layout',all(audit[k]['texts']>=70 and not audit[k]['outside'] and not audit[k]['overlaps'] for k in ['canvas','pdf']))
with Image.open('mathys2023_in_replication_summary.png') as im:im.verify()
test('PNG_PDF',P('mathys2023_in_replication_summary.pdf').read_bytes().startswith(b'%PDF'))
summary=dict(status='PASS',date='2026-12-15',plan=sha('PLAN.md'),input_QC=qc,checks=checks,decision=decision,R_version='4.6.1',R_models=nr,R_values=len(cross),max_abs_diff=mx,E_background_FWL_max_abs_diff=float(max(err)),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,figure=audit)
dump('SELF_CHECK.json',summary)
print('PASS',len(checks),nr,mx,max(err),decision)
