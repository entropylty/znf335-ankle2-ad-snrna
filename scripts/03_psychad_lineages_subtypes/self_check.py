from audit import *
import platform,scipy,matplotlib,pymupdf
from PIL import Image
from scipy.stats import rankdata
def read(f):return pd.read_csv(f+'.csv',float_precision='round_trip')
def dump(f,obj):Path(f).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
summary=Path('../../research summary.md').resolve()
assert sha(summary)=='59b16b64c0657d54ce9a1534c854de42a45dadb0849aef34cfbd2889e5a4a266'
execs=json.loads(Path('execution.json').read_text(encoding='utf-8-sig'))
assert len(execs)==6 and all(r['exit']==0 for r in execs)
checks={}
def check(label,success):
 assert success,label
 checks[label]='PASS'
counts={'lineage_coverage_audit':10,'in_subclass_coverage_audit':7,'lineage_de_results':24,'in_subclass_de_results':28,'lineage_interaction_results':30,'in_subclass_heterogeneity':28,'lineage_coexpression_results':12,'in_subclass_coexpression_results':14,'in_subclass_standardization_and_loso':16,'crosscheck_python_vs_R':1378,'historical_IN_check':20}
for f,n in counts.items():
 x=read(f)
 check(f,len(x)==n and not x.duplicated().any() and not np.isinf(x.select_dtypes('number')).any().any())
 if 'P' in x:
  p=x.loc[x.P.notna(),'P']
  check(f+' probabilities',p.between(0,1).all() and len(p)==n-(2 if 'loso' in f else 0))
cov=read('lineage_coverage_audit').set_index('lineage')
check('separate immune labels',cov.loc[['Micro','PVM','Adaptive'],'total_nuclei'].tolist()==[117201,7725,4392] and set(read('lineage_de_results').lineage)==set(L))
cross=read('crosscheck_python_vs_R')
check('independent R tolerance',cross.abs_diff.max()<1e-10 and (cross.Python-cross.R).abs().max()<1e-10 and not cross.isna().any().any() and len(cross.groupby(['table','key']))==124)
historical=read('historical_IN_check').abs_diff.max()
check('prior IN tolerance',historical<1e-10)
draw=np.load('bootstrap_draws.npz')
check('bootstrap shape',len(draw.files)==28 and all(draw[k].shape==(5000,) and np.isfinite(draw[k]).all() for k in draw.files))
def check_ci(r,k):
 check(k+' bootstrap',r.bootstrap_valid==5000 and np.allclose(np.percentile(draw[k],[2.5,97.5]),[r.CI_low,r.CI_high],rtol=0,atol=1e-13))
for prefix in P:
 for _,r in read(prefix+'_coexpression_results').iterrows():
  k=r.iloc[0];name=k+'_'+r.group
  check_ci(r,name)
  x=sets[k];x=x[x.group==r.group]
  def corr(x):
   Z=np.column_stack([np.ones(len(x)),x.age,x.sex=='male',np.log(x.library_raw_sum)])
   Q=np.linalg.qr(Z)[0]
   Y=rankdata(x[u].to_numpy()*1e6/x.library_raw_sum.values[:,None],axis=0)
   return np.corrcoef(Y-Q@(Q.T@Y),rowvar=False)[0,1]
  loo=[corr(x.drop(i)) for i in x.index]
  check(name+' QR and LOO',r.LOO_n==r.n==len(x) and np.allclose([r.r,r.LOO_min,r.LOO_max],[corr(x),min(loo),max(loo)],atol=1e-12,rtol=0))
mix=read('in_subclass_standardization_and_loso')
pred=read('standardization_weights_predictions')
for _,r in mix.head(2).iterrows():
 check_ci(r,'standard_'+r.gene)
 t=pred[pred.gene==r.gene]
 val=np.log2((t.weight@t.AD_CPM)/(t.weight@t.Control_CPM))
 check('fixed composition '+r.gene,abs(val-r.log2FC)<1e-12 and np.isclose(t.weight.sum(),1) and r.n==len(set.union(*(set(sets[k].index) for k in S))))
check('LOSO',mix.iloc[2:].Holm14.lt(.05).all() and mix.iloc[2:].CI_high.lt(0).all() and set(mix.omitted.dropna())==set(S))
check('subtype effects',sum(read('in_subclass_de_results').iloc[:14].Holm14<.05)==5)
test=read('lineage_interaction_results')
for m,t in test.groupby('model'):
 check(m+' Holm families',t.Holm4.count()==4 and t.Holm6.count()==6 and t[t.Holm4<.05][['other','gene']].values.tolist()==[['Micro','ANKLE2']] and (t.Holm6<.05).sum()==3)
fig='psychad_celltype_and_subtype_summary'
with Image.open(fig+'.png') as im:
 size=im.size;im.verify()
with pymupdf.open(fig+'.pdf') as pdf:
 check('figure',len(pdf)==1 and size==(4550,3780) and not json.loads(Path('figure_check.json').read_text())['overlaps'] and 'Fixed mix' in pdf[0].get_text())
check('report',plan in Path('REPORT.md').read_text(encoding='utf8'))
dump('SELF_CHECK.json',dict(status='PASS',checks=checks,versions=dict(python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__),rows=counts,png_size=size))
dump('checkpoint.json',dict(date='2026-12-15',state='completed_self_checked_pending_user_review',active_object=str(Path.cwd()),canonical_summary=dict(path=str(summary),modified=False,sha256=sha(summary),note='用户要求审查后自行更新 research summary.md；历史结果只读。'),plan_sha256=plan,inputs={str(Path(k).resolve()):sha(k) for k in list(Path('data').glob('*'))+history},last_confirmed_result='Only ANKLE2 IN-Micro passed primary Holm4; neither subtype global Wald passed Holm2; both effects negative after fixed mix and all omissions.',primary=test.iloc[:4].drop(columns=['Holm6']).to_dict('records'),global_wald=read('in_subclass_heterogeneity').iloc[:2].dropna(axis=1).to_dict('records'),max_abs_diff_R=cross.abs_diff.max(),historical_IN_max_diff=historical,checks_passed=len(checks),acceptance_event='Foreground pipeline, numerical crosscheck, figure and manifest validation; independent user review pending',next_executable_action='用户审查 REPORT.md、crosscheck_python_vs_R.csv 和清单后统一登记；不自动改总记录。',artifacts='artifact_sha256.json'))
manifest={p.as_posix():sha(p) for p in sorted(Path('.').rglob('*')) if p.is_file() and p.name!='artifact_sha256.json'}
dump('artifact_sha256.json',manifest)
assert all(sha(p)==h for p,h in json.loads(Path('artifact_sha256.json').read_text(encoding='utf8')).items())
print('PASS',len(checks),'checks;',len(manifest),'reopened files, excluding manifest itself')