from gate import *
def write(f,x):P(f).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf8')
def read(f):return json.loads(P(f).read_text(encoding='utf8'))
runs=read('foreground.json')
assert len(runs)==6 and all(r['exit_code']==0 for r in runs)
checks=read('SELF_CHECK.json')
assert all(checks['checks'].values()) and checks['max_abs_diff']<1e-10
assert sha('REPORT.md') in runs[-1]['stdout'][-1]
write('execution.json',dict(date='2026-12-15',mode='local synchronous foreground; no external downloads or background jobs',entry='python run.py',launcher_note='run.ps1 not executed: PowerShell policy prevented script launch; used local Python foreground runner without changing policy',first_freeze=dict(command='python freeze.py',exit_code=0,sha256=sha('PLAN.md')),preflight_corrections=[
 dict(command='python gate.py',exit_code=1,error='AssertionError: raw batch subject set included NA',fix='Use identified runs only for donor-set equality. Count 2 unlinked runs; no assignments imputed.'),
 dict(command='Rscript --vanilla independent_verify.R',exit_code=1,error='utils::unzip: zip file cannot be opened under C locale for Unicode path',fix='Chinese_China.utf8 locale; readxl verified 25 rows'),
 dict(command='Rscript --vanilla independent_verify.R',exit_code=1,error="lm.fit: NA/NaN/Inf in y (NUP62 constant)",fix='Apply already frozen nonconstant coverage rule independently in R. Retain NUP62 in coverage; no substitution. No changes to PLAN or Python models.')],official_run=runs,verification='seal.py reopens and verifies artifacts and inputs'))
write('checkpoint.json',dict(date='2026-12-15',state='PASS',ACTIVE_OBJECT=str(P.cwd()),canonical_summary=dict(path=str(P('../../research summary.md').resolve()),sha256=sha('../../research summary.md'),modified=False,action='Read before continuation; review and manual update reserved for user'),LAST_CONFIRMED_RESULT=dict(A=checks['decision'],B='Positive in both pathology groups',C='No corrected subclass DE or global heterogeneity',D='Tdual 49.7 percentile',E='Nuclear pore 76.1 percentile: no dual pass. GABAergic synapse 99.7: dual pass.',R_max_abs_diff=checks['max_abs_diff']),NEXT_EXECUTABLE_ACTION='User review; no pending models or downloads. Do not count shared donors again.',INPUT_PATHS='inputs.sha256',ACCEPTANCE_EVENT='SELF_CHECK.json + crosscheck_python_vs_R.csv + artifact_sha256.json',report='REPORT.md',plan_sha256=sha('PLAN.md')))
check()
def files():
 return sorted([f for f in P('.').rglob('*') if f.is_file() and f.name!='artifact_sha256.json' and f.parts[0] not in ['mpl','__pycache__'] and not f.parts[0].startswith('Rtmp')])
hashes={f.as_posix():sha(f) for f in files()}
write('artifact_sha256.json',hashes)
assert read('artifact_sha256.json')=={f.as_posix():sha(f) for f in files()}
print('VERIFIED',len(hashes),'hashes,',len(checks['checks']),'checks,',checks['max_abs_diff'])
