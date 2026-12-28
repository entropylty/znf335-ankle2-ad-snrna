import datetime,json,subprocess,sys,shutil,hashlib
from pathlib import Path
B=Path(__file__).resolve().parent
def load(n):return json.loads((B/n).read_text(encoding='utf-8-sig'))
def dump(n,x):(B/n).write_text(json.dumps(x,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
cmds=[]
def run(n,args):
    with (B/(n+'.stdout.txt')).open('wb') as o,(B/(n+'.stderr.txt')).open('wb') as e:
        cp=subprocess.run(args,stdout=o,stderr=e,cwd=B)
    cmds.append(dict(command=args,exit_code=cp.returncode,stdout=n+'.stdout.txt',stderr=n+'.stderr.txt',observed_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
    dump('execution_ledger.json',cmds)
    print(n,cp.returncode,flush=True)
    if cp.returncode: raise SystemExit(cp.returncode)
def archive():
    files=sorted(p for p in B.rglob('*') if p.is_file() and p.name!='artifact_sha256.json' and p.suffix not in {'.part','.verified-partial','.tmp'} and '__pycache__' not in p.parts and not p.name.startswith(('pipeline_launcher','supervisor_')))
    m=[dict(relative_path=p.relative_to(B).as_posix(),bytes=p.stat().st_size,sha256=digest(p)) for p in files]
    dump('artifact_sha256.json',dict(root=str(B),sha256_excludes=['artifact_sha256.json itself','temporary partial pages and __pycache__','outer launcher logs'],artifacts=m))
    check=load('artifact_sha256.json')
    assert len(check['artifacts'])==len(m) and all((B/x['relative_path']).stat().st_size==x['bytes'] for x in check['artifacts'])
    for n in ['PLAN.md','REPORT.md','SELF_CHECK.json','checkpoint.json','coverage_audit.json','psychad_cross_disease_counts.csv','rexach2024_in_counts.csv','tauopathy_cross_disease_forest.png','tauopathy_cross_disease_forest.pdf']:
        mm=next(x for x in check['artifacts'] if x['relative_path']==n)
        assert digest(B/n)==mm['sha256']
    print('archive:',len(m),'files committed to SHA256',flush=True)
if __name__=='__main__':
    for n in ['psychad_extraction_receipt.json','rexach_extraction_receipt.json']:
        if load(n)['state']!='PASS':raise RuntimeError('extraction incomplete: '+n)
    run('coverage_stage',[sys.executable,'-B','coverage.py'])
    assert load('coverage_audit.json')['state']=='PASS_audit_gate_applied'
    run('models_stage',[sys.executable,'-B','-u','models.py'])
    r=shutil.which('Rscript')
    if not r:raise RuntimeError('R available at planning precheck but not in runtime')
    run('R_recheck',[r,'independent_core.R','.'])
    run('forest_stage',[sys.executable,'-B','forest.py'])
    run('publication_stage',[sys.executable,'-B','-u','publish.py'])
    archive()

