from pathlib import Path
import datetime,hashlib,json,re,shutil,sys,subprocess
from zoneinfo import ZoneInfo
import pandas as pd, numpy as np, psutil
from PIL import Image
from pypdf import PdfReader

B=Path(__file__).resolve().parent; O=B/'rexach_acceptance_20261211'; A=B/'psychad_transport_v2'; root=B.parents[1]
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def w(p,obj):p.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False,default=lambda x:x.item())+'\n',encoding='utf8')
q=j(B/'plan_freeze_receipt.json'); ex=j(B/'rexach_extraction_receipt.json'); gc=j(O/'rexach2024_coverage_audit.json'); rv=j(O/'rexach2024_R_validation.json')
verify={}
verify['frozen_plan']=digest(B/'PLAN.md')==q['plan_sha256'] and (B/'PLAN.md').stat().st_size==q['bytes']
verify['historical_plan_references']={z['path']:digest(root/z['path'])==z['sha256'] for z in q['references']}
verify['canonical_untouched']=digest(root/'research summary.md')=='66cdfbe832f712d6b5d1454d3b9560fa3509a529ccd0b9cd557a1689856459b0'
verify['frozen_source_counts']={n:digest(B/n)==x for n,x in ex['outputs'].items()}
verify['archived_prior_report']=digest(O/'REPORT_pre_acceptance.md')=='d05463f0e3d6af3edb2a27615b7187f4dc33e2704b6daf4a9e3887b120801f6c'
verify['coverage']=gc['per_library_aggregation_match'] and len(gc['groups']['rexach'])==12 and [k for k,v in gc['groups']['rexach'].items() if not v['released']]==['V1/AD'] and gc['groups']['rexach']['V1/Control']['double_zero']==1
verify['R']=rv['status']=='PASS' and rv['n_slots']==130 and rv['n_estimable']==88 and rv['max_abs_all']<=1e-7
with Image.open(B/'rexach2024_tauopathy_forest.png') as im:verify['png']=im.format=='PNG' and im.width>2000 and im.height>1000; im.verify()
pdf=PdfReader(B/'rexach2024_tauopathy_forest.pdf'); verify['pdf']=len(pdf.pages)==1 and all(q in pdf.pages[0].extract_text() for q in ('Rexach','ANKLE2','INS','donor'))
r=pd.read_csv(O/'rexach2024_all_models.csv'); ins=r[r.model.eq('primary')]
verify['family_slots']=ins.p_holm6.notna().sum()==6 and ins.p_holm2.notna().sum()==6 and ins.p_holm4.notna().sum()==4
verify['positive_primary_rows']=set(map(tuple,ins[ins.p_holm6.lt(.05)][['gene','numerator']].to_numpy()))=={('ANKLE2','AD'),('ANKLE2','PiD-bvFTD')}
verify['joint_gate']=r[r.model.eq('donor_clustered_CR1')].estimate.notna().sum()==16 and set(r[r.model.eq('donor_clustered_CR1')].n_model.dropna())=={73}
probe_exit={n:int((A/(n+'_probe.exit.txt')).read_text().strip()) for n in ('census','h5ad')}
verify['bounded_probes']=probe_exit=={'census':124,'h5ad':124}
verify['h5ad_206']='"status": 206' in (A/'h5ad_probe.stdout.txt').read_text('utf-16')
verify['no_long_extraction_outputs']=not any(A.rglob('psychad_extraction_receipt.json'))
roles=[B/'census_https_bridge_v2.py',B/'extract_psychad_v2.py',A/'psychad_transport_v2.patch',A/'VERIFICATION.txt',A/'ROLLBACK.sh']
verify['roles_reopened']={str(p):bool(p.read_bytes()) for p in roles}
v=(A/'VERIFICATION.txt').read_text('utf8')
verify['fixture_and_rollback']=v.count('upstream_requests=2; cache_hits=0')==2 and v.count('upstream_requests=1; cache_hits=1')==1 and 'REAPPLY' in v and 'AssertionError' not in v and 'RuntimeError' not in v
for original,new in [('census_https_bridge.py','census_https_bridge_v2.py'),('extract_psychad.py','extract_psychad_v2.py')]:
    verify['baseline_'+original]=digest(A/'baseline'/original)==digest(B/original) and digest(A/'rollback_trial_v3'/original)==digest(B/new)
for p in [*B.glob('*_v2.py'),*B.glob('*_20261211.py'),A/'verify_transport.py',A/'bridge_fixture.py']:
    compile(p.read_bytes(),str(p),'exec')
report=(B/'REPORT.md').read_text('utf8'); targets=re.findall(r'\]\(([^)]+)\)',report)
# The report links to the checkpoint that this script writes below.
verify['other_report_links']={x:(B/x).is_file() for x in targets if not x.endswith('checkpoint_20261211_acceptance.json')}
names={'resume_supervisor.py','extract_psychad.py','extract_psychad_v2.py','extract_psychad_h5ad_v2.py','census_https_bridge.py','census_https_bridge_v2.py'}
processes=[]; read_denied=[]
for p in psutil.process_iter(['name','cmdline']):
    if 'python' not in (p.info['name'] or '').lower():continue
    a=p.info['cmdline'];
    if a is None:read_denied.append(p.pid);continue
    hits=sorted(set(Path(k).name.lower() for k in a[1:])&names)
    if hits:processes.append(dict(pid=p.pid,scripts=hits))
known={p:psutil.pid_exists(p) for p in [15176,51472,51896,12100,15296]}
verify['no_matching_A_workers']=not processes and not any(known.values()) and not read_denied
assert all(all(bool(x) for x in v.values()) if isinstance(v,dict) else bool(v) for v in verify.values()),verify
now=datetime.datetime.now(ZoneInfo('Asia/Shanghai')).isoformat()
checkpoint=dict(status='B_completed_A_paused',local_time=now,timezone='Asia/Shanghai',active_object=str(B),frozen_plan_sha256=q['plan_sha256'],
        completed=dict(rexach_eligible_records=98,rexach_units=39,model_slots=130,estimable=88,R_status='PASS',R_max_abs=rv['max_abs_all'],figures=['rexach2024_tauopathy_forest.png','rexach2024_tauopathy_forest.pdf']),
        pending=dict(psychad='PAUSED, no newly extracted counts',probes_exit=probe_exit,known_old_pids_present=known,matched_workers=processes),
        next_executable_action='Remain paused. Only after explicit authorization: benchmark pinned H5AD layout and projected cache transfer against one small sequential Census batch; enforce the frozen H5AD reference zero-difference gate before reuse.',
        canonical_summary=dict(path=str(root/'research summary.md'),modified=False,sha256=digest(root/'research summary.md'),note='Explicit user instruction supersedes routine project log update for this turn; do not modify it.'),
        report=str(B/'REPORT.md'))
cp=O/'checkpoint_20261211_acceptance.json';w(cp,checkpoint)
verify['all_report_links']=all((B/x).is_file() for x in targets)
assert j(cp)==json.loads(json.dumps(checkpoint)) and verify['all_report_links']
sc=O/'SELF_CHECK_20261211_acceptance.json';w(sc,dict(state='PASS',local_time=now,checks=verify))
files=[*O.glob('*'),*roles,B/'REPORT.md',B/'PLAN.md',B/'plan_freeze_receipt.json',B/'PSYCHAD_TRANSPORT_DIAGNOSIS_20261211.md',
       B/'rexach2024_tauopathy_forest.png',B/'rexach2024_tauopathy_forest.pdf',B/'rexach_extraction_receipt.json',B/'rexach2024_in_counts.csv',B/'rexach2024_in_nuclei.csv.gz',
       B/'extract_psychad_h5ad_v2.py',B/'rexach_independent_20261211.R',*B.glob('*_20261211.py'),A/'verify_transport.py',A/'bridge_fixture.py',*A.glob('*_probe.*.txt'),*list((A/'baseline').glob('*.py'))]
manifest=O/'artifact_sha256_20261211_acceptance.json'
rows=[dict(path=str(p),relative_path=p.relative_to(B).as_posix(),bytes=p.stat().st_size,sha256=digest(p)) for p in sorted(set(files)) if p!=manifest and p.is_file()]
w(manifest,dict(root=str(B),local_time=now,artifacts=rows)); copy=j(manifest)['artifacts']; assert copy==rows and all(Path(z['path']).stat().st_size==z['bytes'] and digest(Path(z['path']))==z['sha256'] for z in copy)
print('PASS:',len(verify),'check families;',len(copy),'reopened files with SHA256; process matches:',processes)
print(cp);print(sc);print(manifest)
