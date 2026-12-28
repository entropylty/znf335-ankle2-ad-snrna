import os,sys,subprocess,shutil,json,hashlib
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
os.environ.update(LC_ALL="C",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1",PYTHONUTF8="1")
log=[]
for f in ['audit.py','models.py','resample.py','independent_verify.R','figure.py','report.py','self_check.py']:
 cmd=([shutil.which('Rscript'),'--vanilla'] if f.endswith('.R') else [sys.executable,'-B'])+[f]
 r=subprocess.run(cmd,capture_output=True,encoding='utf8')
 print(f,'exit=',r.returncode,r.stdout,r.stderr,flush=True)
 r.check_returncode()
 log.append({'command':cmd,'stdout':r.stdout,'stderr':r.stderr,'exit':r.returncode,'script_sha256':hashlib.sha256(Path(f).read_bytes()).hexdigest()})
 if f=='report.py':Path('execution.json').write_text(json.dumps(log,indent=2,ensure_ascii=False),encoding='utf8')