import os,sys,json,time,subprocess
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(Path.cwd()/'mpl'),TMP=str(Path.cwd()),TEMP=str(Path.cwd()),LC_ALL='Chinese_China.utf8',LANG='en')
runs=[]
for script in ['gate.py','models.py','independent_verify.R','figure.py','audit.py','report.py']:
 cmd=['Rscript','--vanilla',script] if script.endswith('.R') else ['python',script]
 start=time.perf_counter()
 result=subprocess.run(cmd,capture_output=True,encoding='utf8',errors='replace')
 runs.append(dict(command=' '.join(cmd),exit_code=result.returncode,seconds=time.perf_counter()-start,stdout=result.stdout.splitlines(),stderr=result.stderr.splitlines()))
 print(script,result.returncode,flush=True)
 if result.returncode:
  print(result.stdout,result.stderr);sys.exit(result.returncode)
Path('foreground.json').write_text(json.dumps(runs,ensure_ascii=False,indent=2),encoding='utf8')
sys.exit(subprocess.run(['python','seal.py']).returncode)
