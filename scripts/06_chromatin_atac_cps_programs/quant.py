from fetch import *
import json,re
def readrange(z,start,size):
 acc=z['accession'];url=z['cloud_metadata']['url']
 name=acc+'_'+str(start)+'_'+str(size)+'.tsv.part'
 path=Path('raw')/name
 if path.exists():return path.read_bytes()
 rows=list(csv.DictReader(man.open()))
 assert sum(int(x['bytes']) for x in rows)+size<49000000
 status='ERROR';data=b'';detail=f'Range: bytes={start}-{start+size-1}';redirect=''
 try:
  with requests.get(url,stream=True,timeout=(9,18),allow_redirects=False,headers={'Range':detail[7:],'Accept-Encoding':'identity'}) as r:
   status=r.status_code
   detail+='; '+str(r.headers.get('Content-Range'))+'; '+str(r.headers.get('ETag'))
   if status==206 and r.headers['Content-Range']==f"bytes {start}-{start+size-1}/{z['file_size']}" and r.headers['ETag'].strip('"')==z['md5sum']:
    while len(data)<size:
     part=r.raw.read(min(size-len(data),65536))
     if not part:break
     data+=part
   elif status>=400:data=r.raw.read(min(4096,size))
 except Exception as er:detail+=str(er)
 if data:path.write_bytes(data)
 row=dict(file=name,url=url,group='K562',status=status,bytes=len(data),sha256=hashlib.sha256(data).hexdigest() if data else '',detail=detail,redirect=redirect,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 with man.open('a',newline='',encoding='utf8') as f:csv.DictWriter(f,fieldnames=row).writerow(row)
 print(name,status,len(data),detail[:170],data[:75],data[-75:],flush=True)
 if status==206:return data
def run():
 for f in sorted(Path('raw').glob('ENCFF*.json')):
  z=json.loads(f.read_bytes())
  head=readrange(z,0,4096)
  if not head or not head.startswith(b'gene_id'):continue
  for gene in [b'ENSG00000176915',b'ENSG00000198026']:
   lo,hi=0,z['file_size']
   for j in range(10):
    size=min(320000,hi-lo);start=(lo+hi-size)//2
    part=readrange(z,start,size)
    if not part:break
    ids=re.findall(rb'\n(ENSG\d{11})\.',part)
    if gene in ids or not ids:break
    if gene<min(ids):hi=start+10000
    elif gene>max(ids):lo=start+size-10000
    else:break
if __name__=='__main__':run()
