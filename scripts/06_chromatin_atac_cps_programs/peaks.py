import gzip,json,re,hashlib
from pathlib import Path
import numpy as np,pandas as pd
r=Path('raw');ref=Path('../../data/source/reference')
mm=Path('../AU0b_macs3_v2_20261124')
T={}
for build in ['hg19','hg38']:
 j=json.loads((r/(build+'.json')).read_bytes())
 [tx]=[z for z in j['ncbiRefSeq'] if z['name'].split('.')[0]=='NM_015114' and z['strand']=='-' and z['name2']=='ANKLE2']
 T[build]=int(tx['txEnd'])-1
blocks=[];active=False
for row in gzip.open(ref/'liftover/hg38ToHg19.over.chain.gz','rt'):
 v=row.split()
 if not v:continue
 if v[0]=='chain':
  active=v[2]==v[7]=='chr12' and v[4]==v[9]=='+'
  p,q=int(v[5]),int(v[10]);cid=v[-1]
 elif active:
  w=int(v[0])
  if q<=T['hg19']+5000 and q+w>T['hg19']-5000:blocks.append((p,q,w,cid))
  if len(v)>1:p+=w+int(v[1]);q+=w+int(v[2])
def lift(a,b):
 hits=[(a+p-q,b+p-q,c) for p,q,w,c in blocks if q<=a and b<=q+w]
 assert len(hits)==1,(a,b,hits)
 return hits[0]
assert lift(T['hg19'],T['hg19']+1)[0]==T['hg38']
left,right=133337450,133339908
assert '133337450-133339908' in Path('../AU1_ANKLE2_peak_provenance_review_20261124.md').read_text(encoding='utf8')
C,D,chain=lift(left,right)
regs={'ANKLE2':('chr12',T['hg38']-1000,T['hg38']+1001),'local':('chr12',C,D),'negative':('chr12',T['hg38']+19000,T['hg38']+21001)}
soft=gzip.open(r/'GSE83116_family.soft.gz','rt').read()
assert 'R1092W' in soft and 'Jurkat' in soft
out=[]
for lab,pattern in [('WT','*WT*gz'),('bloto','*bloto*gz'),('ctrl','*ctrl*gz'),('HEK293_rep2','*OPM.bed.gz')]:
 f=next(r.glob(pattern));build='hg38' if lab.startswith('HEK') else 'hg19'
 if build=='hg19':
  s=soft.split('^SAMPLE = '+f.name.split('_')[0])[1].split('^')[0]
  assert 'Genome_build: hg19' in s and f.name in s
  if lab!='bloto':
   src=Path('../../data/source/human_ZNF335_ChIP_tracks')/f.name
   print(lab,'identical cached file',src.read_bytes()==f.read_bytes())
 t=T[build]
 lines=[x.strip().split('\t') for x in gzip.open(f,'rt') if x.strip() and not x.startswith(('browser','track'))]
 assert all(len(x)==10 for x in lines)
 p=pd.DataFrame(lines,columns='chr start end name score strand signal logp logq offset'.split())
 for k in ['start','end','signal','logq','offset']:p[k]=pd.to_numeric(p[k])
 p['summit']=p.start+p.offset
 p['rank']=p.signal.rank(ascending=False,method='min')
 h=p.loc[(p.chr=='chr12')&(p.start<t+1001)&(p.end>t-1000)].copy()
 h['distance']=h.summit-t
 h=h.loc[h.distance.abs().sort_values().index]
 base=dict(sample=lab,build=build,chrom='chr12',TSS1=t+1,file=f.name,n_total=len(p),n_promoter=len(h))
 if not len(h):out.append(base)
 for i,(_,v) in enumerate(h.iterrows()):
  a,b,c=lift(v.start,v.end) if build=='hg19' else (v.start,v.end,None)
  if lab=='WT':regs['WT_'+str(i+1)]=('chr12',a,b)
  out.append(dict(**base,representative=i==0,start0=v.start,end0=v.end,summit1=v.summit+1,distance=v.distance,transcription_distance=-v.distance,signal=v.signal,minus_log10_q_field=v.logq,q=10**(-v.logq) if build=='hg19' else None,rank=v['rank'],hg38start0=a,hg38end0=b,chain=c,local_overlap_bp=max(0,min(D,b)-max(C,a))))
d=pd.DataFrame(out);d.to_csv('module2_human_chip_ankle2.csv',index=False);print(d.drop(columns=['file']).to_string(index=False))
m9=[x.split('\t') for x in gzip.open(ref/'mm9/refGene.txt.gz','rt') if '\tAnkle2\t' in x]
assert {x[3] for x in m9}=={'+'} and {int(x[4]) for x in m9}=={110660022}
cons=pd.read_csv(mm/'macs3_consensus.tsv',sep='\t').query("genes=='Ankle2'").iloc[0]
assert (cons.left,cons.right)==(110659836,110660207)
pd.DataFrame([['ANKLE2','hg19','chr12','-',T['hg19']+1,left,right,'AU1 local candidate'],['ANKLE2','hg38','chr12','-',T['hg38']+1,C,D,'chain '+chain+' inverse contiguous block'],['Ankle2','mm9','chr5','+',110660023,cons.left,cons.right,cons.id]],columns='gene build chr strand TSS1 start0 end0 source'.split()).to_csv('module2_positions.csv',index=False)
gtf=ref/'hg38/gencode.v29.hg38.gtf.gz'
controls=[];N=regs['negative']
for line in gzip.open(gtf,'rt'):
 if not line.startswith(('chr12\t','chr2\t','chr10\t')):continue
 v=line.split('\t')
 if v[2] not in ['gene','transcript']:continue
 t=int(v[3])-1 if v[6]=='+' else int(v[4])-1
 if v[0]=='chr12' and t+1001>N[1] and t-1000<N[2]:controls.append(v[8][:75])
 if v[2]=='gene':
  for g in ['GAD1','GAD2']:
   if 'gene_name "'+g+'";' in v[8]:regs[g]=(v[0],t-1000,t+1001)
print(regs,controls[:5]);assert 'GAD1' in regs and 'GAD2' in regs
result=[]
for f in sorted(r.glob('Inh.*gz')):
 p=pd.read_csv(f,sep='\t',low_memory=False)
 assert (p.end-p.start+1==p.width).all()
 hits={}
 for gene,(chrom,a,b) in regs.items():
  h=p[(p.seqnames==chrom)&(p.start<=b)&(p.end>a)]
  hits[gene]=len(h)
  result.append(dict(subtype=f.name.split('.peak')[0],peaks=len(p),region=gene,build='hg38',chr=chrom,start0=a,end0=b,n=len(h),hits1=';'.join(f'{u.start}-{u.end}' for u in h.itertuples()),overlap_bp=sum(min(u.end,b)-max(u.start-1,a) for u in h.itertuples()),nearest=';'.join(h.nearestGene.astype(str)),replicability=';'.join(h.Reproducibility.astype(str)),negative_promoters=len(controls)))
 for row in result[-len(regs):]:
  row['QC']=bool((hits['GAD1'] or hits['GAD2']) and not hits['negative'] and not controls)
  row['joint']=row['QC'] and hits['ANKLE2']>0 and any(hits[k]>0 for k in hits if k.startswith('WT_'))
a=pd.DataFrame(result);a.to_csv('module4_adult_in_atac_promoter.csv',index=False);print(a.pivot(index='subtype',columns='region',values='n').to_string())
