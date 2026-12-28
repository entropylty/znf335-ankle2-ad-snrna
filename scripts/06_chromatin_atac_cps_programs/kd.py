import pandas as pd,json,numpy as np,re
from pathlib import Path
raw=Path('raw')
rows=[]
for f in raw.glob('ENCFF*.json'):
 z=json.loads(f.read_bytes());acc=z['accession'];exp=z['dataset'].split('/')[2]
 assert 'K562' in str(z['biosample_ontology']) and z['status']=='released' and z['genome_annotation']=='V29' and z['output_type']=='gene quantifications'
 assert exp in ['ENCSR650GNB','ENCSR516TLX']
 kd=exp=='ENCSR650GNB'
 assert ('ZNF335' in z['simple_biosample_summary'])==kd
 header=next(raw.glob(acc+'*_0_4096.tsv.part')).read_text().splitlines()[0].split('\t')
 for g,gid in [('ZNF335','ENSG00000198026'),('ANKLE2','ENSG00000176915')]:
  hits=[(p.name,line.split('\t')) for p in raw.glob(acc+'*.tsv.part') for line in p.read_text().splitlines()[1:-1] if line.startswith(gid+'.')]
  assert len(hits)==1 and len(hits[0][1])==len(header)
  path,cols=hits[0];v=dict(zip(header,cols))
  rows.append(dict(gene=g,id=v['gene_id'],group='KD' if kd else 'Control',rep=z['biological_replicates'][0],experiment=exp,file=acc,part=path,**{k:float(v[k]) for k in ['TPM','FPKM','expected_count']}))
d=pd.DataFrame(rows).sort_values(['gene','group','rep'])
assert d.shape[0]==8 and not d.duplicated(['gene','group','rep']).any()
u=d.groupby(['gene','group']).TPM.mean().unstack()
fc=np.log2((u.KD+.1)/(u.Control+.1))
d['log2FC_TPM']=d.gene.map(fc)
d['direction']=np.where(d.log2FC_TPM<0,'down','not down')
d.to_csv('module3_human_perturbation_znf335_kd.csv',index=False)
print(d.drop(columns=['id','part']).to_string(index=False))
