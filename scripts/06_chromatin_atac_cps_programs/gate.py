import pandas as pd,numpy as np,json
from pathlib import Path
r=Path('raw')
d=pd.read_csv(r/'individual_metadata_deidentified.tsv',sep='\t',index_col=0)
b=pd.read_csv(r/'batch.tsv',sep='\t')
a=pd.read_csv(r/'Study_Participant_Overlap_deidentified.csv',index_col=0)
t=pd.read_csv(r/'Study_Participant_Overlap_table.csv',index_col=0)
sub=pd.read_excel(next(r.glob('*xlsx')))
types=pd.read_csv(r/'Cell_types.csv')
assert set(d.index)==set(b.subject.dropna())==set(a.index) and d.index.nunique()==len(d)==427
assert ((a.notna().astype(int).T@a.notna().astype(int))==t).all().all()
assert all((a[x].dropna()==a[x].dropna().index).all() for x in a.columns)
diag='Pathologic_diagnosis_of_AD'
rows=[]
for name,col in list(a.items())+[('Xiong_Cell_2023',None)]:
 s=d.loc[col.dropna().index] if col is not None else None
 rows.append([name,len(s) if s is not None else 92,'paired_ID' if s is not None else 'STAR Methods Human subjects: 92 of 427; no ID map',sum(s[diag]=='yes') if s is not None else None,sum(s[diag]=='no') if s is not None else None])
pd.DataFrame(rows,columns=['study','overlap','basis','AD','nonAD']).to_csv('module1_overlap.csv',index=False)
complete=d.dropna(subset=[diag,'msex','age_death','pmi'])
am=d[diag].value_counts().to_dict();ac=complete[diag].value_counts().to_dict()
pd.DataFrame([[diag,am['yes'],am['no'],ac['yes'],ac['no'],'PASS']]+[[x,None,None,None,None,'UNAVAILABLE'] for x in ['niareagansc','ceradsc','braaksc','AD_diagnosis','cogdx']],columns=['field','AD','comparator','AD_complete','comparator_complete','status']).to_csv('module1_definitions.csv',index=False)
flags={'subjects':len(d),'pathology_counts':am,'complete':ac,'age_bins':d.age_death.value_counts().to_dict(),'missing':d.isna().sum().to_dict(),'sex':'msex','RIN':'UNAVAILABLE','batches':int(b.batch.nunique()),'runs':len(b),'unlinked_runs':int(b.subject.isna().sum()),'multi_batch_subjects':int((b.groupby('subject').batch.nunique()>1).sum()),'IN_types':int(sum(types.major_cell_type=='Inh')),'IN_subclasses':sub.subclass.value_counts().to_dict(),'link':'mportal.html: object@meta.data subject; actual RDS coverage pending','overlap_table_49_cells_checked':True,'Xiong':'92 nested; paper count only, https://pmc.ncbi.nlm.nih.gov/articles/PMC10782612/','gate':'GO_COLAB_5GB' if min(ac.values())>=30 and 'subject' in (r/'mportal.html').read_text(encoding='utf8') else 'NO_GO','DUC':'full metadata, exact crosswalk and extended phenotypes; no clinical-control claim'}
Path('module1_mathys2023_gate.json').write_text(json.dumps(flags,indent=2))
print(flags)
