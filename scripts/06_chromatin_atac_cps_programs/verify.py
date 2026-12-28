from pathlib import Path
import sys,hashlib,json,re,os
import pandas as pd,numpy as np
from PIL import Image
import pymupdf as fitz
read=pd.read_csv
def J(f):return json.loads(Path(f).read_bytes())
def save(f,d):Path(f).write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
checks={}
def check(k,x):checks[k]=bool(x)
summary=Path('../../research summary.md').resolve()
check('summary_read_only',sha(summary)=='59b16b64c0657d54ce9a1534c854de42a45dadb0849aef34cfbd2889e5a4a266')
check('plan',sha('PLAN.md')==Path('PLAN.sha256').read_text().split()[0]=='5a94626f3a458994a51440ddca1b3e90d9365fa1461d0cb3240ac9e2c0e7d824')
raw=Path('raw');man=read('download_manifest.csv',dtype={'status':str});m=man[man.bytes>0]
check('manifest_unique_coverage',m.file.is_unique and set(m.file)=={x.name for x in raw.iterdir()})
check('raw_rehash',all((raw/v.file).stat().st_size==v.bytes and sha(raw/v.file)==v.sha256 for v in m.itertuples()))
check('budget',m.bytes.sum()==19409626<50000000 and m[m.group=='ATAC'].bytes.sum()<20000000 and m[m.group=='HEK'].bytes.sum()<1000000)
check('forbidden_files',not man.url.str.contains(r'(?i)\.tar|\.rds|\.bw|bigwig|\.bam|fastq|PeakMatrix').any())
chunks=m[m.group=='K562']
check('range_response',len(chunks)==20 and chunks.status.eq('206').all() and all(g.detail.str.split('; ').str[-1].nunique()==1 for _,g in chunks.groupby('url')))
check('range_lengths',all(int(x.file.split('_')[-1].split('.')[0])==x.bytes and f"bytes {x.file.split('_')[2]}-{int(x.file.split('_')[2])+x.bytes-1}/" in x.detail for x in chunks.itertuples()))
access=man.assign(review=man.apply(lambda v:'CHALLENGE_NOT_USED' if v.file=='wt.html' else ('SAVED' if v.bytes else ('REDIRECT' if v.status=='307' else 'NO_BODY_OR_UNAVAILABLE')),axis=1))
access.to_csv('access_status.csv',index=False)
local=read('local_inputs.csv')
check('local_rehash',all(sha(x.path)==x.sha256 for x in local.itertuples()))
check('accepted_matrices',{'d2bc4b3a7690132e04003c98a9c31c6fbba13b0dab3c1f8d05aeb7167f86e7b0','03dc62f7092d99b0c43148ab88d0b11f59e21e7ad5c5cac3270208bd94ed02be'}<=set(local.sha256))
mm=Path('../AU0b_macs3_v2_20261124');ref=Path('../../data/source/reference')
extra=[mm/x for x in ['macs3_consensus.tsv','locus_macs3.tsv','ortholog_coverage.tsv']]+[ref/x for x in ['hg38/gencode.v29.hg38.gtf.gz','liftover/hg38ToHg19.over.chain.gz','mm9/refGene.txt.gz']]+[Path('../AU1_ANKLE2_peak_provenance_review_20261124.md')]
pd.DataFrame([dict(path=str(x.resolve()),sha256=sha(x)) for x in extra]).to_csv('additional_inputs.csv',index=False)
g=J('module1_mathys2023_gate.json')
check('public_gate',g['subjects']==427 and g['complete']=={'yes':237,'no':189} and g['gate']=='GO_COLAB_5GB' and g['overlap_table_49_cells_checked'])
p=read('module2_human_chip_ankle2.csv')
check('peak_counts',p.groupby('sample').n_promoter.first().to_dict()==dict(WT=2,bloto=0,ctrl=0,HEK293_rep2=4))
check('WT_position',p.iloc[0].distance==135 and p.iloc[0]['rank']==95 and p.iloc[0].hg38start0==132761722)
k=read('module3_human_perturbation_znf335_kd.csv')
check('paired_kd',len(k)==8 and k.groupby(['gene','group']).rep.nunique().eq(2).all() and all(x in (raw/'graveley2.html').read_text(encoding='utf8') for x in ['ENCSR650GNB','ENCSR516TLX','51.2,59.6']))
kp=J(raw/'kolf_panel.json')
check('KOLF_panel','ZNF335' not in kp['perts'] and {'ZNF335','ANKLE2'}<=set(kp['genes']))
catalog=[]
for name in ['kolf','replogle','replogle_zen']:
 for f in J(raw/(name+'.json'))['files']:
  catalog.append(dict(source=name,file=f.get('name',f.get('key')),bytes=f['size'],status='DEFERRED_LARGE_FILE' if f['size']>=10000000 else 'CATALOG_ONLY'))
pd.DataFrame(catalog).to_csv('module3_catalog.csv',index=False)
pd.DataFrame([['iPSC 2026','kolf_panel.json','LIGHT_QUERY_NO_ZNF335_PERT',kp['row_bytes'],'Panel index: ZNF335 feature only; row bytes per perturbation'],['Replogle K562 2022','replogle_query2.html','LIGHT_SUMMARY_PAIR_UNVERIFIED',(raw/'replogle_query2.html').stat().st_size,'Perturbation summary not validated pairwise response'],['Replogle K562 2022','replogle.json','DEFERRED_LARGE_FILE',374587922,'Normalized bulk GWPS'],['iPSC 2026','kolf.json','DEFERRED_LARGE_FILE',189393177972,'Pan Genome QC Filtered']],columns=['study','metadata','status','bytes','meaning']).to_csv('module3_perturbseq_access.csv',index=False)
a=read('module4_adult_in_atac_promoter.csv')
check('ATAC',len(read('module4_inventory.csv'))==24 and len(a)==28 and a.groupby('subtype').joint.first().sum()==3 and a.negative_promoters.max()==0)
c=read('module5_alignment.csv')
check('MTG_match',len(c)==84 and c.in_MTG83.sum()==83 and c[c.in_MTG83].CPS.notna().all() and c.iloc[:,0].is_unique)
d=read('module5_seaad_cps_results.csv')
check('primary_Holm2',len(d)==8 and not d.query("model=='QP'").support.any() and d.n.eq(83).all())
v=read('module6_coverage.csv')
genes=set(v.gene)|{'ZNF335','ANKLE2'}
orth=read(mm/'ortholog_coverage.tsv',sep='\t')
o=orth[orth.human_symbol.isin(v.loc[v.program=='E14_5','gene'])]
o.to_csv('module6_orthology.csv',index=False)
check('E14_5_1to1',len(o)==8 and o.mapping.eq('unique_high_confidence_1to1').all() and o.same_interval_and_gene.eq(1).all())
check('axis_excluded',not v.gene.isin(['ZNF335','ANKLE2']).any() and v[~v.available].gene.tolist()==['NUP62'])
b=read('module6_background.csv.gz');res=read('module6_programs.csv')
check('background_sizes',len(b)==8000 and b.groupby(['cohort','program']).size().eq(1000).all())
sizes=v[v.available].groupby(['cohort','program']).size().to_dict()
check('background_disjoint',all(len(g)==len(set(g))==sizes[(x.cohort,x.program)] and not set(g)&genes for x in b.itertuples() for g in [x.genes.split(';')]))
check('empirical_percentile',all(np.isclose(x.percentile,100*(b[(b.cohort==x.cohort)&(b.program==x.outcome)][x.model]<x.beta).mean()) for x in res.itertuples()))
cr=read('crosscheck_python_vs_R.csv');bg=read('crosscheck_background.csv')
check('R_numeric',len(cr)==28 and not cr.isna().any().any() and cr.max_abs_diff.max()<1e-10 and len(bg)==20 and bg.maxdiff.max()<1e-10)
check('foreground_replay',len(J('execution.json'))==6 and all(x['exit']==0 and not x['stderr'] for x in J('execution.json')))
with Image.open('light_recon_summary.png') as im:im.verify()
with fitz.open('light_recon_summary.pdf') as pdf:
 page=pdf[0];check('figure',len(pdf)==1 and Path('layout.txt').read_text()=='[]' and all(page.rect.contains(fitz.Rect(x[:4])) for x in page.get_text('words')))
check('report_links',all(Path(x).is_file() or x in ['SELF_CHECK.json','artifact_sha256.json'] for x in re.findall(r'\]\((?!https:)([^)]+)\)',Path('REPORT.md').read_text(encoding='utf8'))))
state='PASS' if all(checks.values()) else 'FAIL'
result=dict(status=state,checks=checks,download_bytes=int(m.bytes.sum()),saved_files=len(m),max_abs_diff=cr.max_abs_diff.max(),max_background_diff=bg.maxdiff.max(),attempts=len(man),note='Final offline replay; see RUN_NOTES.md for corrected preliminary errors. PASS denotes execution, not biological support.')
save('SELF_CHECK.json',result)
save('checkpoint.json',dict(date='2026-12-15',state=state,ACTIVE_OBJECT=str(Path.cwd()),canonical_summary=dict(path=str(summary),sha256=sha(summary),modified=False,action='User review before manual update of research summary.md'),LAST_CONFIRMED_RESULT=result,plan_sha256=sha('PLAN.md'),NEXT_EXECUTABLE_ACTION='Review only. New authorization before Mathys IN RDS; defer Xiong until donor/phenotype mapping.',INPUT_PATHS=['local_inputs.csv','additional_inputs.csv','download_manifest.csv'],report='REPORT.md'))
hashes={f.as_posix():sha(f) for f in sorted(Path('.').rglob('*')) if f.is_file() and f.name!='artifact_sha256.json'}
save('artifact_sha256.json',hashes)
print(state,len(checks),[k for k,v in checks.items() if not v],len(hashes),all(sha(k)==v for k,v in J('artifact_sha256.json').items()))
