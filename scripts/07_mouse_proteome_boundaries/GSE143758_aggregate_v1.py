import csv, gzip, hashlib
from collections import Counter
from pathlib import Path
import numpy as np
from openpyxl import load_workbook
out=Path('results/mouse_three_20261119')
matrix=next(Path('data/source/GSE143758').glob('*7m*counts*'))
supp=next(out.glob('GSE143758_NIHMS*.xlsx'))
assert hashlib.sha256(supp.read_bytes()).hexdigest()=='319d2cb9c504350f82c229b971706f3d083dbab47897be5397b8670172ee5c67'
wb=load_workbook(supp,read_only=True,data_only=True)
rows=wb['Supplementary Table 1'].iter_rows(min_row=8,max_row=45,max_col=15,values_only=True)
by_sample={}
for r in rows:
    if r[10] is not True or r[3]!=7 or r[5]!='male' or r[6]!='Hip.':
        continue
    assert r[0]==r[2] and r[1] not in by_sample and r[4] in {'WT','5xFAD'}
    by_sample[r[1]]=(r[0],r[4],r[9],r[7])
wb.close()
assert len(by_sample)==10,by_sample
mice={}
for mouse, group, batch, lysis in by_sample.values():
    md=(group,batch,lysis)
    if mouse in mice: assert mice[mouse]==md
    mice[mouse]=md
mouse_ids=sorted(mice)
assert Counter((g,b) for g,b,l in mice.values())=={('WT',1):2,('WT',2):2,('5xFAD',1):2,('5xFAD',2):2}
ix={m:i for i,m in enumerate(mouse_ids)}
colnames=[f'M{m}' for m in mouse_ids]
with gzip.open(matrix,'rb') as inp:
    lib=[b.decode().strip('"').rsplit('_',1)[0] for b in inp.readline().rstrip().split(b'\t')]
    lc=Counter(lib)
    sm=lambda l:l.split('_',1)[1]
    assert set(map(sm,lc))==set(by_sample)
    mouse_key=np.fromiter((ix[by_sample[sm(l)][0]] for l in lib),dtype=np.int64)
    ix_cols=[np.flatnonzero(mouse_key==i) for i in range(len(mice))]
    assert sorted(len(c) for c in ix_cols)==sorted(Counter(mouse_key).values())
    paths=out/'GSE143758_all_nuclei_mouse_counts_v1.csv'
    with paths.open('x',encoding='utf8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['gene',*colnames])
        seen=set()
        for line in inp:
            g,b=line.split(b'\t',1)
            g=g.strip(b'"').decode()
            assert g not in seen
            seen.add(g)
            x=np.fromstring(b,dtype=np.int64,sep='\t')
            assert len(x)==len(lib) and x.min()>=0,(g,len(x))
            res=[int(x[c].sum()) for c in ix_cols]
            assert sum(res)==int(x.sum())
            w.writerow([g,*res])
assert len(seen)==18438
with (out/'GSE143758_all_nuclei_mouse_design_v1.csv').open('x',encoding='utf8',newline='') as f:
    w=csv.writer(f)
    w.writerow(['mouse','genotype','batch','lysis','nuclei','libraries'])
    for i,m in enumerate(mouse_ids):
        w.writerow([colnames[i],*mice[m],len(ix_cols[i]),';'.join(sorted(l for l in lc if by_sample[sm(l)][0]==m))])
with paths.open(encoding='utf8') as f:
    assert next(csv.reader(f))==['gene',*colnames]
print(f'{len(seen)} genes; {len(lib)} nuclei; {len(lc)} libraries; {len(mice)} mice')
