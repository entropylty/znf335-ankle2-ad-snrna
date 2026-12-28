"""Eligibility only: no sample contrast, program score or association testing."""
from collections import defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path

B=Path(__file__).resolve().parent
ROOT=B.parents[1]
V1=B.parent/'AU0b_mouse_chip_v1_20261124'
ORTHO=ROOT/'data/source/reference/mouse_human_orthologues_Ensembl.tsv'
SEA=ROOT/'results/AD_link_followup_v1/MTG_L5IT_counts.tsv.gz'
HVS=ROOT/'results/HVS_L5IT_validation/primary58_counts.tsv.gz'

def tsv(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def counts(path, wanted):
    out=defaultdict(list)
    with gzip.open(path,'rt',encoding='utf-8',newline='') as f:
        r=csv.reader(f,delimiter='\t')
        head=next(r)
        donors=len(head)-1
        assert len(set(head[1:]))==donors
        for x in r:
            key=x[0].split('.')[0] if x[0].startswith('ENSG') else x[0]
            if key in wanted:
                assert len(x)==len(head)
                obs=list(map(int,x[1:]))
                assert all(y>=0 for y in obs)
                out[key].append(sum(y>0 for y in obs))
    return donors,out

def main():
    # Prespecified: exact mouse symbol, one high-confidence 1:1 old-to-current
    # Ensembl pair in the local export, unique matrix row, >0 counts per donor.
    # >=50% positive donors in both matrices is descriptive, not an AU1b gate.
    v1={r['gene'] for r in tsv(V1/'tier1_target_genes.tsv')}
    v2={r['gene'] for r in tsv(B/'macs3_tier1.tsv')}
    stable={r['gene'] for r in tsv(B/'v1_tier1_retention.tsv') if r['same_interval_and_gene']=='1'}
    targets=v1|v2
    mr=defaultdict(set)
    for r in tsv(ORTHO):
        g=r['Gene name']
        if g in targets:
            mr[g].add(tuple(r[k] for k in
              ('Gene stable ID','Human gene stable ID','Human gene name','Human homology type','Human orthology confidence [0 low, 1 high]')))
    pairs={}
    for g in targets:
        a=mr[g]
        credible=[(m,h,s) for m,h,s,t,c in a if t=='ortholog_one2one' and c=='1' and h.startswith('ENSG')]
        if len(credible)==1 and len({x[0] for x in a})==1 and len({x[1] for x in a if x[1]})==1:
            pairs[g]=credible[0]
    n_sea, sea=counts(SEA,{x[1] for x in pairs.values()})
    n_hvs, hvs=counts(HVS,{x[2] for x in pairs.values() if x[2]})
    assert (n_sea,n_hvs)==(83,58)
    results={}
    path=B/'ortholog_coverage.tsv'
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(('mouse_gene','v1','macs3_tier1','same_interval_and_gene','mapping','mouse_ensembl','human_ensembl','human_symbol',
                    'sea_matrix_rows','sea_positive_donors','sea_donors','hvs_matrix_rows','hvs_positive_donors','hvs_donors','detectability_at_least_half_both'))
        for g in sorted(targets):
            m,h,s=pairs.get(g,('','',''))
            a, b=sea[h],hvs[s]
            an=a[0] if len(a)==1 else None
            bn=b[0] if len(b)==1 else None
            flag=(an is not None and bn is not None and 2*an>=n_sea and 2*bn>=n_hvs)
            results[g]=(bool(m),an is not None,bn is not None,flag)
            w.writerow((g,int(g in v1),int(g in v2),int(g in stable),
                      'unique_high_confidence_1to1' if m else ('ambiguous_or_unqualified' if mr[g] else 'symbol_not_in_export'),
                      m,h,s,len(a),an,n_sea,len(b),bn,n_hvs,int(flag)))
    verification=tsv(path)
    assert len(verification)==len(targets)==len({r['mouse_gene'] for r in verification})
    assert sum(int(r['same_interval_and_gene']) for r in verification)==len(stable)
    def sha(p):
        with p.open('rb') as f:
            return hashlib.file_digest(f,'sha256').hexdigest()
    stat={}
    for k, genes in [('v1',v1),('macs3',v2),('same_interval_and_gene',stable)]:
        z=[results[g] for g in genes]
        stat[k]=dict(n=len(z),high_confidence_1to1=sum(r[0] for r in z),
                     unique_matrix_row_both=sum(r[1] and r[2] for r in z),both_at_least_half=sum(r[3] for r in z))
    note=dict(status='PASS',stat=stat,inputs={p.relative_to(ROOT).as_posix():sha(p) for p in (ORTHO,SEA,HVS)},
        sha256=sha(path),caveat='Local Ensembl export has no release in header. Only exact mouse symbols, no alias fill. SEA-AD by Ensembl ID; HVS by unique current human symbol. Donor detection, not AD testing.')
    (B/'ortholog_coverage_review.json').write_text(json.dumps(note,indent=2)+'\n')
    print(json.dumps(note,indent=2),flush=True)

if __name__=='__main__':
    main()
