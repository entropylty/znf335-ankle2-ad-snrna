"""Independently reopen v2 artifacts, source tree, all call logs, and focal results."""
import csv
import hashlib
import json
from pathlib import Path
import re
import tarfile

D=Path(__file__).resolve().parent
V1=D.parent/'AU0b_mouse_chip_v1_20261124'

def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def js(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def main():
    review=js(D/'review.json')
    for name,h in review['artifact_sha256'].items():
        assert sha(D/name)==h,name
    with tarfile.open(D/'tools/macs3-3.0.4.tar.gz','r:gz') as archive:
        different=[]
        for member in archive.getmembers():
            if not member.isfile() or not member.name.startswith('macs3-3.0.4/MACS3/') or Path(member.name).suffix not in {'.py','.pyx','.pxd','.c','.h'}:
                continue
            base=archive.extractfile(member).read()
            if base!=(D/'tools'/member.name).read_bytes():
                different.append(member.name)
    assert different==['macs3-3.0.4/MACS3/Signal/CallPeakUnit.py']
    port=(D/'MACS3_windows_lp64.diff').read_text(encoding='utf-8').splitlines()
    for v in ('l','N','k'):
        assert port.count(f'-        {v}: cython.long')==port.count(f'+        {v}: cython.longlong')==2
    assert sum(x.startswith('+') for x in port)==7 and sum(x.startswith('-') for x in port)==7
    n_by={}
    peaks={}
    for spec in review['calls']:
        ip=spec['ip']
        items={}
        for l in (D/ip/(ip+'_peaks.narrowPeak')).read_text(encoding='utf-8').splitlines():
            if l.strip() and not l.startswith(('track ','#')):
                c,x,y,p,*z=l.split('\t')
                assert p not in items
                items[p]=(c,int(x),int(y),float(z[-2]))
        peaks[ip]=items
        final=spec['processes'][-1]
        cmd=final['command']
        assert final['exit']==0 and cmd[cmd.index('-q')+1]=='0.01'
        log=Path(final['log']).read_text(encoding='utf-8')
        expected=[js(D/'work'/Path(cmd[cmd.index(c)+1]).with_suffix('.json').name)['bed_rows'] for c in ('-t','-c')]
        counts=[int(re.search(r'total tags in '+k+r': (\d+)',log)[1]) for k in ('treatment','control')]
        assert counts==expected,(ip,counts,expected)
        assert 'Done!' in log and all(x[3]>=2 for x in items.values())
        n_by[ip]=dict(peaks=len(items),treatment_tags=counts[0],input_tags=counts[1])
    dual=table(D/'macs3_consensus.tsv')
    for t in dual:
        c,x,y=t['chrom'],int(t['left']),int(t['right'])
        a,b=peaks['797A'][t['a']],peaks['798A'][t['b']]
        assert c==a[0]==b[0] and x==max(a[1],b[1]) and y==min(a[2],b[2]) and y>x
        for p in (a,b):
            assert 2*(y-x)>=p[2]-p[1]
    scopes={'Ankle2_v1_core':('chr5',110659875,110660125),'Rest_RefSeq_promoter':('chr5',77692518,77696519)}
    dt={t['id']:(t['chrom'],int(t['left']),int(t['right']),None) for t in dual}
    anchors={}
    for g,(chrom,lo,hi) in scopes.items():
        anchors[g]={name:[k for k,(c,x,y,_) in track.items() if c==chrom and x<hi and y>lo]
            for name,track in {**peaks,'dual':dt}.items()}
        assert all(sorted(v)==sorted(review['loci'][g][name]) for name,v in anchors[g].items())
    old=table(V1/'tier1_consensus_promoter_peaks.tsv')
    old_kept=[]
    for r in old:
        x,y=int(r['start']),int(r['end'])
        if any(t['chrom']==r['chrom'] and int(t['left'])<y and int(t['right'])>x and t['genes']==r['gene'] for t in dual):
            old_kept.append(r['gene'])
    assert len(old_kept)==review['v1_tier1_same_gene_and_peak']
    qc=dict(status='PASS',reopened_hashed_files=len(review['artifact_sha256']),call_counts=n_by,
            both_loci=anchors,retained_v1_gene_names=sorted(old_kept),
            only_upstream_code_change=different[0],observed_bed_counts_confirmed=True)
    (D/'independent_review.json').write_text(json.dumps(qc,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(qc,indent=2))

if __name__=='__main__':
    main()
