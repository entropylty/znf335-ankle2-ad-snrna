"""End-to-end MACS3 callpeak fixture, frozen production calls, and transparent comparison."""
import argparse
from bisect import bisect_left
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys

B=Path(__file__).resolve().parent
W=B/'work'
V1=B.parent/'AU0b_mouse_chip_v1_20261124'
ROOT=B.parents[1]
REL=B.relative_to(ROOT).as_posix()
UP=B/'tools/macs3-3.0.4'
AB={'797A':'SRR494104','798A':'SRR494105'}
PLACES={'Ankle2_v1_core':('chr5',110659875,110660125),'Rest_RefSeq_promoter':('chr5',77692518,77696519)}

def checksum(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def load(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def dump(p,value):
    t=p.with_suffix('.tmp')
    t.write_text(json.dumps(value,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    t.replace(p)

def checkpoint(state,**fields):
    dump(B/'checkpoint.json',dict(state=state,host_time=datetime.now().astimezone().isoformat(),
      client_date='2026-11-24',canonical_summary=str(ROOT/'research summary.md'),
      parent=str(V1/'checkpoint.json'),plan=str(B/'FROZEN_PLAN.md'),
      acceptance='real whole-genome MACS3 results and comparison review PASS',**fields))

def tables(path):
    with path.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def tsv(path, header, data):
    with path.open('w',encoding='utf-8',newline='') as f:
        s=csv.writer(f,delimiter='\t',lineterminator='\n')
        s.writerow(header)
        s.writerows(data)

def tool_run(args,log):
    env=os.environ.copy()
    env['PYTHONPATH']=os.pathsep.join(str(x) for x in
                    (UP,B/'compat',B/'tools/cykhash-2.0.1/src',B/'tools/build_deps'))
    env['PYTHONUTF8']='1'
    env['PYTHONIOENCODING']='utf-8'
    cmd=[sys.executable,str(UP/'bin/macs3'),*map(str,args)]
    with log.open('wb') as f:
        run=subprocess.run(cmd,cwd=W,env=env,stdout=f,stderr=subprocess.STDOUT)
    return run.returncode,cmd

def narrow(path):
    out=[]
    with path.open(encoding='utf-8') as f:
        for l in f:
            if not l.strip() or l.startswith(('track ','#')):
                continue
            c,l0,r0,k,s,d,fold,logp,logq,ofs=l.rstrip('\n').split('\t')
            out.append(dict(chrom=c,left=int(l0),right=int(r0),id=k,fold=float(fold),
                            neglogq=float(logq),summit=int(l0)+int(ofs)))
    return out

def smoke(wide=False):
    f=W/('fixture_lp64' if wide else 'fixture')
    f.mkdir(exist_ok=True)
    rng=random.Random(48203)
    bg=[(rng.randrange(500,49500),rng.choice(('-', '+'))) for _ in range(1800)]
    ip=bg+[(rng.randint(19900,19990),'+') for _ in range(180)]+[(rng.randint(20080,20170),'-') for _ in range(180)]
    for name, values in [('ip',ip),('input',bg)]:
        with gzip.open(f/(name+'.bed.gz'),'wt',encoding='ascii',newline='\n') as o:
            for x,s in sorted(values):
                o.write(f'chr1\t{x}\t{x+36}\t.\t0\t{s}\n')
            if wide:
                for j in range(2,24):
                    x=100000000+j
                    o.write(f'chr{j}\t{x}\t{x+36}\t.\t0\t+\n')
    rc,cmd=tool_run(['--version'],f/'version.log')
    assert rc==0 and '3.0.4' in (f/'version.log').read_text()
    rc,cmd=tool_run(['callpeak','-t',f/'ip.bed.gz','-c',f/'input.bed.gz','-f','BED','-g','mm' if wide else '50000',
           '-q','0.01','--keep-dup','all','--nomodel','--extsize','150','--shift','0',
           '-n','fixture','--outdir',f],f/'callpeak.log')
    assert rc==0, f'fixture failed exit={rc}; see {f/"callpeak.log"}'
    peaks=narrow(f/'fixture_peaks.narrowPeak')
    assert any(z['chrom']=='chr1' and z['left']<=20040<z['right'] and z['neglogq']>=2 for z in peaks)
    assert all(z['chrom']=='chr1' and z['left']<20200 and z['right']>19850 for z in peaks)
    dump(f/'review.json',dict(status='PASS',command=cmd,exit=rc,
               extra_chromosome_span_lower_bound=2200000000 if wide else 0,expected_position=20040,peaks=peaks))
    print(f'fixture PASS: {len(peaks)} peak(s) around known spiked locus',flush=True)

def call(ip):
    d=B/ip
    d.mkdir(exist_ok=True)
    treatment=W/(AB[ip]+'.bed.gz')
    control=W/'SRR494106.bed.gz'
    desc=d/'call_receipt.json'
    expected={p.name:load(p.with_suffix('.json'))['sha256'] for p in (treatment,control)}
    for p in (treatment,control):
        assert checksum(p)==expected[p.name]
    if desc.exists():
        prev=load(desc)
        if prev['inputs']==expected and checksum(d/(ip+'_peaks.narrowPeak'))==prev['narrowPeak_sha256']:
            return prev
    args=['callpeak','-t',treatment,'-c',control,'-f','BED','-g','mm','-q','0.01',
          '--keep-dup','all','-n',ip,'--outdir',d]
    primary=d/'fragment_model.log'
    rc,cmd=tool_run(args,primary)
    logs=[dict(exit=rc,command=cmd,log=str(primary))]
    text=primary.read_text(encoding='utf-8',errors='replace')
    st='estimated'
    if rc==1 and not (d/(ip+'_model.r')).exists() and re.search(r"(?i)(not enough pairs|fewer paired peaks|too few paired|needs? at least .* paired)",text):
        rc,cmd=tool_run(args+['--nomodel','--extsize','150','--shift','0'],d/'fixed_150bp.log')
        logs.append(dict(exit=rc,command=cmd,log=str(d/'fixed_150bp.log')))
        st='pre_frozen_fixed_150bp_model_insufficient'
    assert rc==0,(ip,logs)
    p=d/(ip+'_peaks.narrowPeak')
    frag=re.search(r'predicted fragment length is (\d+) bps',text)
    info=dict(ip=ip,inputs=expected,mode=st,estimated_fragment_length=int(frag[1]) if frag else None,
              processes=logs,peaks=len(narrow(p)),narrowPeak_sha256=checksum(p))
    dump(desc,info)
    return info

def overlap(x,y,z,w):
    return max(0,min(y,w)-max(x,z))

def data_by_chrom(rows):
    data=defaultdict(list)
    for r in rows:
        data[r['chrom']].append(r)
    for c in data:
        data[c].sort(key=lambda r:(r['left'],r['right'],r['id']))
    return data

def compare(calls):
    man=load(V1/'results_manifest.json')
    sizes=man['samples'][0]['sizes']
    ab={k:data_by_chrom(narrow(B/k/(k+'_peaks.narrowPeak'))) for k in AB}
    for k,by_chr in ab.items():
        for c, arr in by_chr.items():
            assert c in sizes
            assert all(0<=r['left']<r['right']<=sizes[c] and r['left']<=r['summit']<r['right']
                and r['neglogq']>=2-1e-6 for r in arr)
    starts={c:[x['left'] for x in ab['798A'][c]] for c in sizes}
    duals=[]
    pair_count=0
    for c in sizes:
        aa=ab['797A'][c]
        bb=ab['798A'][c]
        j=0
        for a in aa:
            while j<len(bb) and bb[j]['right']<=a['left']:
                j+=1
            hi=bisect_left(starts[c],a['right'])
            for b in bb[j:hi]:
                x,y=max(a['left'],b['left']),min(a['right'],b['right'])
                z=y-x
                if z>0 and 2*z>=max(a['right']-a['left'],b['right']-b['left']):
                    pair_count+=1
                    duals.append(dict(chrom=c,left=x,right=y,id=f'MACS3_DUAL_{pair_count:06}',a=a['id'],b=b['id']))
    pt=defaultdict(list)
    for row in tables(V1/'promoters_refseq_mm9.tsv'):
        pt[row['chrom']].append((int(row['start']),int(row['end']),row['gene']))
    pstart={c:[m[0] for m in a] for c,a in pt.items()}
    assigned=defaultdict(list)
    for r in duals:
        c,x,y=r['chrom'],r['left'],r['right']
        entries=pt[c]
        lo=bisect_left(pstart.get(c,[]),max(0,x-4000))
        hi=bisect_left(pstart.get(c,[]),y)
        genes={g for a,b,g in entries[lo:hi] if b>x}
        r['genes']=','.join(sorted(genes))
        if len(genes)==1:
            assigned[next(iter(genes))].append(r['id'])
    head=('chrom','left','right','id','a','b','genes')
    tsv(B/'macs3_consensus.tsv',head,((r[k] for k in head) for r in duals))
    tsv(B/'macs3_tier1.tsv',('gene','macs3_consensus_ids'),((g,','.join(ids)) for g,ids in sorted(assigned.items())))
    dby=data_by_chrom(duals)
    def matching(track,c,x,y):
        return [z for z in track[c] if overlap(x,y,z['left'],z['right'])>0]
    gene_review=[]
    for r in tables(V1/'tier1_consensus_promoter_peaks.tsv'):
        g,c,x,y=r['gene'],r['chrom'],int(r['start']),int(r['end'])
        hit=matching(dby,c,x,y)
        both=assigned.get(g,[])
        gene_review.append([g,r['consensus_id'],c,x,y,','.join(z['id'] for z in hit),
                            ','.join(both),int(any(z['id'] in both for z in hit))])
    tsv(B/'v1_tier1_retention.tsv',('gene','v1_id','chrom','v1_start','v1_end','overlapping_macs3_dual_ids',
                         'same_gene_macs3_tier1_ids','same_interval_and_gene'),gene_review)
    loci={}
    loc_report=[]
    for g,(c,x,y) in PLACES.items():
        q={}
        for k,track in {**ab,'dual':dby}.items():
            q[k]=matching(track,c,x,y)
            for pick in (q[k] or [None]):
                loc_report.append([g,c,x,y,k,*([pick['id'],pick['left'],pick['right'],pick.get('summit',''),
                                    pick.get('fold',''),pick.get('neglogq','')] if pick else ['','','','','',''])])
        loci[g]={k:[r['id'] for r in v] for k,v in q.items()}
    tsv(B/'locus_macs3.tsv',('locus','chrom','start','end','call_set','peak_id','peak_left','peak_right','summit',
                        'pileup_enrichment','minus_log10_q'),loc_report)
    reread=tables(B/'v1_tier1_retention.tsv')
    assert len(reread)==len({r['gene'] for r in reread})==10
    check=tables(B/'macs3_consensus.tsv')
    assert len(check)==len({q['id'] for q in check})==pair_count
    byid={k:{r['id']:r for a in by_chr.values() for r in a} for k,by_chr in ab.items()}
    for b in check:
        l,r=byid['797A'][b['a']],byid['798A'][b['b']]
        assert b['chrom']==l['chrom']==r['chrom']
        assert int(b['left'])==max(l['left'],r['left']) and int(b['right'])==min(l['right'],r['right'])
        assert 2*(int(b['right'])-int(b['left']))>=max(l['right']-l['left'],r['right']-r['left'])
    for k,record in zip(AB,calls):
        assert len(byid[k])==record['peaks'] and all(key in record['inputs'] for key in (AB[k]+'.bed.gz','SRR494106.bed.gz'))
    fset=[B/'FROZEN_PLAN.md',B/'REST_source_review.md',B/'export_aligned_bed.py',B/'build_windows_callpeak.py',B/'compat/resource.py',Path(__file__),
          W/'fixture/review.json',W/'fixture_lp64/review.json',W/'Yang2012_Fig6.jpg',
          B/'MACS3_windows_lp64.diff',B/'apply_windows_lp64_port.py',W/'lp64_port_receipt.json',
          *(B/'tools').glob('*.tar.gz'),*B.glob('*.tsv')]
    for k in AB:
        fset.extend(p for p in (B/k).iterdir() if p.is_file())
    fset.extend(W.glob('SRR*.bed.json'))
    fset.extend(UP.glob('MACS3/**/*.pyd'))
    fset.extend((B/'tools/cykhash-2.0.1/src/cykhash').glob('*.pyd'))
    summary=dict(status='PASS',calls=calls,consensus=pair_count,macs3_tier1_genes=len(assigned),
                 v1_tier1_same_gene_and_peak=sum(int(r['same_interval_and_gene']) for r in reread),loci=loci,
                 artifact_sha256={p.relative_to(B).as_posix():checksum(p) for p in fset})
    dump(B/'review.json',summary)
    assert load(B/'review.json')==summary
    return summary

def update_log(result):
    s=result
    ak=s['loci']['Ankle2_v1_core']
    rs=s['loci']['Rest_RefSeq_promoter']
    def locus(k):
        if k['dual']:
            return '有双抗体共同峰'
        return '仅有单抗体峰/未达到共同峰规则' if k['797A'] or k['798A'] else '两支抗体均未检出峰'
    a=s['calls'][0]['peaks']
    b=s['calls'][1]['peaks']
    u=s['consensus']
    retain=s['v1_tier1_same_gene_and_peak']
    report=(f'# AU0b v2：MACS3 重叫峰与原版比较\n\n'
            f'797A {a} 峰，798A {b} 峰，{u} 个双抗体共同区间，{s["macs3_tier1_genes"]} 个无歧义启动子候选基因。'
            f'v1 的 10 个候选中，{retain} 个同时保留同位点和同一基因归属。\n\n'
            f'- Ankle2 原峰位置：{locus(ak)}。\n'
            f'- Rest 固定 RefSeq 启动子：{locus(rs)}。原论文图 6B 无法读出精确坐标，不能断言与原图是完全同一小段。\n'
            f'- 模型：797A {s["calls"][0]["mode"]}，798A {s["calls"][1]["mode"]}。\n\n'
            '两种方法用的是同一批公开胚胎小鼠数据，本次检验的是方法稳健性，不是独立样本复制，也未启动 AU1b。'
            'Windows 运行用 MACS3 3.0.4 源码，替代 Unix 日志接口并将跨染色体累计整数改为与 Linux 等宽的 64 位；统计公式及参数不变，小及跨 2^31 的尖峰夹具均通过；不是官方 Windows 发行包。'
            '查证：locus_macs3.tsv、v1_tier1_retention.tsv、review.json 及两支抗体各自的原始 narrowPeak。\n')
    (B/'AU0b_macs3_report.md').write_text(report,encoding='utf-8')
    spec=importlib.util.spec_from_file_location('v1_log',V1/'run_AU0b.py')
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    v1=next(x for x in (ROOT/'research summary.md').read_text(encoding='utf-8-sig').splitlines() if x.startswith('**AU0b最新状态'))
    m.current(v1+f' MACS3 v2 已复核：Ankle2 {locus(ak)}，Rest {locus(rs)}，v1 10 基因中 {retain} 个同位点且同基因。详见 [v2报告]({REL}/AU0b_macs3_report.md)。',
      'AU0b MACS3 双抗体重叫峰与位点复核',
      [f'MACS3 3.0.4：797A/798A峰 {a}/{b}，共同峰 {u}；v1 10个基因同峰且同基因保留 {retain}。Ankle2 {locus(ak)}；Rest {locus(rs)}。',
       '论文图6B无坐标，Rest使用冻结RefSeq mm9启动子；共享Input及同批数据不能称为独立重复。v1不改，AU1b未启动。',
       f'流程、夹具和输出哈希复核归档于 {REL}/。'])

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--smoke-only',action='store_true')
    p.add_argument('--wide-smoke-only',action='store_true')
    x=p.parse_args()
    if x.smoke_only:
        return smoke()
    if x.wide_smoke_only:
        return smoke(True)
    try:
        smoke()
        smoke(True)
        checkpoint('calling_two_libraries')
        with ThreadPoolExecutor(max_workers=2) as pool:
            result=list(pool.map(call,AB))
        checkpoint('reviewing_macs3_outputs',peak_counts={r['ip']:r['peaks'] for r in result})
        review=compare(result)
        update_log(review)
        checkpoint('completed_review_passed',report=str(B/'AU0b_macs3_report.md'),review=str(B/'review.json'),
                   n_consensus=review['consensus'],v1_tier1_retained=review['v1_tier1_same_gene_and_peak'])
    except Exception as e:
        checkpoint('failed',error=repr(e))
        raise

if __name__=='__main__':
    main()
