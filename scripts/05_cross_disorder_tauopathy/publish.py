"""Verify end-to-end release, then render a report from tables (no fitted values hard-coded)."""
from pathlib import Path
import json,hashlib,datetime,sys,re
import numpy as np,pandas as pd
import scipy.stats as st
from PIL import Image
from coverage import B,read,write,sha,G
def table(n):return pd.read_csv(B/(n+'.csv'))
def strx(x):
    return f'{x:+.3f}' if np.isfinite(x) else '—'
def fmt(t):
    return f'{strx(t.estimate)} [{strx(t.ci_low)}, {strx(t.ci_high)}]' if t.status=='estimable' else '不可估'
def pformat(p):
    return f'{p:.3g}' if np.isfinite(p) else '—'
def pairs(d,col):
    return {g:d[d.gene==g].iloc[0][col] for g in G}
def pc(d,key):
    return ' / '.join(pformat(x) for x in pairs(d,key).values())
def effect(rows, types, mult):
    a=['| 对比（供体数） | ZNF335 log2FC [95% CI] | ANKLE2 log2FC [95% CI] | '+mult+'（依次） |','|---|---:|---:|---:|']
    for n in types:
        d=rows[rows.comparison==n]
        if len(d)!=2:continue
        r=d.iloc[0]
        h='p_holm2' if n=='AD vs Control' and mult=='Holm6 / AD另用Holm2' else {'Holm6 / AD另用Holm2':'p_holm6','Holm6':'p_holm6','Holm4':'p_holm4','无主校正':'p'}[mult]
        a.append(f'| {n} ({int(r.n1)}/{int(r.n0)}) | '+ ' | '.join(fmt(d[d.gene==g].iloc[0]) for g in G)+f' | {pc(d,h)} |')
    return '\n'.join(a)
def rule(d):
    if len(d)!=2 or not d.status.eq('estimable').all():return '覆盖或模型缺口，未判定'
    if ((d.estimate<0)&(d.ci_high<0)&(d.p_holm6<.05)).all():return '可靠非 AD 双降（证伪仅见于 AD）'
    unresolved=(d.ci_low<=-.10)&(d.ci_high>=0)
    excluded=d.ci_low>-.10
    if unresolved.any():return '未判定：'+ '、'.join(d.loc[unresolved,'gene'])+' CI 同含 0 与 −0.10'+('；'+ '、'.join(d.loc[excluded,'gene'])+'排除预设降幅' if excluded.any() else '')
    if excluded.any():return '至少一个目标排除 −0.10 降幅：'+'、'.join(d.loc[excluded,'gene'])+'；不等同排除所有下降'
    return '未达到预设双降条件；不作 AD 特异性推断'
def main():
    gate=read('coverage_audit.json');pr=read('plan_freeze_receipt.json')
    checks=[]
    def ch(desc,cond):
        checks.append(dict(check=desc,passed=bool(cond)))
    ch('frozen plan SHA unchanged',sha('PLAN.md')==pr['plan_sha256']==gate['plan_sha256'])
    ch('stage ordering: both checked inputs before fit',gate['state']=='PASS_audit_gate_applied' and (B/'coverage_audit.json').stat().st_mtime_ns<=min((B/z).stat().st_mtime_ns for z in ['psychad_cross_disease_de_results.csv','rexach2024_de_results.csv']))
    ch('historical fit refs unchanged',all(sha_path(B.parents[1]/s['path'])==s['sha256'] for s in pr['references']))
    for co,rec in gate['counts'].items():
        ch(co+' count and per-nucleus SHA unchanged',sha(rec['count_table'])==rec['count_sha256'] and sha(rec['per_nucleus_table'])==rec['per_nucleus_sha256'])
    h='e9b42365922346faa0d0add8fc0efe90d98f934dba1f5cac90753c9dc7f263bb'
    ch('canonical summary unchanged',sha_path(B.parents[1]/'research summary.md')==h)
    ea=read('psychad_extraction_receipt.json'); eb=read('rexach_extraction_receipt.json')
    ch('A 100% old donor/cell bridge',ea['reference_donors_reused']==596 and ea['reference_nuclei_exact']==344503 and not any(ea['all_old_fields_discrepancies'].values()))
    for item,s in ea['input_sha256'].items():ch('unchanged historical '+item,sha_path(B.parents[1]/item)==s)
    for item,s in eb['input_sha256'].items():ch('unchanged gate '+item,sha_path(B.parent/'tauopathy_cross_disease_gate_v1_20261210'/item)==s)
    ch('B observed raw extraction coverage exact',eb['state']=='PASS' and eb['selected_rows']==39002 and eb['donor_region_records']==101 and eb['gate20']==98)
    a=table('psychad_cross_disease_de_results'); ac=table('psychad_cross_disease_contrasts')
    b=table('rexach2024_de_results');bc=table('rexach2024_contrasts')
    b0=b[b.model=='primary'];bc0=bc[bc.model=='primary']
    a0=a[a.model=='primary']
    co=table('psychad_cross_disease_coexp');loo=table('psychad_cross_disease_coexp_loo'); bb=table('rexach2024_coexp')
    shapes={'psychad_cross_disease_de_results':10,'psychad_cross_disease_contrasts':6,'psychad_cross_disease_coexp':15,
            'psychad_cross_disease_sensitivity':42,'rexach2024_de_results':18,'rexach2024_contrasts':12,
            'rexach2024_coexp':12,'rexach2024_sensitivity':60,'rexach2024_multiregion_clustered':40}
    for n,k in shapes.items():ch('fixed table slots '+n,len(table(n))==k)
    for z in [a,ac,b,bc,table('psychad_cross_disease_sensitivity'),table('rexach2024_sensitivity'),table('rexach2024_multiregion_clustered')]:
        v=z[z.status=='estimable']; zz=v[v.p.notna()]; lim=st.t.ppf(.975,v.df)*v.se
        ch('ordered Wald interval '+str(z.iloc[0]['cohort'])+'/'+str(z.iloc[0]['model']),np.allclose(v.ci_low,v.estimate-lim,atol=1e-12) and np.allclose(v.ci_high,v.estimate+lim,atol=1e-12))
        ch('two-sided t P '+str(z.iloc[0]['cohort'])+'/'+str(z.iloc[0]['model']),np.allclose(zz.p,2*st.t.sf(abs(zz.estimate/zz.se),zz.df),atol=1e-12))
    family=[(a0[a0.numerator!='AD'],'p_holm6'),(ac,'p_holm6'),(b0,'p_holm6'),(bc0,'p_holm4')]
    family +=[(d,key) for t in [a0,b0] for _,d in t.groupby('comparison') for key in ['p_holm2']]
    for v,col in family:
        p=v.p.fillna(1).to_numpy(); order=np.argsort(p,kind='stable'); h0=np.empty(len(p))
        h0[order]=[min(1,max((len(p)-j)*p[order[j]] for j in range(i+1))) for i in range(len(p))]
        ch('Holm '+col+' '+','.join(v.comparison.unique()),np.allclose(v[col],h0,atol=1e-12))
    group0=co[co.model=='primary']
    ch('A2 5 fixed primary groups, complete 5000 requests and all LOO',len(group0)==5 and group0.bootstrap_requested.eq(5000).all() and group0.loo_valid.eq(group0.n).all())
    for z in co.itertuples():
        ss=loo[(loo.group==z.group)&(loo.model==z.model)]
        if z.status=='estimable':
            ch('LOO completeness and range '+z.group+' '+z.model,len(ss)==z.n and ss.held_out_donor_id.nunique()==z.n and np.isclose(ss.r.min(),z.loo_low) and np.isclose(ss.r.max(),z.loo_high))
            ch('CI boot validity '+z.group+' '+z.model,(z.bootstrap_valid>=4500)==bool(np.isfinite(z.ci_low) and np.isfinite(z.ci_high)))
    ch('B coexpression explicitly descriptive',bb.status.eq('descriptive_only').all())
    joint=table('rexach2024_multiregion_clustered'); dg=table('model_diagnostics')
    dj=dg[dg.model=='donor_clustered_CR1']
    ch('joint model uses 39 unique donor clusters, not 98 records as independent',len(dj)==2 and dj.clusters.eq(39).all() and dj.n.eq(98).all() and dj.df.eq(38).all())
    rr=table('core_R_recheck'); py=pd.concat([a0,ac,b0,bc0],ignore_index=True)
    j=py.merge(rr,on=['cohort','gene','comparison'],suffixes=('_python','_r'),validate='one_to_one')
    keys=['estimate','se','ci_low','ci_high','p']; maxima={}
    rv=j[['cohort','gene','comparison']].copy()
    for k in keys:
        rv[k+'_abs_error']=(j[k+'_python']-j[k+'_r']).abs()
        maxima[k]=float(rv[k+'_abs_error'].max())
    rv.to_csv(B/'core_crosscheck_max_errors_by_contrast.csv',index=False)
    qrt=table('psychad_coexp_qr_check'); re_err=float((qrt.r_lstsq-qrt.r_qr).abs().max())
    ch('R independent log2 estimate/HC3 SE/CI/P: 24 matched contrast-gene rows',len(j)==24 and max(maxima.values())<=1e-7)
    ch('A2 independent QR projection <1e-12',len(qrt)==5 and re_err<=1e-12)
    with Image.open(B/'tauopathy_cross_disease_forest.png') as im:
        dim=im.size; im.verify()
    ch('forest PNG reopened and pixel size',dim[0]>=3000 and dim[1]>=1500)
    pdf=(B/'tauopathy_cross_disease_forest.pdf').read_bytes()
    ch('forest PDF reopened and valid PDF envelope',pdf.startswith(b'%PDF-') and pdf.rstrip().endswith(b'%%EOF'))
    decisions=[]
    for x,reg,groups in [(a0,'DLPFC',['tauopathy','LBD','VaD']),(b0,'INS',['PSP','PiD-bvFTD'])]:
        for group in groups:
            dd=x[x.numerator==group]
            decisions.append((reg,group,rule(dd)))
    reliable=[g for r,g,s in decisions if s.startswith('可靠')]
    not_done=[z for z in checks if not z['passed']]
    write('SELF_CHECK.json',dict(status='PASS' if not not_done else 'FAIL',passed=len(checks)-len(not_done),failed=len(not_done),checks=checks,
         R_max_absolute_errors=maxima,independent_A2_QR_max_error=re_err,forest_pixels=dim))
    desc=('观察到 '+ '、'.join(reliable)+' 的可靠非 AD 双降，从而证伪“仅见于 AD”。' if reliable else '没有放行的非 AD 主比较达到预设的可靠双降判据；这不支持“只在 AD”。')
    coverage=['| 队列/区 | 病种 | n | ZNF335 / ANKLE2 检出 | 双零 | 文库 UMI中位 [Q1–Q3] | 放行 |','|---|---|---:|---:|---:|---:|---|']
    for co1,gg in gate['groups'].items():
        for z in gg.values():
            q,m,u=z['library_raw_sum_q1_median_q3']; n=z['n']; a1=z['detect']['ZNF335']; a2=z['detect']['ANKLE2']
            coverage.append(f"| {co1}/{z['region']} | {z['group']} | {n} | {a1}/{n} / {a2}/{n} | {z['double_zero']} | {m:,.0f} [{q:,.0f}–{u:,.0f}] | {'是' if z['released'] else '降描述'} / {z['inferential_role']} |")
    ass=['| 病种 | n | 部分 Spearman r [bootstrap 95% CI] | LOO 范围 | 有效 bootstrap |','|---|---:|---:|---:|---:|']
    for z in group0.itertuples():
        ass.append(f'| {z.group} | {z.n} | {strx(z.r)} [{strx(z.ci_low)}, {strx(z.ci_high)}] | {strx(z.loo_low)} 至 {strx(z.loo_high)} | {z.bootstrap_valid}/5000 |')
    bsens=table('rexach2024_sensitivity')
    asen=table('psychad_cross_disease_sensitivity')
    sens=['| 分析 | 效应均可估/总槽 | 非 AD vs 对照点估计（按模型原量尺） |','|---|---:|---|']
    for tab,co1,reg,gg in [(asen,'A','DLPFC',['tauopathy','LBD','VaD']),(bsens,'B','INS',['PSP','PiD-bvFTD']),(joint,'B','Equal-region mean',['PSP','PiD-bvFTD'])]:
        for z,dd in tab[tab.region==reg].groupby('model'):
            f=[]
            for g in gg:
                vv=dd[(dd.denominator=='Control')&(dd.numerator==g)]
                if len(vv):f.append(g+': '+ ' / '.join(strx(vv[vv.gene==gene].estimate.iloc[0]) for gene in G))
            sens.append(f"| {co1} {reg} {z} | {sum(dd.status=='estimable')}/{len(dd)} | "+'；'.join(f)+' |')
    cov='\n'.join(coverage); c1='\n'.join(ass); s1='\n'.join(sens)
    dec='\n'.join(f'- **{r} / {g}：**{s}。' for r,g,s in decisions)
    age=read('psychad_age_overlap.json')
    rexrows=['| 区域 | 病种 | n | Spearman r（仅描述） |','|---|---|---:|---:|']+[f'| {z.region} | {z.group} | {z.n} | {strx(z.r)} |' for z in bb.itertuples()]
    br='\n'.join(rexrows)
    ast=read('psychad_projection_receipt.json'); rxt=read('rexach_raw_range_receipt.json')
    report=f"""# 跨病种 Tauopathy：两基因供体级分析｜2026-12-11

**结论：{desc}** 共表达是独立终点；病例与对照的相关性不能作组间下调或直接调控的证据。

## 1. 冻结与原始计数覆盖

[PLAN.md](PLAN.md) 在目标表达读取前冻结，SHA256：`{pr['plan_sha256']}`，见 [冻结回执](plan_freeze_receipt.json)。两队列采用各自原始 UMI，同一来源的总 UMI 作 offset；所有达标双零保留。门禁为每个基因至少 5 人检出且检出率至少 80%，并要求每条合格记录深度为正、年龄/性别完整。

- **PsychAD：**{ea['donors']} 位供体、{ea['nuclei']:,} 个 IN 核；用同版 H5AD 精确作者观测标识与 Census 桥接，重新读取 Census 双列（不是归一化 X）；{ea['reference_nuclei_exact']:,} 个旧参照核逐核两基因零差，596 位旧参照逐供体所有字段零差后复用，[提取回执](psychad_extraction_receipt.json)。原始文库深度是同版 Census raw_sum。
- **Rexach：**对 [CELLxGENE 固定 H5AD](https://datasets.cellxgene.cziscience.com/aa87f914-07e0-48aa-b915-8de906c95baf.h5ad) 的 {eb['selected_rows']:,} 个 IN 核逐值核验 {eb['selected_stored_entries']:,} 条 CSR 存储项的非负整数性，并从完整 raw.X 目标行求和。101 条供体×区域汇总、98 条过门槛（39 位不同供体）。HTTP 按物理页读取，raw 页回执有效载荷 {rxt['total_range_payload_bytes']/2**30:.2f} GiB；没有下载完整 H5AD。供体年龄与中心取已验 [Rexach et al. Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S0092867424009103-mmc1.xlsx) 文库桥，[提取回执](rexach_extraction_receipt.json)。
- [覆盖验收 JSON](coverage_audit.json) 含逐组零比例、深度分布、核数和覆盖门禁；[A 逐供体](psychad_per_record_coverage.csv)、[B 逐供体×区](rexach_per_record_coverage.csv) 可复核。

{cov}

## 2. 主线 A ｜PsychAD MSSM DLPFC

### A1 组间差异：正式五组共用模型
{effect(a0,['AD vs Control','tauopathy vs Control','LBD vs Control','VaD vs Control'],'Holm6 / AD另用Holm2')}

tauopathy/LBD/VaD 各自 Holm2 与主 Holm6 同存于 [差异表](psychad_cross_disease_de_results.csv)。FTD 仅独立探索性估计，不进任何主家族；图中显示其区间，不报告主检验 P。

### A1 直接差值（AD − 非 AD）
{effect(ac,['AD vs tauopathy','AD vs LBD','AD vs VaD'],'Holm6')}

### A2 组内共表达
{c1}

只对两个表达量排名，对年龄、性别和 log 文库深度残差化；每次 bootstrap/LOO 重排秩。未用 r 差异推断双降。共同年龄窗为 **{age['interval'][0]:.2f}–{age['interval'][1]:.2f} 岁**；样本数 {age['n_by_group']}。固定七亚型比例（IN_PVALB 参照）及年龄窗的 A2 结果随 [共表达表](psychad_cross_disease_coexp.csv)，完整删除复算见 [LOO](psychad_cross_disease_coexp_loo.csv)。

## 3. 主线 B ｜Rexach et al., Cell 2024

唯一主区是预先锁定的 **INS**，不是看结果后选区。BA4/V1 作敏感性；同一供体跨区重复，联合模型按 donor_id 计算 CR1 聚类稳健误差（39 簇、98 条记录、t df=38）。INS 10x v3；BA4/V1 10x v2，chemistry 与区域完全共线。本队列无 DLPFC；见 [原论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12017262/)。

### INS 对照比较
{effect(b0,['AD vs Control','PSP vs Control','PiD-bvFTD vs Control'],'Holm6')}

### INS 直接差值（AD − 非 AD）
{effect(bc0,['AD vs PSP','AD vs PiD-bvFTD'],'Holm4')}

[区域模型](rexach2024_de_results.csv) ｜ [区域内直接差值](rexach2024_contrasts.csv) ｜ [中心和 OLS 敏感性](rexach2024_sensitivity.csv) ｜ [中心支持](rexach2024_site_overlap.csv) ｜ [三区重复测量模型](rexach2024_multiregion_clustered.csv)。

### B 组内相关（仅描述）
{br}

## 4. 预先锁定的敏感性及结论

{s1}

联合结果仅作敏感性。OLS 点估计单位为调整后 log2(CPM+0.5) 差，与精确计数率的 log2FC 不完全相同。详见 [A 敏感性表](psychad_cross_disease_sensitivity.csv) 和 [诊断表](model_diagnostics.csv)。

**对 −0.10 log2FC 降幅门槛逐组判定：**
{dec}

PsychAD 的 tauopathy/LBD/VaD 是公开作者纯标签，不等同于逐供体病理分期或主次病理，对 Braak、CERAD 等公开缺字段未作替代校正。Rexach 的 PSP（4R）和 PiD-bvFTD（3R）是病理确诊组，但两个小组以及不同解剖区的区间较宽；单基因方向不同或校正后未显著，不能证明两类 Tau 病理间的机制差异，也不能证明 AD 特异。对“AD 与非 AD”的比较使用显式线性对比，不用显著性一有一无代替。不能把共享供体的脑区/敏感性视为独立复现；观察性关联不推出因果、直接调控或蛋白水平变化。

## 5. 复算与归档

R glm.fit 与独立 HC3 公式复算核心 **{len(j)}** 个基因×对比；最大绝对差：log2FC {maxima['estimate']:.2e}、SE {maxima['se']:.2e}、CI {max(maxima['ci_low'],maxima['ci_high']):.2e}、P {maxima['p']:.2e}（阈值 1e−7）。A2 主点估计用 QR 对照最小二乘投影，最大差 {re_err:.2e}。[自检](SELF_CHECK.json)：{len(checks)-len(not_done)}/{len(checks)} 项通过；[逐项 R 对照](core_crosscheck_max_errors_by_contrast.csv)。
[汇总森林图 PNG](tauopathy_cross_disease_forest.png) ｜ [PDF](tauopathy_cross_disease_forest.pdf) ｜ [SHA256 清单](artifact_sha256.json) ｜ [执行 checkpoint](checkpoint.json)。保留各次网络/程序失败和重试的日志及代码版本。未修改原始数据、历史目录或 `research summary.md`；由主控登记本结果与未决项。
"""
    (B/'REPORT.md').write_text(report,encoding='utf-8')
    write('checkpoint.json',dict(status='completed_models_self_check_passed_pending_independent_review' if not not_done else 'self_check_failed',
        analysis_date='2026-12-11',plan_sha256=pr['plan_sha256'],canonical_summary=dict(path=str(B.parents[1]/'research summary.md'),modified=False,sha256=h,reminder='请主控更新 research summary.md 对应章节并追加 2026-12-11 变更记录；留存先前非支持及本文未判定项。'),
        decisions=[dict(region=r,group=g,status=s) for r,g,s in decisions],R_core_max_absolute_errors=maxima,
        inputs=gate['counts'],next_goal='人工独立复核结果；主控更新 canonical summary；不松动采纳/校正口径',report=str(B/'REPORT.md')))
    if not_done: raise RuntimeError(str(not_done))
    print('self-check',len(checks),'PASS; R max',max(maxima.values()),flush=True)
def sha_path(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
if __name__=='__main__':main()

