from datetime import datetime, timezone, timedelta
from pathlib import Path
import numpy as np
import pandas as pd
from preflight import B, R, sha, js, dump, protected, donor

PLAN_SHA='c3b66b271a9930b72dc4c7225e86c2d88e6d7e87862c089804b88a2ab128570b'
GENES=['ZNF335','ANKLE2']
DATE='2026-11-27'
def read(name):
    return pd.read_csv(B/(name+'.csv'))
def fmt(x,n=3):
    return f'{x:.{n}f}'
def p(x):
    return f'{x:.3g}'
def iv(row):
    return '['+fmt(row['CI_low'])+', '+fmt(row['CI_high'])+']'
def compare(left,right,keys,columns):
    left=left.set_index(keys).sort_index()
    right=right.set_index(keys).sort_index()
    assert left.index.is_unique and left.index.equals(right.index)
    a=left[columns].to_numpy(dtype=float)
    b=right[columns].to_numpy(dtype=float)
    np.testing.assert_allclose(a,b,rtol=1e-7,atol=5e-10,equal_nan=True)
    return {c:float(np.nanmax(np.abs(a[:,j]-b[:,j]))) for j,c in enumerate(columns)}
def main():
    status={k:int((B/(k+'_exit_status.txt')).read_text().strip()) for k in ['python','R']}
    assert status=={'python':0,'R':0}
    assert (B/'PLAN.sha256').read_text().split()[0]==sha(B/'PLAN.md')==PLAN_SHA
    assert (B/'PLAN.sha256').stat().st_mtime_ns<(B/'primary_results.csv').stat().st_mtime_ns
    old=js(B/'protected_before.json')
    assert old==protected()
    receipt=js(B/'execution_receipt.json')
    assert receipt['plan_sha256']==PLAN_SHA and receipt['input_protection_pass'] and receipt['S1_count_fit_status']
    base=js(B/'baseline_metadata.json')
    assert base['overlap']==[64.55,96.85] and base['overlap_counts']=={'AD':286,'Control':171}
    u=read('primary_results'); v=read('secondary_results'); s=read('sensitivity_results')
    lu=read('loo_diagnostics'); bs=read('bootstrap_draws')
    raw=pd.read_csv(donor)
    a=u.loc[u.model=='A_primary'].iloc[0]
    b=u.loc[u.model=='B_primary'].set_index('gene').loc[GENES]
    c=v.loc[v.model=='Control_within'].iloc[0]
    d=v.loc[v.model=='AD_minus_Control'].iloc[0]
    rawz=raw.loc[(raw.ZNF335_UMI==0)&(raw.ANKLE2_UMI==0)]
    lzero=lu.loc[lu.omitted_both_zero]
    assert len(rawz)==len(lzero)==1 and rawz.iloc[0].donor==lzero.iloc[0].omitted_donor
    assert lzero.iloc[0].group=='AD' and receipt['retained_zero_pair_AD']==1
    assert len(u)==3 and len(v)==2 and len(s)==14 and len(lu)==596 and len(bs)==5000
    assert a.n==a.loo_n==332 and c.n==c.loo_n==264 and d.n==596
    for g, row in [('AD',a),('Control',c)]:
        l=lu.loc[lu.group==g,'r']
        assert len(l)==row.loo_n and np.isclose(l.min(),row.loo_min) and np.isclose(l.max(),row.loo_max)
    assert (b.n_AD==332).all() and (b.n_Control==264).all()
    assert len(raw)==596 and raw.n_inhibitory.sum()==344503
    assert (s.loc[s.model=='G4','n_AD']==286).all() and (s.loc[s.model=='G4','n_Control']==171).all()
    assert s.loc[s.model=='S4','n'].item()==286
    assert all(r.bootstrap_valid==r.bootstrap_attempted==5000 for r in (a,c,d))
    cc=pd.concat([u.loc[u.model=='A_primary'],v],ignore_index=True)
    g=pd.concat([u.loc[u.model=='B_primary'],s.loc[s.model.isin(['G1','G2','G3','G4'])]],ignore_index=True)
    ss=s.loc[s.model.isin(['S1','S2','S3','S4'])]
    metrics={}
    metrics['correlations']=compare(cc,read('R_correlations'),['group'],['estimate','CI_low','CI_high','P','df','loo_min','loo_max'])
    metrics['bootstrap_5000']=compare(bs,read('R_bootstrap_verification'),['iteration'],['AD','Control','delta'])
    metrics['loo_596']=compare(lu,read('R_loo_verification'),['group','omitted_donor'],['r','P','df'])
    metrics['group_models_10']=compare(g,read('R_group_verification'),['model','gene'],['estimate','SE','CI_low','CI_high','P','df','Holm2'])
    metrics['correlation_sensitivities']=compare(ss,read('R_sensitivity_verification'),['model'],['estimate','P'])
    gd=s.loc[s.model=='G5'].set_index('gene')
    for gene in GENES:
        for grp in ['AD','Control']:
            x=raw.loc[raw.group==grp]
            vals=np.quantile(x[gene+'_positive_nuclei']/x.n_inhibitory,[.25,.5,.75])
            np.testing.assert_allclose(gd.loc[gene,[grp+'_q25',grp+'_median',grp+'_q75']].astype(float),vals,rtol=0,atol=1e-14)
    a_ok=bool(a.CI_low>0)
    b_ok=bool((b.Holm2<.05).all() and (np.sign(b.estimate)==np.sign(b.estimate.iloc[0])).all())
    assert a_ok==bool(a.supported_positive) and b_ok==receipt['simultaneous_signed_B']
    assert (bool(d.CI_high<0 or d.CI_low>0)==bool(d.difference_supported))
    assert np.isclose(d.estimate,a.estimate-c.estimate)
    maxerr=max(max(x.values()) for x in metrics.values())
    review=dict(state='pass_implementation_only',commands_exit=status,tolerance={'rtol':1e-7,'atol':5e-10},
        compare_max_abs=metrics,max_abs_across_checks=maxerr,bootstrap_group_refits=10000,loo_total=596,
        protected_files_unchanged=True,protected_inventory_count=len(old['inventory']),plan_sha256=PLAN_SHA,
        coverage_and_donor_gate=True,zero_pair_retained=True,pending_formal_independent_review=True,
        R_attempts=[{'attempt':1,'exit':1,'issue':'UTF-8 BOM on R source and C.UTF-8 locale unsupported'},
                    {'attempt':2,'exit':1,'issue':'Donor CSV UTF-8 BOM not stripped'},
                    {'attempt':3,'exit':0,'issue':None}])
    dump(B/'implementation_review.json',review)
    lines=[
        '# PsychAD MSSM｜抑制性神经元两基因正式建模',
        '',
        '日期：'+DATE+'（亚洲/上海）｜状态：已完成建模与双实现自检；待独立验收。',
        '',
        '## 结论',
        '',
        '**病理 AD 供体内两基因正相关；同时，两基因在 AD 组的平均标准化表达均低于作者对照。** 两组各自都呈正相关；次级分析提示 AD 组关联较弱，不等于 AD 特异性共表达。共表达与组间均值差是两个独立问题；这里的“同向下调”不表示每位 AD 供体都低于对照，也不能推出直接调控或因果。',
        '',
        '## 供体基线',
        '',
        '| 组别 | 供体 | 核数 | 年龄中位数（IQR） | F/M | 文库总 UMI 中位数 | 两基因双零供体 |',
        '|---|---:|---:|---:|---:|---:|---:|',
        '| 病理 AD | 332 | 181,652 | 86（78–92） | 217/115 | 7,837,594 | 1 |',
        '| 作者对照 | 264 | 162,851 | 76（62–88） | 118/146 | 9,841,336 | 0 |',
        '',
        '供体为分析单位；全样本 596 人、344,503 核。双零供体保留，未按目标 UMI 筛人。共同年龄窗口 64.55–96.85 岁（AD 286、对照 171）只用于固定敏感性分析。',
        '',
        '## A｜病理 AD 组内共表达',
        '',
        f'对每个基因分别计算 log₂(CPM+0.5)，对其平均秩调整年龄、性别与 log(总 UMI)。AD：部分 Spearman r={fmt(a.estimate)}，双侧 P={p(a.P)}，供体重抽 5,000 次 95% CI {iv(a)}；332 次留一范围 {fmt(a.loo_min)}–{fmt(a.loo_max)}。达到冻结的正相关标准。仅在留一诊断中省略双零供体时，r={fmt(lzero.iloc[0].r,6)}。',
        '',
        '| 预设敏感性 | n | r | 双侧 P |',
        '|---|---:|---:|---:|',
    ]
    slabel={'S1':'offset 计数模型 Pearson 残差秩相关','S2':'追加 log(核数)','S3':'非线性年龄样条','S4':'共同年龄窗口'}
    for _,w in ss.iterrows():
        lines.append(f'| {w.model} {slabel[w.model]} | {int(w.n)} | {fmt(w.estimate)} | {p(w.P)} |')
    lines += [
        '',
        'S1 不在两条表达上使用共同 CPM 分母，结果仍为正；这不是对所有技术混杂的排除。S1 的 P 为残差秩相关的描述性近似。',
        '',
        '## B｜病理 AD vs 作者对照',
        '',
        '供体计数 quasi-Poisson 均值模型：年龄、性别调整，log(文库总 UMI) 作 offset，HC3 稳健误差。95% CI 为单项区间；显著性按冻结的两槽 Holm2 判定。',
        '',
        '| 基因 | log₂FC | 95% CI | 原始 P | Holm2 | 标准化表达相对变化 |',
        '|---|---:|---:|---:|---:|---:|',
    ]
    for gene,w in b.iterrows():
        lines.append(f'| {gene} | {fmt(w.estimate)} | {iv(w)} | {p(w.P)} | {p(w.Holm2)} | {(2**w.estimate-1)*100:.1f}% |')
    lines += [
        '',
        '两基因方向均为下降，且 Holm2 均 <0.05，达到预设的一致差异标准。',
        '',
        '| 预设敏感性 | AD/对照 n | 基因 | 效应 | 95% CI | 原始 P | Holm2（模型内） |',
        '|---|---:|---|---:|---:|---:|---:|',
    ]
    glabel={'G1':'log₂(CPM+0.5) OLS','G2':'年龄样条','G3':'追加 log(核数)','G4':'共同年龄窗口'}
    for _,w in g.loc[g.model!='B_primary'].iterrows():
        lines.append(f'| {w.model} {glabel[w.model]} | {int(w.n_AD)}/{int(w.n_Control)} | {w.gene} | {fmt(w.estimate)} | {iv(w)} | {p(w.P)} | {p(w.Holm2)} |')
    lines += [
        '',
        'G1 的效应为调整后 log₂(CPM+0.5) 差；G2–G4 为 log₂FC。四个组间敏感性模型均保留双基因下降且各自 Holm2 <0.05。',
        '',
        'G5 描述性检出率（每供体阳性核比例，中位数 [IQR]；未作显著性检验）：',
        '',
        '| 基因 | AD | 对照 | AD−对照（百分点） |',
        '|---|---:|---:|---:|',
    ]
    for gene,w in gd.loc[GENES].iterrows():
        def detect(grp):
            return '{:.1%} [{:.1%}, {:.1%}]'.format(w[grp+'_median'],w[grp+'_q25'],w[grp+'_q75'])
        lines.append(f'| {gene} | {detect("AD")} | {detect("Control")} | {w.estimate*100:.2f} |')
    lines += [
        '',
        '## 次级分析',
        '',
        f'- 作者对照内部：部分 Spearman r={fmt(c.estimate)}，双侧 P={p(c.P)}，5,000 次 bootstrap 95% CI {iv(c)}；264 次留一范围 {fmt(c.loo_min)}–{fmt(c.loo_max)}。',
        f'- 相关差 Δr（AD−对照）={fmt(d.estimate)}，两组分别重抽的 95% CI {iv(d)}。在本队列、该主规格下，AD 的相关较弱；次级分析未并入主终点校正。',
        '',
        '## 验证、限制与交付',
        '',
        f'- 冻结 PLAN SHA256：{PLAN_SHA}。',
        f'- Python 与独立 R 公式复算通过：两组相关与 10,000 次组内重抽、596 次留一、主组间和 G1–G4 的 HC3/Holm2、S1–S4。逐项最大绝对差 {maxerr:.3g}。G5 再用原供体表核算。R 前两次因编码失败，日志保留；最终 Python/R 均退出 0。双实现自检不替代尚待进行的独立验收。',
        '- 结论限于 MSSM DLPFC 的作者抑制性神经元标签与病理组别；没有足够的 PMI、RIN 或技术批次信息进一步调整，不能推断 AD 病程变化、直接调控或因果。G5 未调整协变量。',
        '- 历史目录和源数据只读；关键输入哈希、三个历史目录的大小与修改时间清单及 research summary.md 哈希均与拟合前一致。暂不更新总研究记录。',
        '- 主要附件：PLAN.md、PLAN.sha256、run_models.py、verify_models.R、donor_baseline_summary.csv、primary_results.csv、sensitivity_results.csv、secondary_results.csv、loo_diagnostics.csv、implementation_review.json、checkpoint.json；另附诊断、重抽索引和 R 复算明细。未生成图表。',
    ]
    (B/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    cp=dict(state='completed_models_pending_independent_review',date=DATE,
            active_object='PsychAD MSSM DLPFC inhibitory neurons / ZNF335-ANKLE2',
            cohort={'donors':596,'AD':332,'Control':264,'nuclei':344503,'AD_both_zero_retained':1},
            last_confirmed_result='Both frozen primary endpoints meet their decision criteria; implementation self-check passed.',
            next_executable_action='Independently review the frozen plan, source provenance, analysis code and tables before accepting; only then update research summary.md.',
            acceptance_event='Independent review documented and approved; no update to canonical summary until that review.',
            input_paths=list(old['file_sha']),plan_sha256=PLAN_SHA,canonical_research_log='research summary.md',
            canonical_log_updated=False,protected_inputs_unchanged=True,review='implementation_review.json',
            primary_A={'n':332,'r':float(a.estimate),'CI95':[float(a.CI_low),float(a.CI_high)],'supports_positive':a_ok},
            primary_B={'n_AD':332,'n_Control':264,'supports_consistent_difference':b_ok,'direction':'down',
                       'log2FC':{k:float(b.loc[k,'estimate']) for k in GENES}},
            secondary={'AD_minus_Control_r':float(d.estimate),'CI95':[float(d.CI_low),float(d.CI_high)]},
            report='REPORT.md',artifact_manifest='artifact_sha256.json')
    dump(B/'checkpoint.json',cp)
    manifest={path.name:dict(bytes=path.stat().st_size,sha256=sha(path)) for path in sorted(B.iterdir())
              if path.is_file() and path.name not in {'artifact_sha256.json'}}
    dump(B/'artifact_sha256.json',manifest)
    assert js(B/'checkpoint.json')['state']==cp['state']
    assert js(B/'implementation_review.json')['state']==review['state']
    for name,m in js(B/'artifact_sha256.json').items():
        path=B/name
        assert sha(path)==m['sha256'] and path.stat().st_size==m['bytes'], name
    for name in ['PLAN.md','run_models.py','verify_models.R','REPORT.md']:
        assert (B/name).read_text(encoding='utf-8-sig').strip(), name
    print(f'{cp["state"]}; artifacts_reopened={len(manifest)}; max_R_python_diff={maxerr:.3g}')
    print(B)

if __name__=='__main__':
    main()

