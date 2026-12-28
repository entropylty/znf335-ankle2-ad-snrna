from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,shutil,datetime
B=Path(__file__).resolve().parent; O=B/'rexach_acceptance_20261211'; A=B/'psychad_transport_v2'
def load(p):return json.loads(p.read_text('utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,s):p.write_text(s,encoding='utf8')
def read(x):return pd.read_csv(O/('rexach2024_'+x+'.csv'))
plan=load(B/'plan_freeze_receipt.json');gate=load(O/'rexach2024_coverage_audit.json');rv=load(O/'rexach2024_R_validation.json')
assert sha(B/'PLAN.md')==plan['plan_sha256'] and sha(B.parents[1]/'research summary.md')=='66cdfbe832f712d6b5d1454d3b9560fa3509a529ccd0b9cd557a1689856459b0'
p=B/'REPORT.md'; orig=O/'REPORT_pre_acceptance.md'
assert sha(p)=='d05463f0e3d6af3edb2a27615b7187f4dc33e2704b6daf4a9e3887b120801f6c' and not orig.exists()
shutil.copyfile(p,orig); assert sha(orig)==sha(p)
d=read('all_models'); cor=read('coexp'); diag=read('model_diagnostics'); sites=read('site_overlap')
def mdrow(*x):return '| '+' | '.join(map(str,x))+' |\n'
def f(v,dig=3):return f'{v:.{dig}f}' if pd.notna(v) else '—'
def pv(v):return f'{v:.6g}' if pd.notna(v) else '—'
def ci(z):return '—' if pd.isna(z.estimate) else f'{z.estimate:+.3f} [{z.ci_low:+.3f}, {z.ci_high:+.3f}]'
def path(x):return 'rexach_acceptance_20261211/'+x
rep=f'''# 跨病种 Tauopathy｜Rexach 验收完成；PsychAD 暂停

2026-12-11（Asia/Shanghai）。**主线 B：覆盖审计、冻结建模、R 独立复算与森林图均已完成。主线 A：暂停，待明确恢复；未产生新的非 AD 计数或模型。** 本报告取代本目录旧阶段说明；[旧版快照]({path('REPORT_pre_acceptance.md')}) 保留。冻结 [PLAN.md](PLAN.md) SHA256 `{plan['plan_sha256']}` 未改。

## 1. 覆盖验收

对提取回执的两份输出逐一验 SHA256。从核级产物独立按文库重聚合：**39,002 核、101 条供体×脑区记录、350,897,733 全基因 UMI**；两目标 UMI、阳性核及全矩阵深度与供体表全部零差。核级目标计数为非负整数，行坐标唯一；全矩阵存储值的检查依赖原提取回执（本次未重下载 raw 矩阵）。门槛 ≥20 核后为 98 条、39 人，其中 24 人三区均过；年龄/性别在供体内一致，文库 S1 年龄、性别桥复核一致。

[逐供体覆盖]({path('rexach2024_per_record_coverage.csv')}) · [组级覆盖、零比例与深度完整 JSON]({path('rexach2024_coverage_audit.json')})。以下深度为过核门槛记录总 UMI；IQR 列为 Q1/中位数/Q3；最后一列深度是**逐实际核**的 UMI 中位数。

'''
rep+=mdrow('区域','组','过门槛 n','ZNF335 检出','ANKLE2 检出','双阳性 / 双零','总 UMI','记录深度 Q1/中位/Q3（百万）','单核深度中位','放行')+mdrow(*(['---']*10))
for k,v in gate['groups']['rexach'].items():
    rep+=mdrow(v['region'],v['group'],v['n'],*[f"{v['detect'][g]}/{v['n']} ({v['detect_fraction'][g]:.1%})" for g in ('ZNF335','ANKLE2')],f"{v['double_positive']} / {v['double_zero']}",f"{v['library_raw_sum_total']:,}",'/'.join(f(t/1e6) for t in v['library_raw_sum_q1_median_q3']),f"{v['per_nucleus_depth_q1_median_q3'][1]:,.0f}",'是' if v['released'] else '否')
rep+='''
**V1 AD 不放行：** ZNF335 检出 4/5 虽然达到 80%，但不足 5 位；仅描述。V1 Control 有一例双零，仍过覆盖门槛，按计划保留。INS 全部 36 位供体两基因均检出；BA4 全部 38 位供体亦均检出。没有按计数或深度回删供体。

## 2. INS 唯一主区：quasi-Poisson HC3

计数均值用 log-link 与 `ln(library_raw_sum)` offset；年龄、性别调整。效应是 log2 率比，双侧 95% Wald t CI（df=30），CI 本身未经多重校正。主对照用 Holm6，另列每对照 Holm2；两种直接差值另用 Holm4。

'''
rep+=mdrow('基因','对比','n1/n0','log₂FC [95% CI]','原始 P','Holm2','Holm6','Holm4')+mdrow(*(['---']*8))
for z in d[d.model.eq('primary')].itertuples():rep+=mdrow(z.gene,z.comparison,f'{z.n1}/{z.n0}',ci(z),pv(z.p),pv(z.p_holm2),pv(z.p_holm6),pv(z.p_holm4))
rep+='''
**冻结判定：未证伪“仅见于 AD”的双降假说，也不能支持双降只在 AD 出现。** INS 中 ANKLE2 在 AD 与 PiD-bvFTD 较 Control 降低，通过主 Holm6；PSP 同向，CI 上限低于 −0.10，但主 Holm6 P=0.0614，未过 0.05。两非 AD 组的 ZNF335 CI 都同时包含 0 和 −0.10，因此两组均无法判定预设幅度的双降。AD 自身也不是已证实的双降。四个直接比较均不支持 AD 与 PSP/PiD-bvFTD 有差异（不等于等效）；不能把单基因结果解释为 3R/4R 的病理效应或调控因果。

## 3. 敏感性、组内相关与独立复算

- BA4 两基因主规格所有病种对照及直接对比的 95% CI 含零。V1 除 AD 外通过门禁，可估 PSP/PiD-bvFTD 与 Control；这四项区域对比 CI 均含零。
- 三区完整 `group × region`、按 donor 聚类的 CR1 模型要求每组三区均有放行单元。因此排除 V1 未放行的 AD 及其交互，并保留其他组的所有合格记录，共 73 条、29 簇，t df=28；不对缺失 AD 区域效应外推。等权平均 ANKLE2：PSP −0.272 [−0.507, −0.037]、PiD-bvFTD −0.452 [−0.724, −0.181]（敏感性）。区域与化学方案共线；共享同批供体，不是独立复现。
- OLS-HC3 的 C=log₂(每百万 UMI+0.5) 是另一尺度，不作精确率比。INS ANKLE2 三组方向同主模型，AD 的 OLS CI 跨零；加入 site 后，INS 三组仍负，CI 均低于零。各地区放行组与对照在 PENN/UCSF 有共同中心，所有实际拟合均过秩/残差 df/条件数/收敛/杠杆门槛。
'''
rep+=f"- R 从供体计数重建设计、重新拟合与校正：130 槽位的 88 个可估结果逐项一致，42 个未估槽位一致。主区最大绝对差 `{rv['max_abs_core']:.3g}`；全模型 `{rv['max_abs_all']:.3g}`，低于 `1e−7`；12 项 Spearman 最大差 `{rv['max_abs_spearman']:.3g}`。\n\n"
rep+=mdrow('区域','AD r (n)','PSP r (n)','PiD-bvFTD r (n)','Control r (n)')+mdrow(*(['---']*5))
for g in ('INS','BA4','V1'):
    u=cor[cor.region.eq(g)].set_index('group'); rep+=mdrow(g,*[f"{u.loc[t,'r']:+.3f} ({int(u.loc[t,'n'])})" for t in ('AD','PSP','PiD-bvFTD','Control')])
rep+=f'''\n以上组内 Spearman 均仅描述，未用作因果或推断证据。\n\n[全模型结果 CSV]({path('rexach2024_all_models.csv')}) · [完整敏感性及缺口表]({path('SENSITIVITY_TABLES.md')}) · [模型诊断]({path('rexach2024_model_diagnostics.csv')}) · [site 列联表]({path('rexach2024_site_overlap.csv')}) · [R 数值复核]({path('rexach2024_R_validation.json')}) · [R 逐项差]({path('rexach2024_R_comparison.csv')}) · [森林图 PNG](rexach2024_tauopathy_forest.png) / [PDF](rexach2024_tauopathy_forest.pdf)\n\n## 4. 主线 A：暂停\n\n没有完整提取、覆盖或模型结果。新 Census 10 秒探针未打开数组；H5AD 64 KiB ETag/206 核查成功，但在 10 秒内未完成布局读取。已确认的风险是旧桥耗尽重试合成 502，双开和重复读放大成本；不据此认定源站宕机。下一次经授权先做带传输计数的布局/首批对照，不以 206 或本地缓存命中作为端到端验收。见 [技术诊断与脚本](PSYCHAD_TRANSPORT_DIAGNOSIS_20261211.md)。旧 checkpoint/supervisor 状态只作为历史；[当前执行 checkpoint]({path('checkpoint_20261211_acceptance.json')})。按本轮指令不修改 `research summary.md`。\n'''
ann='# Rexach 2024｜敏感性与全模型槽位\n\n下列 CI 为双侧 95%。区域和敏感性分析仅参考，未经主比较校正。每行按计划列两基因；横线为未估计。\n'
for (mod,reg),q in d[~d.model.eq('primary')].groupby(['model','region'],sort=False):
    ann+=f'\n## {mod} · {reg}\n\n'+mdrow('对比','ZNF335 [CI]','P','ANKLE2 [CI]','P','状态')+mdrow(*(['---']*6))
    for lab,v in q.groupby('comparison',sort=False):
        a,b=(v[v.gene.eq(g)].iloc[0] for g in ('ZNF335','ANKLE2')); ann+=mdrow(lab,ci(a),pv(a.p),ci(b),pv(b.p),a.status if a.status==b.status else a.status+' / '+b.status)
write(O/'SENSITIVITY_TABLES.md',ann); write(B/'REPORT.md',rep); assert (B/'REPORT.md').read_text('utf8')==rep
