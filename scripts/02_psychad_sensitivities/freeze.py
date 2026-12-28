from pathlib import Path
import hashlib,json,csv
B=Path(__file__).resolve().parent;R=B.parents[1]
def h(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert not (B/'PLAN.sha256').exists()
m=json.loads((B/'metadata_review.json').read_text());assert (m['status'],m['mismatch'],m['rows'])==('PASS',0,344503)
with (B/'source_distribution.csv').open() as f: rr=list(csv.DictReader(f))
levels=sorted({r['Source'] for r in rr})
use=len(levels)>1 and all(s.strip() and s.lower() not in ('unknown','nan','none') for s in levels) and all(int(r['donors'])>0 for r in rr)
K=list(m['distribution']); ref='IN_PVALB'
sc=dict(subclasses=K,reference=ref,source=use,source_levels=levels,age_window=[64.55,96.85],caliper=1.0,min_pairs=30,
        B=5000,min_valid=4500,boot_seed=2026112801,thin_seeds=list(range(2026112820,2026112840)),cap_quantile=.25)
cfg=B/'frozen_design.json';cfg.write_text(json.dumps(sc,indent=2)+'\n')
paths=[R/'research summary.md',B/'donor_subclass_proportions.csv',B/'source_distribution.csv',B/'metadata_review.json']
for d,files in [('PsychAD_two_gene_models_v1_20261127',['PLAN.md','primary_results.csv','secondary_results.csv']),('PsychAD_two_gene_counts_v1_20261125',['donor_counts.csv','exact_cell_counts.npz']),('PsychAD_direct_crosswalk_v1_20261125',['verified_crosswalk.npz'])]:
    paths.extend(R/'results'/d/f for f in files)
inp={p.relative_to(R).as_posix():h(p) for p in paths}
(B/'frozen_inputs.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
plan=f"""# PsychAD MSSM 抑制性神经元敏感性方案（2026-11-28，分析前冻结）

主结论仍为 2026-11-27 广义 IN；不覆盖它。本版测试细胞组成和年龄/性别/测序深度可比性对两组相关差异及双基因组差异的影响；非因果。全部 596 位、344,503 核进入全队列任务，保留双零病例。ASSAY: 已验 Census 精确核 UMI → 供体；MEASUREMENT: log2(CPM+0.5)；只排名两个响应（平均秩），不排名协变量。每组设计 intercept + age + sex(M) + log(library)；协变量按该次输入中心化/尺度化，不改变投影。同组残差 Pearson 即部分 Spearman。df=n−rank−1；无可估模型留空。

组成：固定保留所有 7 类，不合并稀有类（即使中位<2%或零比率>10%，零值为观测）；固定参照 {ref}，其余 K−1 线性比例，不对单细胞求相关。报告全体/两组及每次回归的 SVD rank、scaled condition number、最小奇异值；满秩、至少 10 残差 df，condition≤1e8，否则不改分类或模型、标记不可估。事前仅元数据分布：{json.dumps(m['distribution'],ensure_ascii=False)}。Source 是来源，不是已知技术批次；绝不用 SubID_export_synapse。仅全体>1个非空类且每类两组均有供体才增加固定哑变量；本次 {use}；来源表独立归档。

A_subclass 与 Control_subclass 两组分别拟合，Δr=AD−Control；5000 独立组内供体重抽，rank 重算，2.5/97.5线性百分位，联合≥4500次有效。A 配对基线减校正（Δr_comp），同一重抽索引，报告原估计与区间；332 次逐人删除，对照也记录。合格 Source 重复同规格。B 采用 Poisson log-link 求 quasi-Poisson 均值方程，offset=ln实际文库；协变量 age+sex+组成（Source敏感性额外加入）；HC3 使用 μ 加权杠杆值和 (y−μ)/(1−h)，不再乘离散参数；用残差 df t 区间、双侧P及固定两基因 Holm2。

D1：用既有共同年龄窗[64.55,96.85]，性别精确层；对 age、ln(library)、ln(nuclei) 用两组合并窗内样本 SD 标准化；标准化欧式距离≤1.0，最大配对数优先、总距离最小，1:1不放回；输入按供体排序打破求解平局，优先最小代价。≥30对才拟合，否则不得改变卡尺。比较全队列、年龄窗及匹配；前两者组内独立重抽5000次，匹配用同一索引对重抽5000次；匹配固定不重做。匹配后 B 用相同 offset+age+sex HC3，匹配敏感性非因果；HC3未显式聚类配对。

D2：固定 20 种子 {sc['thin_seeds'][0]}–{sc['thin_seeds'][-1]}；D2-a 在匹配对内按较低深度/原深度设各供体 p；D2-b 封顶 AD 原始深度 P25（线性分位数后向下取整），低于封顶不抽。每核两个目标和剩余 UMI 三通道独立 Binomial，p=1 保留，按供体重新累加实现深度（不是预期值）；重新计算相关、差值及 D2-b B。只报20种子中位和范围，不称其为95% CI；拟合均保持原组，不筛双阳性。D2-b 使用 seed+100 与 D2-a 分流；配对目标只在期望上等深度。R 复核给定相同抽样索引、Python 已保存的逐种子稀释供体计数（不要求不同软件 RNG 同序列），重新拟合。诊断和不支持结果全部保留。

配置 SHA256 {h(cfg)}；输入清单 SHA256 {h(B/'frozen_inputs.json')}。不改 research summary.md 或既有文件。
"""
(B/'PLAN.md').write_text(plan,encoding='utf-8')
(B/'PLAN.sha256').write_text(h(B/'PLAN.md')+'  PLAN.md\n',encoding='ascii')
print('FROZEN',h(B/'PLAN.md'),sc,flush=True)
