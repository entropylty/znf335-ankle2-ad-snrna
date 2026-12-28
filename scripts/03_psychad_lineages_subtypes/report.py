from audit import *
def read(s):return pd.read_csv(s+'.csv',float_precision='round_trip')
def fmt(x):return f'{x:.4g}'
def ci(r,e='log2FC'):
 return f'{r[e]:+.3f} [{r.CI_low:+.3f}, {r.CI_high:+.3f}]'
out=[]
def say(t):out.append(t.strip()+'\n')
def table(head,rows):
 def line(r):return '| '+' | '.join(map(str,r))+' |'
 say('\n'.join([line(head.split()),line(['---']*len(head.split()))]+[line(r) for r in rows]))
say("""# PsychAD MSSM DLPFC｜跨谱系交互与抑制性神经元亚型定位

2026-12-15 · 596 位冻结供体（332 病理 AD / 264 作者对照）· ZNF335 与 ANKLE2

**结论：有证据支持 ANKLE2 在 IN 中比 Micro 降幅更大，没有证据把双基因下降限定在 IN 或某个 IN 亚型。** 四个主交互中仅 ANKLE2 的 IN−Micro 通过 Holm4。Micro 的配对估计为 −0.014，非反向升高。两基因在 EN 也下降；IN−EN 未通过主检验。七亚型的 14 个点估计均为负；SST 在主模型内双降，但两项全局异质性均未通过，且 ZNF335 的 SST 结果依赖模型尺度。固定组成与逐一剔除均保留广义 IN 双降。

![效应、配对交互、亚型与组成敏感性](psychad_celltype_and_subtype_summary.png)

## 数据与分析约定

- 同版 Census 2025-11-17，10 个谱系共 2,486,206 核。按本地回执核对三份数据 SHA256。IN 逐核坐标与行号各自唯一，重汇总与当前两层计数完全匹配；11 月 25 日 596 人 IN 原表的分组、年龄、性别、核数、UMI、阳性核数和深度、11 月 28 日 596×7 核数均零差异。未重新下载或重新注释。Micro 为来源注释中的小胶质细胞，不混入 PVM、Adaptive；不推断注释绝对纯度。
- 统计单位是供体。无核组合不进入模型；每供体每类型至少 20 核，未达不合并，不按基因表达筛人。表中总核为门槛前，人数和两基因均检出比例按合格供体统计；各基因检出率与文库深度另见两份 coverage_audit.csv。
- 主模型为 log 链接 quasi-Poisson，原始 UMI，ln(文库 UMI) 偏置，AD、年龄、性别；用 Poisson 均值方程与经验稳健方差，不另乘离散参数。单类 HC3 与 t(n−4)，AD 系数除 ln2。OLS 列为 log2(CPM+1) 的调整均值差而非原尺度倍数。双侧 α=0.05，区间均为单项 95% CI；各敏感性模型分别校正，不能替代主分析。
""")
def cov(prefix):
 x=read(prefix+'_coverage_audit')
 table('类型 总核 AD≥20 对照≥20 双检出 中位深度',[[r.iloc[0],f'{r.total_nuclei:,}',r.n_AD_ge20,r.n_Ctrl_ge20,f'{r.both_detect_ge20:.2%}',f'{r.median_depth_ge20:,.1f}'] for _,r in x.iterrows()])
def de_table(prefix,sub):
 x=read(prefix+'_de_results')
 q=x[x.model=='QP_HC3'];o=x[x.model=='OLS_HC3'].reset_index(drop=True)
 h='Holm14' if sub else 'Holm12'
 table('类型 基因 log2FC[CI] P '+h+(' Holm7' if sub else '')+' OLS差 OLS校正P',[[r.iloc[0],r.gene,ci(r),fmt(r.P),fmt(r[h])]+([fmt(r.Holm7)] if sub else [])+[f'{o.log2FC[i]:+.3f}',fmt(o[h][i])] for i,r in q.iterrows()])
say('## A｜跨谱系比较')
cov(P[0])
say('### 正式交互：同一批供体的 AD 效应差\n\n每对仅纳入共同合格者。按细胞类型分别拟合截距、AD、年龄、性别，在供体内合计得分并保留跨类型协方差。CR1 乘 G/(G−1) × (N−1)/(N−p)，G 为供体数、N 为堆叠行数、p 为设计列数。t(G−1)。Δβ 为 IN 减对方，负值代表 IN 中 AD 对比更负。前四项 Holm4，后六项 Holm6。')
inter=read('lineage_interaction_results')
main=inter.iloc[:10]
def adj(r):return fmt(r.Holm4 if r.other in ['EN','Micro'] else r.Holm6)
table('对方 基因 配对n INβ 对方β Δβ[CI] 聚类SE P HolmP',[[r.other,r.gene,r.n,f'{r.beta_IN:+.3f}',f'{r.beta_other:+.3f}',ci(r,'delta_beta'),f'{r.SE:.4f}',fmt(r.P),adj(r)] for _,r in main.iterrows()])
say('### 两种敏感性\n\n六类共同合格 567 人（318 AD / 249 对照），仍按各对堆叠。配对 OLS 用原各对合格供体的表达差回归。')
table('对方 基因 六类共同Δ[CI] HolmP 配对OLS差[CI] HolmP',[[r.other,r.gene,ci(r,'delta_beta'),adj(r),ci(t,'delta_beta'),adj(t)] for (_,r),(_,t) in zip(inter.iloc[10:20].iterrows(),inter.iloc[20:].iterrows())])
say('两种敏感性均支持 ANKLE2 的 IN−Micro、IN−Astro、IN−Oligo 及 ZNF335 的 IN−Oligo。对 EN 的两项配对 OLS 虽名义显著，Holm4 均为 0.0642。共用供体的敏感性结果不是独立重复。')
say('### 分谱系差异\n\n谱系 DE 附 Holm12，不用于判定交互。IN 的历史 Holm2 另列入 CSV。与 2026-11-27 B_primary 比较，样本量、自由度、估计、SE、区间、P 和 Holm2 的最大绝对差为 %.3g（数值容差内复现，非文本逐位相同）。'%read('historical_IN_check').abs_diff.max())
de_table(P[0],False)
say('主计数模型中 IN、EN 双基因均通过 Holm12。EN 的 ZNF335 在 OLS 中方向相同但未过 Holm12。Micro 两项区间跨零，不等于证明无效应。没有显著反向升高证据。')
say('## B｜七个 IN 亚型')
cov(P[1])
say('### 亚型内差异')
de_table(P[1],True)
say('Holm14 下，ZNF335 仅 SST 通过，ANKLE2 在 LAMP5_RELN、PVALB、SST、VIP 通过。Holm7 下 ANKLE2 七型均通过；不据此改写 Holm14。OLS 中 ZNF335 无一通过 Holm14（SST 差 −0.054，P=0.335），ANKLE2 另有 ADARB2 通过。亚型内显著不代表亚型间有差异。')
het=read('in_subclass_heterogeneity')
say('### AD × 亚型：正式异质性\n\n七块饱和设计纳入至少一个亚型合格的 579 人，共 3,215 个供体×亚型观测；全局联合 Wald 检验六个独立斜率差。另有 17 人无合格亚型，未进入七块模型。不同亚型的供体覆盖不同，聚类修正相关性，不能消除覆盖选择偏差。')
table('基因 Waldχ² df P Holm2',[[r.gene,f'{r.Wald:.4f}',r.df,fmt(r.P),fmt(r.Holm2)] for _,r in het.iloc[:2].iterrows()])
table('预设对比 基因 Δβ[CI] P Holm4',[[r.contrast,r.gene,ci(r,'delta_beta'),fmt(r.P),fmt(r.Holm4)] for _,r in het.iloc[2:6].iterrows()])
say('other6 指其余六条 AD 斜率的等权均值。补充 11 个去重逐对对比×2 基因的 Holm22 均为 1。没有证据支持 SST 或 PVALB 降得更强；未检出不等于等效。')
say('### 固定组成与逐亚型剔除\n\n固定权重取全部 IN 核的合并亚型比例。每型只用过门槛者拟合，在 596 人相同年龄、性别分布下分别预测两组 CPM，先加权平均再取 log2 比。按组分层、按人联动七型重抽 5,000 次，重拟合并保持目标分布及权重不变。区间条件于该目标；对无覆盖者的预测依赖外推。权重、分型预测见 standardization_weights_predictions.csv。')
mix=read('in_subclass_standardization_and_loso')
table('基因 AD预测CPM 对照预测CPM 标准化log2FC[bootstrapCI]',[[r.gene,f'{r.AD_CPM:.3f}',f'{r.Control_CPM:.3f}',ci(r)] for _,r in mix.iloc[:2].iterrows()])
say('LOSO 从逐核表删除指定亚型，按剩余全部 IN 核重新计算文库及计数，重新应用广义 IN ≥20 核门槛。')
table('剔除 合格人数 ZNF335[CI] Holm14 ANKLE2[CI] Holm14',[[r.omitted,int(r.n),ci(r),fmt(r.Holm14),ci(t),fmt(t.Holm14)] for (_,r),(_,t) in zip(mix.iloc[2::2].iterrows(),mix.iloc[3::2].iterrows())])
say('7 次剔除后两基因均负，14 个区间上限均低于零且全部通过 Holm14。没有一个亚型是观察到双降的必要条件。标准化不等于因果中介分解，也不排除更细状态构成或文库组成的影响。')
say('## 组内部分 Spearman\n\n各层对两基因 CPM 取平均秩，分别回归年龄、性别、ln 文库深度后取残差相关。每层供体重抽 5,000 次并重新排秩；LOO 每次删一人再估计。P 为描述性近似值，未检验两组相关差异。')
for prefix in P:
 x=read(prefix+'_coexpression_results')
 def loo(r):return f'{r.LOO_min:.3f}–{r.LOO_max:.3f}'
 table('类型 AD_r[CI] AD_LOO 对照_r[CI] 对照_LOO',[[r.iloc[0],ci(r,'r'),loo(r),ci(t,'r'),loo(t)] for (_,r),(_,t) in zip(x.iloc[::2].iterrows(),x.iloc[1::2].iterrows())])
say('IN 与 EN 的两组均呈正相关。Micro 的 AD 组、PVALB_CHC 的两组及 LAMP5_RELN 的对照组区间跨零。LOO 与重抽区间回答的问题不同，不能因留一均为正就忽略区间跨零。')
cross=read('crosscheck_python_vs_R')
say(f"""## 复核与边界

- 本机 R 4.6.1，sandwich 3.1-3。independent_verify.R 独立读取原始表，glm/quasipoisson + vcovHC/VCOV 聚类（vcovCL，HC1 且 cadjust=TRUE），用相邻差矩阵检验全局斜率，逐核重建 LOSO。Python 先分块求解再按供体对齐得分，R 直接拟合堆叠设计。R 仅在完成估计后读取 Python 输出。124 项模型/检验、{len(cross):,} 个数值，最大绝对差 {cross.abs_diff.max():.4g}，低于 1e−10。交叉复算覆盖两类 DE、全部谱系交互及敏感性、亚型全局和对比、LOSO；**不含**固定组成及相关重抽样，后两者由 Python 复核保存的抽样分布。
- [方案](PLAN.md) SHA256：{plan}。在本目录以前台方式运行 python -B run.py（本机策略拒绝直接启动 run.ps1，PSSecurityException，未进入脚本、无子进程退出码；未更改系统策略），执行记录见 execution.json；数值核对见 crosscheck_python_vs_R.csv、historical_IN_check.csv。bootstrap_draws.npz 保存 26 个分层相关与 2 个标准化效应各 5,000 个抽样值。图中实心点按各面板冻结校正族判定，叉号为未做 Holm 检验的固定组成估计。
- 此为同一批人脑 DLPFC 样本的病理分组关联，不是临床诊断效应、绝对表达、直接转录调控或疾病特异因果证据。共享供体、细胞状态和测量误差均限制解释。未改变历史结果或 research summary.md，待用户审查后统一登记。""")
Path('REPORT.md').write_text('\n'.join(out),encoding='utf8')
print('Report complete',len(out))