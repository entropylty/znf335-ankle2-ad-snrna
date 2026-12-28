from gate import *
from pathlib import Path
def read(k):return pd.read_csv('mathys2023_'+k+'.csv')
A=read('primary_de');B=read('coexpression');C=read('subclass_de');H=read('subclass_heterogeneity');S=read('subclass_standardization');LO=read('subclass_loso')
D=read('background_specificity');E=read('mechanism_programs')
sc=json.loads(P('SELF_CHECK.json').read_text(encoding='utf8'))
assert sc['status']=='PASS' and '实质性' in sc['decision']
def table(z,cols=''):
 if cols:z=z[cols.split()]
 def show(x):
  if isinstance(x,float):return f'{x:.5g}'
  return str(x)
 return '\n'+'| '+' | '.join(z.columns)+' |\n'+'|---'*len(z.columns)+'|\n'+'\n'.join('| '+' | '.join(map(show,row))+' |' for row in z.itertuples(index=False,name=None))+'\n'
report=f"""# Mathys 2023 ROSMAP：前额叶抑制性神经元外部复现

2026-12-15 · 本地同步分析 · [锁定方案](PLAN.md) · [输入哈希](inputs.sha256) · [验收](SELF_CHECK.json) · [矢量图](mathys2023_in_replication_summary.pdf)

**结论：组内正共表达得到支持，PsychAD 量级的双降没有复现。核孔运输与轴正相关，但没有通过表达匹配背景的特异性门槛。** 全体轴检验仅 GABAergic_Synapse 同时达标。三个问题的判定互不替代。

![四面板](mathys2023_in_replication_summary.png)

## 输入与样本流程

- 427 人元数据 → 有 IN 核 423 人（329,699 核）→ ≥20 核 417 人（232/185）→ 缺 PMI 排除 1 名病理 AD → 416 人（231/185，328,596 核）。病理非 AD 不是临床健康对照。年龄为原五档，pmi 按原值，未引入 race、其他诊断或按结果更换分组。
- 33,538 × 423 原始非负整数矩阵：库总量、ZNF335、ANKLE2 对 CSV 的最大绝对差各 0；≥20 核检出率 100% / 99.52%。25 个细型按原表一对一映射，10,034 条已观察供体×细型记录，未出现的组合计零，329,699/329,699 核映射，未匹配 0，加总与供体表一致。见 [输入核验](input_QC.json)、[供体审计](donor_audit.csv)、[映射](mapping.csv)。5.59 GB 源 RDS 仅依赖 Colab 回执，未在本机重读；三份衍生产物重新对照回执 SHA256。
- 48 名 Mathys 2024 供体全部在 A；S4 全剔后与该表重叠为 0。480 run / 15 批次，2 run 缺 ID，余下可识别 427 人，377 人单批、49 人双批、1 人三批。主集有 50 人多批，S5 只纳入其余 366 人、14 个实际批次。未推定缺失归属。
- 比较对象为既有 PsychAD IN（596 人，332/264）：原始 log2FC 分别 −0.09623 和 −0.12950。这里的独立性指与 PsychAD 不同的研究来源，不表示做过两个库间逐人身份核对。与 Mathys 2024 或嵌套研究不能作为完全独立样本累加。

## A｜{sc['decision']}

[主表](mathys2023_primary_de.csv)。主模型原始 UMI、log 链接 quasi-Poisson、ln 库总量 offset；截距、病理 AD、年龄档、msex、pmi。HC3、不重复乘离散系数，双侧残差自由度 t。各模型两基因内 Holm2；lo/hi 均为未校正 95% CI。除 S2 为 log2(CPM+1) 的 OLS 差外，beta 是 log2FC。
{table(A)}
两基因点估计均负，均未过 Holm2。两区间均含 0，但下界 −0.09483 / −0.07983 均高于预设参考 −0.096 / −0.129，按冻结规则不支持原幅度。ZNF335 仅差约 0.00117，边界很近。参考值也有抽样误差；这并非两队列差异检验，也不能排除较小下降或证明无效应。

S1 去 PMI；S2 更换响应尺度；S3 加五类核占比（省略 VIP）；S4 去重；S5 单批子集加批次因子。S3 两点估计转为微正，无显著证据；S4 两者仍负且不显著，ZNF335 区间覆盖参考幅度，不能把主集的精度判断照搬到去重子集。其他敏感性也未给出双降支持。

## B｜两组内均正相关

[共表达](mathys2023_coexpression.csv) · [抽样结果与 LOO 顺序](coexpression_draws.npz)。按 CPM 平均秩，分别对年龄档、性别、pmi、ln 库深残差化；S3 另加组成。供体 bootstrap 每组 5,000 次、每次重新排秩拟合，百分位区间，P 为近似 t，非主终点。
{table(B)}
组成调整降低相关但各区间下界仍大于 0，逐一留出不改变符号。两组都存在不等于 AD 特异，也没有检验组间相关差异。

## C｜亚类与组成

[亚类 DE](mathys2023_subclass_de.csv) 每类独立过 ≥20 核门槛，使用亚类计数与库深。10 项均未过 Holm10 或基因内 Holm5。PAX6 仅 131 人，杠杆值较高、区间宽。
{table(C)}
[聚类异质性](mathys2023_subclass_heterogeneity.csv)：1,702 条供体×亚类观测来自 408 人。分块全交互、供体 CR1 全局检验，均未检出差异，不等同于效应相等。
{table(H)}
[标准化](mathys2023_subclass_standardization.csv)：按 329,699 核的固定比例（VIP/SST/PVALB/LAMP5/PAX6 为 33.92/22.22/26.69/15.15/2.03%），同一 416 人协变量分布预测两状态后汇总，聚类 delta 区间条件于固定人群和权重。[各块预测](mathys2023_fixed_predictions.csv)。
{table(S)}
[LOSO](mathys2023_subclass_loso.csv) 逐类扣除后重新判定剩余核数；10 项方向均负、均未显著。
{table(LO,'model gene n AD nonAD beta SE lo hi P Holm10')}

## D｜匹配背景

全部 33,538 基因中，去轴基因、非常数且检出 ≥20% 共 25,803 个。以平均 log2(CPM+1) 和检出率的标准化欧氏距离各取最近 100；合并去重得 180 个参考基因，全部同 A 计数模型。1,000 对不重复且对内不同基因。−Z 指负的 HC3 t 统计量，越大越偏下调，Tdual 取二者较小值。全体相关额外调 AD。百分位为严格低于观测的比例，不是置换 P，邻域和配对共享基因。
{table(D)}
联合下调接近背景中位数。组内相关虽显著，但在此参照中不极端。[汇总](mathys2023_background_specificity.csv) · [邻域](mathys2023_D_matching.csv) · [全匹配池模型](mathys2023_D_fits.csv) · [逐对统计](mathys2023_D_pairs.csv)

## E｜冻结程序外部验证

[程序结果](mathys2023_mechanism_programs.csv) · [全成员可用性](mathys2023_E_coverage.csv) · [匹配明细](mathys2023_E_matching.csv) · [12,000 套逐套成员及 36,000 斜率](E_background.csv.gz)。历史 PLAN 与 MTG/PFC 名单双重核对，NUP358 对应 RANBP2。核膜 11/11、核孔 23/24、GABA 16/16、E14.5 8/8。NUP62 在 423 人矩阵总 UMI 为 0，保留在冻结清单，无法做 Z，按既定覆盖规则不补位。没有按效果选基因。

各层内按 log2(CPM+1) 样本 Z 均值计分，AxisScore 是两基因 Z 均值；OLS HC3，调年龄档、性别、pmi，全体另调 AD。每层、每预测量前三程序独立 Holm3，E14.5 三预测量另成 Holm3；不同于历史 E14.5 双队列 Holm2。dual_gate 表示该行正斜率、Holm3<0.05 且 ≥95 百分位；仅全体 AxisScore 作主要外部判定。
{table(E[E.predictor=='AxisScore'],'group program n members beta SE lo hi P Holm3 percentile dual_gate')}
核孔运输：全体 76.1，AD 83.7，非 AD 45.9，均未双达标。全体 ZNF335 单独预测几乎为零，ANKLE2 关联较强但第 89.4 百分位，也未双达标。核膜及 E14.5 全体轴同样未达特异标准。非 AD E14.5 轴恰为 95.0，仅组内敏感性。GABA 全体及两组轴均双达标；单基因全体仅 ZNF335 对 GABA 双达标。匹配并不完美：例如全体 SYT1 表达均值 11.72，邻居中位 10.55；程序分数也可能反映细胞身份、组成或共同技术变化。不能把匹配排名当作功能实验、直接调控或因果证据。

### 单基因解释性回归
{table(E[E.predictor!='AxisScore'],'group program predictor beta SE lo hi P Holm3 percentile dual_gate')}

## 验收及追溯

[独立 R 脚本](independent_verify.R) 在读取 Python 结果前独立读取原始输入并拟合，A/S、C（含固定组成）、E 全层共 {sc['R_models']} 个模型/统计项、{sc['R_values']} 个数值；[逐项差异](crosscheck_python_vs_R.csv) 最大 {sc['max_abs_diff']:.4g}。B bootstrap、D、E 随机集合不计入 R 核对；Python 另复算相关矩阵、所有背景排名及 36,000 个程序背景斜率，残差法最大差 {sc['E_background_FWL_max_abs_diff']:.3g}。图 [PNG](mathys2023_in_replication_summary.png) / PDF 双重文本边界审查 0 碰撞、0 越界，最小 9 pt。

冻结脚本仅供记录，不在已有计划上执行。正式前台入口 python run.py；[执行记录](execution.json) 保留预检与修正。PLAN SHA256：{sc['plan']}。文件清单 [artifact_sha256.json](artifact_sha256.json) 不含自身；历史文件及 research summary.md 均只读，等待用户审查后手工更新。
"""
P('REPORT.md').write_text(report,encoding='utf8')
print('REPORT',len(report),sha('REPORT.md'))
