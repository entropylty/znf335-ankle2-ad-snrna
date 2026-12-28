# PsychAD MSSM 抑制性神经元｜两基因正式统计方案

冻结日期：2026-11-27（亚洲/上海）；本版任何相关或差异拟合前锁定。仅用已验收的供体 pseudobulk（Census raw UMI）及现版作者病理 AD / 作者对照。固定 596 供体、344,503 位抑制性核（AD 332/181,652，Control 264/162,851），保留 AD 两目标均为 0 UMI 的 1 位供体。不以 UMI≥5 或 ≥10 纳入/排除，不做完整样本之外的非预设筛选。供体是独立单位；不插补，不跑全基因 DE、不作临床痴呆、特异性机制或因果断言。

## 基线与锁定测量
基线已按无关联/差异拟合方式核查，年龄中位数 AD 86 / Control 76，性别 217F/115M vs 118F/146M；逐供体 raw_sum 中位数 7,837,594 vs 9,841,336。主要混杂 age、sex、文库深度；assay 唯一且恒定，不作为模型列。未取得足够字段校正 PMI、RIN 或技术批次。阴性、零值、所有固定敏感性保留不按结果择优。

- ASSAY：作者 IN 细胞，标准 DLPFC，供体内 raw UMI 累加。分母是经精确坐标交叉核实的同版 raw_sum 的供体和。
- MEASUREMENT：对两基因分别计算 C=log2(1e6 × UMI / library_raw_sum + 0.5)。这是固定 CPM 标尺的低计数 prior，与历史 logCPM 相近但不是重新执行全基因 TMM/voom；不得用两基因和归一化，也不得直接相关原始计数。年龄（年）以全体均值中心化，sex 为 male=1、female=0；自然对数深度和核数各自用全体均值中心化。中心化不会改变所报告系数、相关与重抽样对象。
- 共同年龄支持窗口固定为两组经验第 5–95 百分位区间的交集（线性分位数，含端点）：AD [64.55,99.00]，Control [41.00,96.85]；交集 [64.55,96.85]，预计 AD 286、Control 171。只用于 S4/G4。非线性年龄统一自然三次样条 df=3（截距另列，两个内部结点 75、88 岁，边界 20、105 岁；等价于全体 1/3、2/3 分位数和范围）。

## A：AD 病例内两基因共表达（主，n=332）
各自表达量 C 做平均秩（并列取平均）；分别 OLS 投影去除截距、age、sex、log(library_raw_sum)，取两组残差 Pearson r，即本项目的部分 Spearman。协变量不做秩转换；双侧 P 用近似 t，df=n–rank(X)–1。病例内供体配对重抽 5,000 次，固定种子 2026112701，每次重排两基因并列秩再重新拟合；percentile 95% CI，至少 4,500 次可估计才发布 CI，计无效次数。本主终点唯一判定：95% CI 下限 >0 支持正相关；保留 P 即使与 CI 口径不同。逐一删除一位供体重排、重拟合，共 332 次，报告最小/最大 r 与完整表（非排除规则）。

- S1：各基因 Poisson 估计方程（quasi-Poisson 均值、log link，count ~ age + sex，offset=log(library_raw_sum)）；各自 Pearson 残差取平均秩后 Spearman，标准双侧 Spearman t 近似 P 仅作为描述，未传播 residual 模型估计误差。恒定 quasi 尺度不改变秩。用于检查共同分母影响，不声称排除全部测序混杂。
- S2：A 增加 log(n_inhibitory)；S3：A 把线性年龄换为自然样条 df=3；S4：A 限制在固定共同年龄窗。各报告 r、双侧 P，仅敏感性，不重复作主结论。

## B：病理 AD vs 作者对照，两个基因组间差异（主，AD 332 / Control 264）
两基因各自 quasi-Poisson 均值方程（Poisson IRLS log link），offset = log(各供体文库总 UMI)，设计为截距 + AD 指示(age/sex 相同条件下的 AD vs Control) + age + sex。采用异方差稳健 HC3：score_i=X_i(y_i−μ_i)，bread=(X′diag(μ)X)^−1，hat_i=μ_i X_i′bread X_i，meat=Σscore_i score_i′/(1−hat_i)^2；不再乘 quasi 标量离散度，使用 t(df=n−rank(X)) 的双侧 P 和 95% Wald-t 区间。必须收敛、设计满秩、df≥10、hat<1，否则留缺口，不临时换模型。报告系数/ln(2) 即 log2FC、区间、原始 P、固定 Holm2（两个基因均固定槽；如个别不可估计，以其 P=1 保留校正槽，原始 P 缺失），方向一致且两项 Holm2 均 <0.05 才称有一致同向差异。CI 不作多重校正，判定用 Holm2。A 与 B 不混入同一校正家族。

- G1：固定 C 上的 OLS HC3，设计 age + sex + AD；系数为调整后 logCPM 差，不冒充 count rate 精确倍数。
- G2：B 把年龄换为自然样条 df=3；G3：B 追加 log(n_inhibitory)；G4：B 限制在固定年龄窗。各报效应、95% CI、P，并单独给模型内 Holm2 作参考，不并入主家族。
- G5：每供体该目标的 positive_nuclei / n_inhibitory，分别按组报告供体比率中位数和 IQR，另报中位数差，不跨核当作重复、不作 P，仅描述。

## 次级
- Control 内部同 A 规格（n=264），独立种子 2026112702，5,000 次配对 bootstrap CI 与全部 264 次 LOO。
- Δr = 病例组 r − 对照组 r；两个队列独立供体重抽、按同一迭代号作差，percentile 95% CI（至少 4,500 次联合可估计）；CI 不跨 0 才提示组别关联强度不同。不使用主 P 或调整组均值去暗示 AD 特异性，不用简单 Fisher z 公式代替协变量重抽。

## 复核与发布
冻结 plan/输入 SHA；执行 Python；由独立 R 公式重算两组 r/P、5,000 次相同索引重抽/区间、所有 LOO、B/G1–G4 HC3、Holm2；比对可读 CSV，核查坐标/年龄窗口及历史文件未变。复算属于实施自检，人工独立验收仍待完成。输出后状态固定为 completed_models_pending_independent_review，不改 research summary.md、旧结果或原数据。
