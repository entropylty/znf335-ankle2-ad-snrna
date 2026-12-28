# 第二阶段 | 2026-12-15 | 结果前冻结
只读历史项目。外部 HTTP 实体按实际保存字节（含错误页、重定向正文）累计 <50,000,000；拒绝大矩阵、轨道和原始测序。检索索引只作导航，不用作定量。受阻/无法验证/缺数据记 UNAVAILABLE，不代填阴性。1–4 只描述，不赋新检验 P。
1. 以 427 唯一人、可链接 IN、公开且含义明确的病理分组及年龄/性别/PMI、各臂完整 ≥30 为 GO_COLAB_5GB 最低轻门槛，RIN/批次审计并列为后续模型限制。首选作者病理 AD_diagnosis，否则 NIA-Reagan high/intermediate vs low/not；分别审计 CERAD frequent/moderate vs sparse/none，Braak V–VI vs 0–II，cogdx 4/5 vs 1（临床不替代病理）；无可靠字典不猜；需另取受控字段 NEED_DUC，明确人数不足或无法链接 NO_GO。显式研究列取交集，汇总表互核，缺标签不推定。
2. UCSC/RefSeq NM_015114 负链 txEnd 为一基 TSS；BED 0 起半开，主启动子 ±1000 bp（含端点）。按来源确认 assembly；链块逐段转换并核对，报告 summit−TSS 基因组有符号距离、signalValue 降序最小名次、−log10 q 与 q；以最近 summit 的重叠峰为代表。WT 重叠且 ctrl 无为占位支持；突变无重叠或 signal ≤WT 一半为峰表层面丢失/减弱，不等于差异结合。鼠用 mm9 RefGene 对照同源启动子位置，无可靠链不称碱基保守。
3. 仅 ZNF335、ANKLE2，核对 KD/对照身份和重复；优先基因 TPM，其次 FPKM 或归一 CPM；log2[(KD均值+0.1)/(对照均值+0.1)]，自身下降才判目标是否同步下降，不检验。仅探查小于10MB的其他汇总。
4. 清点 In 亚型，PVALB、SST、VIP、LAMP5 顺序各取一份（同类按文件名排序，优先最接近类名；超预算跳过；若无标准名按公开标注、否则按名称排序取不同 In），上限20,000,000。hg38 经来源核对；同上启动子、转换后WT和本地峰分别相交 ≥1 bp；阳性 GAD1/GAD2 取 GENCODE v29 gene 边界 TSS，阴性预设 ANKLE2 TSS 基因组 +20 kb ±1 kb 核查非启动子，失败不换。至少一阳性命中且阴性不命中判 QC 通过。≥2 QC通过亚型启动子及人峰均命中才考虑下一阶段 PeakMatrix，仍需供体和病理可链接。开放不等于占位。
5. 本地 050126 xlsx README 指定 Gabitto 2024 MTG CPS 原尺度（不用全脑/尾状核）。83/83 唯一供体完整匹配，列出额外行。ZNF335、ANKLE2 各拟合 log link quasi-Poisson offset log(全基因 UMI)，CPS + age + sex + rin + pmi，HC3 用加权杠杆及计数残差 sandwich；输出 log2FC/单位 CPS。敏感性 OLS log2(CPM+1)；两模型另加9比例（最后一类为参照）。双侧 t 残差df，95%CI，主 Holm2 <.05 且负为下降支持，敏感性各自 Holm2 不救主结果。
6. 固定机制子集（外部通路概念手工选取，非整库富集，不含两轴基因），不根据相关或表达更换：
- Nuclear_Envelope_BAF: BANF1 VRK1 VRK2 EMD TMPO LEMD2 LEMD3 LMNA LMNB1 LMNB2 LBR
- Nuclear_Pore_Transport: NUP50 NUP54 NUP58 NUP62 NUP85 NUP88 NUP93 NUP98 NUP107 NUP133 NUP153 NUP155 NUP160 NUP188 NUP205 NUP210 NUP214 NUP358 RAN RANGAP1 RANBP1 KPNB1 XPO1 RCC1
- GABAergic_Synapse: GAD1 GAD2 SLC32A1 SLC6A1 GABRA1 GABRB2 GABRG2 GABBR1 GABBR2 GPHN SLC38A1 SNAP25 STX1A VAMP2 SYT1 CPLX1
- E14_5: DYNC1LI2 GADD45GIP1 MAPKAPK5 RABGGTB STAM2 UBE2I VDAC2 ZRANB2

依据：Reactome R-HSA-2995383（BAF、LEM、lamina 与激酶），R-HSA-157689（NPC）加经典 Ran 循环和进出口受体；KEGG hsa04727/hsa04721（GABA 合成、转运、受体及囊泡释放）；E14.5 为项目指定双抗体剩余集。NUP358 正式名 RANBP2；同名多ID加总，缺失/常数记录不补，机制覆盖≥80%，E14.5 必须8/8。
MTG 83 与 PFC GSE183068 primary 44 分开；各供体 log2(CPM+1)，按队列每基因样本 Z，程序为成员 Z 均值，AxisScore=(Z_ZNF335+Z_ANKLE2)/2，不再缩放。OLS HC3 双侧 t，MTG 调 age/sex/rin/pmi/log library，PFC 调 age/sex/genotype/log library（沿用已有设计）。三程序对轴主检验每队列 Holm3，单基因各自 Holm3 解释性；E14.5 只对 ZNF335，双队列 Holm2。均预期正，校正<.05 且正向经验百分位≥95才称特异支持；双队列均过才称一致支持。
背景：队列内排除所有指定基因，非恒定有符号基因；每成员按均值 log2(CPM+1) 和供体检出率（count>0）各自标准化后欧氏最近100，顺序均匀抽样不重复，1000套/程序/队列（numpy default_rng 20261215，MTG后PFC，按上列顺序），每套同模型；百分位=100×背景斜率严格小于观察斜率的比例，另报加一上尾 P，无另选尾。保存匹配诊断与背景。
5–6 Python 与 R 独立重建主回归，beta/HC3 SE/CI/P/Holm 最大绝对差 <1e−10。无伪重复；关联非机制，横断面非纵向。