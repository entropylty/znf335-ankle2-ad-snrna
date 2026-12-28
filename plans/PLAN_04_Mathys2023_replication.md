# Mathys 2023 · ROSMAP PFC IN | 2026-12-15 | v1 模型前锁定
仅读本地。先校验 PLAN.sha256、下列输入 SHA256、Colab 三文件回执，423 供体全矩阵原始整数列和及两行与 CSV 逐一相等；25 型加总回代，作者表精确匹配。源 RDS 只转录回执。路径相对本目录。唯一病例定义 Pathologic_diagnosis_of_AD=yes vs no。所有估计以供体为单位，不缩尾、不插补、不按基因检出筛人。
## A
≥20 IN 且完整 age_death 五档因子、msex 数值、pmi 连续、诊断（预期 231/185）。每基因 UMI log-link quasi-Poisson，offset ln library_raw_sum，截距+AD+上述三协变量。HC3 score/(1-h)，不再乘离散度，除 ln2 报 log2FC。全部普通回归均 HC3 双侧 t(n-rank)、95%名义CI，Holm2 两基因。判定顺序：两负且两过<.05 正式双降复现；两负且仅一过部分支持；否则逐基因看区间是否含零及预指定 PsychAD 点值（-0.096/-0.129），同时含两值为未判定，排除参考且偏向零或反向为该幅度实质性不复现；两者均排除且偏弱才整体判实质性不复现，混合或其他未判定并列明。非等效性检验。图用历史未舍入值。
每项另作Holm2，绝不替代A。S1 去pmi（232/185）；S2 OLS log2(CPM+1)；S3 加五类核占比省略VIP；S4 按重叠表 Mathys_Nature_2024 非空剔除全部48人中在分析集者；S5 仅唯一 batch 者加分类批次固定效应，记录多批归属。其余沿用A。
## B
AD、非AD各自，CPM平均秩对截距+年龄档+性别+pmi+ln库深残差的Pearson，另加S3；近似双侧t(df=n-rank(X)-1)。每组供体有放回重抽5000次（PCG64 20261215/16，组内两模型共用），重排秩、重拟合、百分位CI，逐供体LOO。秩亏用可估空间，失败不补。
## C
VIP SST PVALB LAMP5 PAX6 各自≥20核且协变量完整，使用各自库与计数拟合A，Holm10及基因内Holm5。堆叠五块全部系数分型，供体聚类CR1=G/(G-1)*(N-1)/(N-p)，原始score，检验五个AD斜率相等Wald χ²(4)，Holm2。固定组成：329699核合并核比例，按各块预测同一416人分别置AD=1/0的平均CPM，加权后log2比，固定人群与权重，聚类CR1 delta法、t(G-1)，Holm2。LOSO从全量逐型减去核/UMI/库，剩余重过≥20及完整门槛，Holm10。
## D
416人全矩阵，非恒定且检出≥20%排两基因。按均值log2(CPM+1)与非零率（参考池内分别标准化）欧氏最近100，平距按矩阵行序。两邻域有序笛卡尔积排同基因与反向重复，PCG64 20261215 无放回抽1000对。每个邻居均跑A，以-Z=-beta/HC3 SE、min(-Z1,-Z2)、B式部分秩相关（全体加AD，另列两组）严格小于观察值比例×100，单基因用各自100邻居，联合用1000对；非置换P。
## E
逐字复用历史PLAN与两份coverage交叉锁定（NUP358=RANBP2）：
- Nuclear_Envelope_BAF: BANF1 VRK1 VRK2 EMD TMPO LEMD2 LEMD3 LMNA LMNB1 LMNB2 LBR
- Nuclear_Pore_Transport: NUP50 NUP54 NUP58 NUP62 NUP85 NUP88 NUP93 NUP98 NUP107 NUP133 NUP153 NUP155 NUP160 NUP188 NUP205 NUP210 NUP214 NUP358 RAN RANGAP1 RANBP1 KPNB1 XPO1 RCC1
- GABAergic_Synapse: GAD1 GAD2 SLC32A1 SLC6A1 GABRA1 GABRB2 GABRG2 GABBR1 GABBR2 GPHN SLC38A1 SNAP25 STX1A VAMP2 SYT1 CPLX1
- E14_5: DYNC1LI2 GADD45GIP1 MAPKAPK5 RABGGTB STAM2 UBE2I VDAC2 ZRANB2
全体416主分析，AD/非AD分别敏感性。各层内log2(CPM+1)每基因样本Z，成员均值~截距+预测量+AD+年龄档+性别+pmi，组内去AD。缺失或常数只记录不补，前三覆盖≥80%，E14_5必须8/8。AxisScore为两基因Z均值不再缩放，另各自Z。每层每预测量前三程序Holm3，E14_5另列三预测量Holm3，均报告，单基因解释性。主认可限全体轴正向、Holm3<0.05且斜率严格百分位≥95。按历史方法各层排所有指定基因后非恒定有名基因，均值与检出率标准化欧氏最近100，顺序均匀抽取、套内不重复，每程序1000套，PCG64 20261215按全体/AD/非AD、上述程序与成员顺序连续，三个预测量共用。经验排名不是P。
## 验收
R 4.6.1 独读原表，复算A/S1–5、C分型/交互/标准化/LOSO、E主及组内回归；估计、SE、CI、P、校正、Wald等最大绝对差<1e-10。B/D与随机背景另存明细和自检。保留非支持。亚组、模型、程序非独立队列；主集与Mathys 2024不能重复计数，不推因果。
## inputs.sha256
da67e34718d7aed0382bcea6b18df6a520e2414df987ac7a8bf8956dbbb334f5  data/mathys2023_in_colab_receipt.json
9e946a7b8ac8a146ad922493aa7db0a9ebbfe755fe8fd755b6fd239ee2aaea5b  data/mathys2023_in_donor_celltype_counts.csv
a55d818c23c471e1a2016a902f326b41c308a2a7556875ef6c2880364852175e  data/mathys2023_in_donor_counts.csv
c931b4caef27c0e9e6c8ee40386923595cc94b07afbfef1fb5e55c57aad9197f  data/mathys2023_in_donor_pseudobulk_full.tsv.gz
5a94626f3a458994a51440ddca1b3e90d9365fa1461d0cb3240ac9e2c0e7d824  ../drylab_light_recon_v1_20261215/PLAN.md
b135d0ed4fbde4d8bd602ee6995c05f83433b2f1b32dd72997da17a3773e9992  ../drylab_light_recon_v1_20261215/module6_coverage.csv
428a2aaa581a83ea3694c93f2b84e2239ada1b3318926c58ebd54a49ab06113a  ../drylab_light_recon_v1_20261215/raw/individual_metadata_deidentified.tsv
fe4bf11259c99f38369ff25800735df723d8252408ead41173e7120a7d2978e8  ../drylab_light_recon_v1_20261215/raw/Inhibitory_neuron_subclass_assignment_PFC.xlsx
6af1b1b243ce07b3e217ae16006c9f874cbe3846962d0f9b545f87f762250859  ../drylab_light_recon_v1_20261215/raw/Study_Participant_Overlap_deidentified.csv
ee091032db81447c64e2271762ddf357583cf256d7aa3c9a89d81c2430e70fbc  ../drylab_light_recon_v1_20261215/raw/batch.tsv
61b2e25977d95995335ab606dbeb1460b1b277b95cf3669449f1c0cb1a5ccf79  ../PsychAD_celltype_and_subtype_v1_20261215/lineage_de_results.csv
e9796d7c858f460d565ff21818e61cc9061ed1d23385f59a30b816df656ad5d5  ../../research summary.md
