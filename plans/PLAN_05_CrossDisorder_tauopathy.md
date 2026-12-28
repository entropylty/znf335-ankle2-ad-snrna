# 跨病种 Tauopathy 双主线｜分析前冻结方案 v1

冻结日期 2026-12-11（用户日期，Asia/Shanghai）。只读三个计划/元数据参考；冻结前不读取目标计数。假设：非 AD 可有同向双降；Tau 病理组可能有差异。供体为分析单位，共表达和差异独立报告。禁止改历史、原数据、research summary.md。

## 测量、矩阵与门禁
A 作者 IN、MSSM DLPFC、10x v3、≥20 核，纯作者 AD 332、作者 Control 264、纯 tauopathy 29、LBD 32、VaD 27、FTD 10；排除所有复合标签。B H5AD raw.X：提取全部 39,002 inhibitory interneuron 核，汇总到 101 条供体×区（98 条≥20核）；精确 S1 年龄和 site 按文库桥，不插补。两基因 ENSG00000198026、ENSG00000176915；逐核存储值验非负整数、坐标及全基因行和；核/供体计数守恒；同版 library_raw_sum 不用 obs/n_counts 或归一化 X 替代。A 可用同版 H5AD 以全参照逐供体零差交叉验 Census（核数、两基因计数/检出核、深度、年龄/性别）；仅零差时复用，留 SHA256。
按组留检出人数/比例、双检出/双零、每基因零百分比、总及中位/IQR 文库深度和每核有效深度。达到核门槛的双零和所有其他供体都保留，不以计数或深度筛人。放行每基因检出供体 ≥5 且 ≥80%，所有合格记录深度>0、年龄/性别完整，要求结构/整数性通过。否则该组降描述，固定校正槽以 P=1 占位，剩余合格组照原规格；Control 不放行则无该区对照模型。模型须满秩、残差 df≥10、缩放条件数≤1e8、收敛、杠杆<1。
ASSAY=两目标及全基因原始 UMI 汇总；MEASUREMENT C=log2(1e6×UMI/library_raw_sum+0.5)。年龄在线性模型中中心化，sex male=1。所有 Wald CI 双侧95%，用残差 df t；CI 不冒作校正，保留原始 P，敏感性只作参考。

## A｜五组主设计
A1：每基因同一多组 quasi-Poisson 均值（Poisson log-link IRLS），offset=ln(library_raw_sum)，截距+组（Control 基准）+age+sex；HC3 bread=(X' W X)^−1，W=diag(mu)，score_i=x_i(y_i−mu_i)/(1−h_i)，h_i=mu_i x_i'bread x_i；不乘额外离散度。log2FC、SE 除 ln(2)。tauopathy/LBD/VaD vs Control 各 Holm2、共同六槽 Holm6；AD vs Control 另列 Holm2；独立六槽：AD−tauopathy、AD−LBD、AD−VaD，同拟合线性对比协方差，HC3、95% CI、Holm6。不能以“显著 vs 不显著”替代检验。FTD 仅描述/森林图探索（独立 FTD+Control 模型、无主 P 家族）。
A2：固定 tauopathy、LBD、VaD、AD、Control；在各组将两 C 分别取平均秩，投影去除截距、age、sex、ln(library_raw_sum) 后残差 Pearson r（不给协变量排名）；近似 t df=n−rank−1。固定种子按上述顺序 2026121101–05，供体配对重抽 5,000 次，重排秩重拟合，≥4,500 次可估才报线性 percentile CI；全部逐人删除重算及范围。CI 下限>0才标记正相关支持。
敏感性：七个作者 IN subclass，参照 IN_PVALB、纳其余六个线性比例（零是观测），报告 SVD 秩、缩放条件数和最小奇异值；公共年龄窗取五个主组各自固定元数据第5–95经验百分位（线性）区间的含端点交集。这两项分别复算 A1/A2，A2 相同 bootstrap/LOO 规格且种子分别+100/+200。另拟合 C ~ group+age+sex 的 OLS-HC3 重做 A1 对比，不冒作精确计数率倍数。

## B｜Rexach et al. Cell 2024
唯一主区 INS：岛叶为联合/边缘相关皮层、非 DLPFC；同区同化学方案；10x v3 及 21,795 IN 核 vs BA4 10x v2 12,844 核，技术上减少核级稀疏，不等于增加独立供体，INS Control=8、AD=10、PSP=10、PiD-bvFTD=8。BA4（Control=10）与 V1 仅区域敏感性/描述。PSP 为4R、PiD-bvFTD 为3R，AD 混合3R/4R，不泛化至 FTD。
各区拟合 A1 均值/HC3 规格（本区 Control、S1 精确年龄、sex），估计 AD/PSP/PiD-bvFTD vs Control 及 AD−PSP/AD−PiD-bvFTD；INS 主项 Holm6（亦列 Holm2），直接对比独立 Holm4。敏感性 C 上 OLS-HC3；加 site 固定效应 quasi-Poisson（每病种与 Control 至少一个共同中心，须同时通过模型门槛；不支持则报告中心列联与原因）。各区各病种内 C 的普通 Spearman r 仅描述（INS/BA4 8–10，V1 5–7），无推断。
联合三地区：group*region+age+sex，offset 同上；按 donor_id 合计未调整 score，CR1 乘 G/(G−1)×(N−1)/(N−p)，t df=G−1，至少 20 供体簇；报告区内相同的五种对比和三个区等权平均的线性对比。donor_id 的年龄/性别/疾病必须恒定；chemistry 与 region 完全共线、不单独纳入；三区不是三次独立复现。

## 冻结判定与复核
最小有意义降幅固定 −0.10 log2FC（率约降6.7%）。任一放行非 AD 主组两基因均负、95% CI 上限均<0且 Holm6 两项均<0.05，则证伪“仅见于 AD”（另列效果是否达到界值）。任一目标 CI 同含 0 与 −0.10，该组针对 AD 量级降幅未判定；CI 下限>−0.10 可对该目标排除预设降幅。只有所有预定非 AD 主比较均排除达到界值的双降且没有门禁缺口时，可说仅在所测情境未检见该量级双降，绝不说普遍 AD 特异。直接组间检验独立解释；标签不是主次病理，观察性关联非调控或因果。
先计划与 SHA、再逐核/供体门禁、后建模。Rscript 及适用包可用则以 R 独立复算；否则 statsmodels GLM 的 HC3 与独立 Newton/IRLS+HC3；核心 log2 估计/SE/CI/P 最大绝对差≤1e−7。独立投影复核 A2 主相关。森林图显示两队列、n、点估计与95% CI；无估计不补数。自检保留缺口、归档及 SHA，下一步人工独立复核并由主控更新 canonical 日志，不修改本轮历史。

