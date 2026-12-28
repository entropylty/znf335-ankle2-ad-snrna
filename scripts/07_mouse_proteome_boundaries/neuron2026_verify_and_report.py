#!/usr/bin/env python3
"""Reopen audit evidence, independently check BH ledgers, and generate REPORT.md/checkpoint.json."""
import csv, hashlib, itertools, json
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.stats import false_discovery_control

D=Path(__file__).resolve().parent
read=lambda p: json.loads((D/p).read_text(encoding='utf-8'))
def rows(p):
    with (D/p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def f(x):
    try: return f'{float(x):.5g}'
    except (TypeError,ValueError): return 'NA'
def effect(x):
    try: return f'{float(x):+.4f}'
    except (TypeError,ValueError): return 'NA'
def ci(r):
    if not r['CI95_low']: return 'NA'
    return f"[{effect(r['CI95_low'])}, {effect(r['CI95_high'])}]"
def statsrow(r):
    n=r['n_pairs']+' 对' if r['n_pairs'] else f"{r['n_left']}/{r['n_right']}"
    return f"{n} | {effect(r['log2FC'])} | {ci(r)} | {f(r['P'])} | {f(r['BH_FDR'])} | {r['BH_n']}"

checks=read('verification_checks.json'); inputs=read('input_hashes.json'); families=read('statistical_families.json')
retrieval=read('author_supplements_retrieval.json'); exact=read('author_Ankle2_exact_rows.json')
assert len(inputs['inputs'])==12 and len(retrieval)==5 and all(v['status']=='valid_xlsx' for v in retrieval.values())
for rec in [*inputs['inputs'],inputs['canonical_log_read_only'],inputs['context_article_xml']]:
    p=Path(rec['path']); assert sha(p)==rec['sha256'] and p.stat().st_size==rec['bytes']
assert checks['canonical_log_sha256_unchanged'] and checks['input_before_after_sha256_identical']
a=rows('Ankle2_proteome_summary.csv'); des=rows('sample_design_summary.csv'); sample=rows('sample_manifest.csv')
scan=rows('detection_scan.csv'); values=rows('Ankle2_source_values.csv'); s86,=rows('mmc9_Ankle2_S8_6.csv')
assert not any(int(s['Zfp335_hits']) for s in scan)
assert len([s for s in a if s['dataset']=='TMT_raw'])==19
rbyfam={r['family_id']:r for r in a if r['record_type']=='recomputed'}
assert set(rbyfam)==set(families)
ledger_rows=0; seen=set()
with (D/'protein_family_tests.csv').open(encoding='utf-8-sig',newline='') as fh:
    for key,g in itertools.groupby(csv.DictReader(fh),lambda r:r['family_id']):
        rr=list(g); seen.add(key); ledger_rows+=len(rr)
        assert len(rr)==families[key]['bh_n']==len({r['excel_row'] for r in rr})
        p=np.array([float(r['P']) for r in rr]); q=np.array([float(r['BH_FDR']) for r in rr]); np.testing.assert_allclose(q,false_discovery_control(p),rtol=1e-13,atol=1e-15)
        targ=rbyfam[key]; hits=[r for r in rr if r['excel_row']==targ['source_excel_row']]
        if targ['status']=='tested':
            hit,=hits; np.testing.assert_allclose([float(targ[k]) for k in ('log2FC','P','BH_FDR')],[float(hit[k]) for k in ('log2FC','P','BH_FDR')],rtol=1e-14)
        else: assert not hits
assert seen=={k for k,v in families.items() if v['bh_n']}
colcheck=[(k,v) for k,v in checks.items() if k.startswith('S1.4_raw_channel_check')]
assert len(colcheck)==15
missing_col=[f"{k.removeprefix('S1.4_raw_channel_check_')}: {','.join(v['not_top_by_r'])}" for k,v in colcheck if v['not_top_by_r']]

def get(ds,ct,age,lab,method=None):
    r=[x for x in a if x['dataset']==ds and x['cell_type']==ct and x['age_months']==str(age) and x['contrast']==lab and (method is None or x['method']==method)]
    x,=r; return x

def auth(s,age,lab):
    x,=[x for x in a if x['record_type']=='author' and x['source_sheet']==s and x['age_months']==str(age) and x['contrast']==lab]; return x

neur_keys=[(4,'5xFAD'),(4,'AppNL-G-F'),(8,'5xFAD'),(8,'AppNL-G-F')]
ma='Welch_mouse_available_regions'; mc='Welch_mouse_complete_both_regions'
MG=get('LCM_repository','Microglia',8,'5xFAD_PP_vs_PD'); AS=get('LCM_repository','Astrocytes',8,'5xFAD_PP_PD_mean_vs_WT',ma)
AV=get('TMT_publisher_S1.4','Neuron',12,'AAV_5xFAD_vs_AAV_WT'); EN=get('TMT_publisher_S1.4','Neuron',12,'AAV_vs_nonAAV')
# Reconstruct the published unpaired PP-PD and the matched PP-PD independently from the exported source values.
mgvals={}
for r in values:
    if r['source_file']=='LCM_Microglia_proteomics_results.xlsx' and r['region'] in ('PP','PD') and r['source_value'] not in ('NA',''):
        mgvals.setdefault(r['region'],{})[r['mouse_id']]=float(r['source_value'])
pd=mgvals['PD']; pp=mgvals['PP']; keys=set(pp)&set(pd)
mg_pub=auth('S2.17',8,'5xFAD_PP_vs_PD')
assert len(pd)==4 and len(pp)==5 and len(keys)==3
np.testing.assert_allclose(np.mean(list(pp.values()))-np.mean(list(pd.values())),float(mg_pub['log2FC']),atol=1e-12)
np.testing.assert_allclose(np.mean([pp[m]-pd[m] for m in keys]),float(MG['log2FC']),atol=1e-12)
for label,r in [('AAV_5xFAD_vs_AAV_WT',AV),('AAV_vs_nonAAV',EN)]:
    np.testing.assert_allclose(float(r['log2FC']),float(auth('S5.1',12,label)['log2FC']),atol=1e-12)
lines=['# Zhang et al.（Neuron 2026）：Ankle2 / Zfp335 蛋白组审计','',
'**日期：2026-11-27（Asia/Shanghai）｜状态：本地数据整理、动物级复算及校验已完成。**', '',
'论文：Zhang 等，*A cell-type-resolved proteomic atlas reveals intra- and intercellular signaling in Alzheimer’s disease*，2026-11-17 在线，DOI `10.1016/j.neuron.2026.10.019`，PMID `43044584`、PMCID `PMC13778478`。仓库：MassIVE `MSV000099715`（TMT/JUMP）；PRIDE `PXD081647`（LCM/directDIA）。七个请求中的工作簿直接用本地缓存；额外从出版方补取 Table S1–S5（`mmc2–6.xlsx`），因为疾病效应、原 limma 统计和正式的归一化 TMT 矩阵并不全在七表中。补件来源及响应见 `author_supplements_retrieval.json`；未重下七个原输入，未重搜原始质谱。', '',
'## 检出与蛋白鉴定证据','',
'**Zfp335：在本次审计的蛋白组矩阵和 S8.2–S8.6 均无匹配。** 以基因符号、别名、基因/蛋白描述和 UniProt accession 做大小写不敏感的完整词匹配，支持 accession 的 isoform 后缀；例如 `Zfp335/Znf335`、`A2A5K6`、`Q6P5F4`、`S4R2J0`、`NIF-1`（核对 NCBI Gene 329559 / UniProt A2A5K6）。范围、字段、计数见 `detection_scan.csv`。这不等于蛋白在组织里不存在，也不对未审计的原始谱图或所有小鼠组织下结论。', '',
'**Ankle2：** TMT 汇总表为一个 protein group；LCM 的三个表均有 Ankle2，报告的是包含 Q6P1H6、Q6P1H6-2、Q6P1H6-3 的蛋白组，不能把它当成三个独立检出的同工型。LCM 定量表无肽段数、PSM 或序列覆盖率列，不能从表外推支持级别。', '',
'| 原表 | 行号 | 已量化样本列 / 矩阵样本列 | accession |','|---|---:|---:|---|']
for r in a:
    if r['record_type']=='detection' and r['dataset']=='LCM_repository':
        lines.append(f"| {r['cell_type']} / {r['source_sheet']} | {r['source_excel_row']} | {r['channels_quantified']}/{r['channels_total']} | {r['accession']} |")
lines+=['','### 19 个 TMT 原始批次','',
'批次标记/肽段支持与有效数值通道分开记录；`NA` 表示原表无值（不是零）。表中有效 reporter 指有限正值。正式分析以 S1.4 定量为准；发布版 S1.5 的细胞类型命中注释与原始检出不等价。','',
'| 批号 | 批名 | Excel 行 | 蛋白组 | 有效通道 / 18 | PSM | 总肽段 | 唯一肽段 | 覆盖率 % |',
'|---|---|---:|---|---:|---:|---:|---:|---:|']
for r in a:
    if r['record_type']=='detection' and r['dataset']=='TMT_raw':
        cov=r['Coverage'] if r['Coverage'] not in ('','-') else 'NA'
        lines.append(f"| {r['batch']} | {r['raw_batch_name']} | {r['source_excel_row']} | {r['protein_group']} | {r['channels_quantified']} | {r['PSMs'] or 'NA'} | {r['TotalPeptides'] or 'NA'} | {r['UniquePeptides'] or 'NA'} | {cov} |")
lines+=['','## 动物数与配对','',
'- **FACS**：名义 4/8/16M；每个已映射的细胞区室每年龄 WT/5xFAD/AppNL-G-F 各 6 只（每年龄 18 个不同 MouseID），同年龄的分选区室复用这些动物，不是独立重复队列。4M OPC 原始批有 18 个样本，但论文标记仪器 QC 失败，正式 S1.4 无该批；只核查检出，不拟合。NegativeCell 是分选得到的阴性群；即使 S1.3 有阴性细胞产量与小鼠 ID，也无证据确定各原始 TMT 通道的动物与基因型，因此仅报告原始批次检出和通道数，不推定 n、不拟合。',
'- **CaMKIIα AAV-TurboID**：名义 12M，注射 WT 7、5xFAD 7；未注射 WT 2、5xFAD 2（4 只合计），没有 AppNL-G-F 或 PP/PD。`nonAAV_WT1/2` 只是列名，元数据实际为 5xFAD；以基因型字段为准。出版 S1.2 与缓存 S1.2 的通道、动物 ID、性别、基因型、细胞群吻合；精确月龄与出版年龄标签分存。',
'- **LCM**：用作者仓库的 `MouseID` 与实际进入矩阵的列交集配对；`KI_` → `NLGF_` 为样本前缀转换，不取列尾号为配对证据。至少一个 `MouseID` 字符串在不同年龄记录冲突（详见核验 JSON），不能跨年龄合并推断。MG/AS 同年龄组复用小鼠；下表名义 8M 的 MG/AS 在来源表实际年龄多接近 9 个月。','',
'| LCM 区室 | 月龄 | 基因型 | WT | PP | PD | PP/PD 配对 | PP∪PD 独立小鼠 |',
'|---|---:|---|---:|---:|---:|---:|---:|']
for r in des:
    if r['dataset']=='LCM_repository' and r['region']=='PP_or_PD':
        ct,age,g=[r[k] for k in ('cell_type','age_months','genotype')]
        def n(reg,geno):
            t,=[x for x in des if x['dataset']=='LCM_repository' and x['cell_type']==ct and x['age_months']==age and x['region']==reg and x['genotype']==geno]
            return t['independent_mice_matrix']
        lines.append(f"| {ct} | {age} | {g} | {n('WT','WT')} | {n('PP',g)} | {n('PD',g)} | {r['pairs_matrix']} | {r['independent_mice_matrix']} |")
lines+=['',
'`sample_manifest.csv` 保留每个列标签、原元数据行、原始 ID、性别、实际月龄和是否进入矩阵；`sample_design_summary.csv` 同时给出 QC 前后数量及 Ankle2 的非缺失 n。LCM 神经元 63 个原元数据样本中保留 52 个样本列；WT 两年龄各从 7 留 6。4M 5xFAD 的 PD_F2 是 PP 中没有的鼠 HSK764；8M 5xFAD 的 PP_M1 与 PD_M2 同为 HSK847，PP_M2 与 PD_M3 同为 HSK845，不能按样本尾号配对。MG 的 `MG_PP_M1`、AS 的 `AS_WT_M1` 不在分析矩阵。', '',
'## 复算问题与统计规则','',
'- **假设 / 设计矩阵**：在每个测量区室与名义年龄内估计 5xFAD−WT、AppNL-G-F−WT；LCM 另分 PP−WT、PD−WT、同鼠 PP−PD。基因型与斑块空间是不同变量；不把年龄、基因型、细胞类型混为单一效应。12M AAV 对比非注射为富集/流程对照，不能当疾病效应。WT 为疾病比较对照，PD 为同鼠空间对照。',
'- **ASSAY / MEASUREMENT**：FACS/PL 取出版 S1.4 的校正 log2 TMT 强度；原始 reporter `log2` 后在同批按列中位数居中，另作敏感性分析（保留原始表行，非作者归一化替代）。LCM 使用作者仓库的已归一化 log2 directDIA 强度。仅用数字有限的值，不把 `NA` 当零，不填补；原始 TMT 非正值不可对数化。',
'- **分析/阈值**：独立小鼠组用双侧 Welch t 和 95% t 区间；同鼠 PP−PD 先求差再作双侧配对 t。PP/PD 合并时一鼠一票：仅双区均有数据的每鼠均值为等区域权重估计；另外给出每鼠可用区均值，保留仅一处有数据的鼠，检验不同缺失处理。分组/每对至少 2 个独立观测且方差可估计；没有这一条件则留空，不作为阴性。未调整性别、精确月龄等协变量；小鼠数很小的 CI 不宜过度解读。',
'- **BH 家族**：每区室 × 年龄 × 对比 × 数据/方法，整张矩阵中所有满足同一可检验规则的蛋白组/定量特征，包含未进入作者 DAP 名单的条目；不以两个候选基因为家族。`observed_family_rows` 与 `BH_n` 区分实际有数据和实际可检验。名义 P 与 BH 分列，`BH<0.05` 为本审计阈值；不再跨对比合并判显著，也不把不同分析当独立复现。独立核验逐行重新对全部测试 P 应用 SciPy BH，并对 Ankle2 的 t/CI 调用 SciPy 对照。',
'- **作者结果**：S2.1–S2.3、S3.1、S4.1、S5.6 与 S2.17 的 P/FDR 是 omnibus limma ANOVA，不能当单一 log2FC 的 P。S5.1 报告 moderated pairwise t；S5.8 给选后整合用的两两比较 P（基因型 pairwise，不证明按小鼠 PP/PD 配对），未单独发布该表内各 pairwise FDR。作者未发布的 CI 不猜测。两种方法 BH 分母和检验不必一致。','',
'## Ankle2 复算结果','',
'### LCM 神经元：基因型 vs WT（可用区均值）与 PP−PD','',
'| 年龄 | 基因型 | 估计 | 可用 n | log2FC | 95% CI | 名义 P | BH FDR | BH n |','|---|---|---|---:|---:|---|---:|---:|---:|']
for age,g in neur_keys:
    for lab,desc,method in [(g+'_PP_PD_mean_vs_WT','PP/PD 可用区均值 vs WT',ma),(g+'_PP_PD_mean_vs_WT','仅双区完整 vs WT',mc),(g+'_PP_vs_PD','同鼠 PP−PD',None)]:
        r=get('LCM_repository','Neuron',age,lab,method); lines.append(f'| {age}M | {g} | {desc} | {statsrow(r)} |')
lines+=['',
'作者 S5.6 对 8M 的两组给出共同 omnibus `P=8.1196×10⁻⁶ / FDR=0.0035503`；AppNL-G-F 的 `log2FC=−0.7730, z=−2.4142` 达作者 DAP 规则，5xFAD 的 `log2FC=−0.6793, z=−1.6737` 不达该 z 规则。S5.8 的 Ankle2 为 `LCM_DAP=TRUE, AAV_DAP=FALSE`；五对比 Fisher 汇总 BH `8.85×10⁻⁸` 属同研究的筛选整合，不能当成五队列复现，也不推翻复核的动物级 BH。4M/8M 的详细作者效应、P/FDR 和区室拆分见 CSV。8M 两模型动物级点估计均为负，名义 CI 不跨 0，但两种区域汇总口径均未通过全矩阵 BH 0.05；不称为已经确认的疾病下调。', '',
'### 斑块小胶质、星形胶质与 AAV','',
'| 区室和比较 | 可用 n | log2FC | 95% CI | 名义 P | BH FDR | BH n |','|---|---:|---:|---|---:|---:|---:|']
aspp=get('LCM_repository','Astrocytes',8,'5xFAD_PP_vs_PD')
for label,r in [('8M LCM Microglia：5xFAD PP−PD，同鼠',MG),('8M LCM Microglia：5xFAD PP−WT',get('LCM_repository','Microglia',8,'5xFAD_PP_vs_WT')),
                ('8M LCM Microglia：5xFAD PD−WT',get('LCM_repository','Microglia',8,'5xFAD_PD_vs_WT')),
                ('8M LCM Astrocytes：5xFAD PP−PD，同鼠',aspp),('8M LCM Astrocytes：5xFAD 可用区均值−WT',AS),
                ('12M CaMKIIα：AAV-5xFAD−AAV-WT',AV),('12M CaMKIIα：AAV−nonAAV',EN)]: lines.append(f'| {label} | {statsrow(r)} |')
lines+=['',
'**小胶质 PP−PD 的 +0.3368 不是同鼠效应。** S2.17 的 +0.3367594 等于 PP 5 个有效列的均值减去 PD 4 个有效列的均值；原表 `P=0.07848 / FDR=0.18592` 是三组总体检验。5 个设计配对只有 3 对的 Ankle2 两侧均量化，重新配对后效应为 −0.0315（CI 跨 0）。这不支持把 +0.3368 说成“斑块近端 Ankle2 富集已证实”，也不支持宣称真实效应反向。', '',
'**星形胶质：** WT 5 只进入矩阵但 Ankle2 0/5；5xFAD 6 只中 3 只有至少一侧定量。S3.8 的 `DAP` 来自作者缺失例外规则，log2FC/P/FDR 均为 `NA`，不能改写成上调或不存在。仅 2 对给出空间效应，估计很不精确。', '',
'**AAV：** S5.1 的富集为 +2.77094、moderated P=6.18×10⁻¹⁷、FDR=1.37×10⁻¹⁵；AAV-5xFAD−AAV-WT 为 −0.09179、P=0.2580、FDR=0.5715。富集与疾病差异是不同问题。19 批的 Ankle2 TMT 行 `UniquePeptides` 为 0（包括 batch19 的 31 PSM / 18 总肽段 / 19.61% 覆盖），作者在蛋白组层面报告该行，但表不能支持宣称有唯一肽段或 isoform 特异的证据。OPC 3 个原始批均无 Ankle2 通道定量，且 S1.5 的 OPC 单元格为 NA。', '',
'### FACS 主矩阵复算（全部已映射区室）','',
'| 区室 | 年龄 | 基因型 vs WT | 可用 n | log2FC | 95% CI | 名义 P | BH FDR | BH n |','|---|---:|---|---:|---:|---|---:|---:|---:|']
for r in sorted((r for r in a if r['record_type']=='recomputed' and r['dataset']=='TMT_publisher_S1.4' and r['cell_type']!='Neuron'),key=lambda r:(r['cell_type'],int(r['age_months']),r['contrast'])):
    lines.append(f"| {r['cell_type']} | {r['age_months']}M | {r['contrast']} | {statsrow(r)} |")
disease_hits=[r for r in rbyfam.values() if r['contrast']!='AAV_vs_nonAAV' and r['BH_FDR'] and float(r['BH_FDR'])<.05]
primary_hits=[r for r in disease_hits if r['dataset']=='TMT_publisher_S1.4']
raw_keys={(r['cell_type'],r['age_months'],r['contrast']) for r in disease_hits if r['dataset']=='TMT_raw_median_sensitivity'}
assert len(primary_hits)==5 and len(raw_keys)==6 and len(primary_hits)+len(raw_keys)==len(disease_hits)
assert all((r['cell_type'],r['age_months'],r['contrast']) in raw_keys for r in primary_hits)
lines+=['',f'**FACS 局部结果：** 正式 S1.4 复算有 {len(primary_hits)} 项疾病对比通过各自 BH；同五项在原始 reporter 敏感性分析也通过，但只是同批小鼠，不是独立复现。原始 reporter 另有 1 项（16M MG2，AppNL-G-F−WT），正式归一化分析不通过。LCM 中无疾病或空间对比通过 BH 0.05。若干作者 FACS omnibus FDR <0.05，并不等同于作者 DAP；其 |z| 门槛未同时达到，S1.7 无 Ankle2。全部作者结果及敏感性结果见 CSV。','',
'## S8.2 / S8.3 / S8.6：选择范围不同','',
'- **S8.2** 是晚期 5xFAD 各主要细胞类型的蛋白/转录组 log2FC-z 比较，关注 |Z| > 2；**S8.3** 是相应 z 改变蛋白并有 RNA 信息后的定位/细胞富集注释。两表均 679 行，目标均无；S8.4 的分泌候选也无两目标，S8.5 仅 6 只 12M 5xFAD 的 Ptn 共定位记录，不是全蛋白筛查。没有 S8.2/S8.3 的 Ankle2 行，不可给它贴作者定义的 RNA–蛋白一致或不一致标签；公开表不能反推出它经过了哪个具体上游过滤。', '',
f"- **S8.6** 是空间转录组检出与 FACS/PL 定量的交集，并可附加 LCM 小胶质空间效应。Ankle2 在第 **{s86['excel_row']}** 行，`PPS={float(s86['PPS']):.4f}` 是转录组斑块邻近分数，不是 RNA log2FC，也未达作者高 PPS >3 门槛；`NONDAP` 是 FACS/PL 标签，`LCM_MG_Plaque-enriched DAPs=NA`。`LCM_MGP_vs_MGD_log2FC={float(s86['LCM_MGP_vs_MGD_log2FC']):+.4f}` 与 S2.17 的原值一致；它只是附注的组均值差，不是配对统计，亦不与 PPS 在同一标尺。",'',
'## 结论与下一步','',
'可以报告：在这项小鼠研究的指定区室，Ankle2 确有蛋白组记录；LCM 神经元在名义 8M 的两种模型相对 WT 有负向点估计，但动物级复算未通过全矩阵校正；LCM 小胶质的作者近端−远端正值未得到同鼠完整对支持；FACS MG2/MG3 局部变化通过部分预定对比的校正，但不同细胞群、模型和年龄方向并不一致。不可报告：检测不到 Zfp335 等同于不表达、由此替代两基因共表达/调控证据、或已经证明人/鼠整体 RNA–蛋白解耦。若要推进，先在同鼠、同区室配对测量 RNA 与两种蛋白，并用可区分目标的肽段或正交测定验证身份；另行冻结缺失规则、主要对比与检验家族，不以本表的方向重新挑选门槛。','',
'## 可复现入口和完整性','',
'- `python -B audit.py`（默认使用指定七个原路径；可用 `--scratch` 和 `--mmc9` 指定等价只读缓存）。同目录 `author_supplements/` 需保留；依赖版本见 `input_hashes.json`。随后 `python -B verify_and_report.py`，重新打开已生成证据、复核各家族 BH、生成报告及检查点。',
f'- 查看 `protein_family_tests.csv` 的 {ledger_rows:,} 条可检验记录、`statistical_families.json` 的 {len(families)} 个家族、`Ankle2_source_values.csv` 的 {len(values)} 条源数值记录和 `author_Ankle2_exact_rows.json` 的选定作者原行。本审计复开并核查了 {len(scan)} 次表扫描，{len(sample)} 条样本映射记录。',
'- 19 批原矩阵+正式归一化矩阵的通道对照：在 15 个有正式定量的批次，将共享 Swiss-Prot 蛋白在各自批内按行去中心化并比较通道向量；所有 270 个匹配通道均获最高相关（按表内发布值）。期刊 LCM 表与仓库的 Ankle2 值多重集一致；分析列的动物/区域归属以仓库元数据为准。',
'- 执行中修正：Windows 命令行长度错误 206（将脚本分段写入）；Excel 原/出版表标题差异 `PP` 与 `MGP`（建立显式映射）、AS 派生统计列非样本（收紧列校验）、参数路径选择（正确传入 mmc2）、S1.2 的年龄与条件标签版本差异（核对主键并保留两版）。初次临时执行失败均未作为结果。最终执行与复开通过。',
'- 输入哈希校验为本地字节指纹和 ZIP CRC，不冒称仓库上游 SHA。按本次任务要求，`research summary.md`、七个源表和既有结果目录未写入；canonical log 的 SHA-256 在审计前后和复开时一致。','']
assert not missing_col,missing_col
(D/'REPORT.md').write_text('\n'.join(lines),encoding='utf-8')
assert (D/'REPORT.md').read_text(encoding='utf-8').count('## ')>=6
outputs=['audit.py','verify_and_report.py','input_hashes.json','sample_design_summary.csv','Ankle2_proteome_summary.csv','mmc9_Ankle2_S8_6.csv','REPORT.md',
         'author_supplements_retrieval.json','Ankle2_source_values.csv','author_Ankle2_exact_rows.json','sample_manifest.csv','detection_scan.csv',
         'statistical_families.json','verification_checks.json','protein_family_tests.csv','NegativeCell_sort_yield_evidence.csv']
for x in outputs:
    with (D/x).open('rb') as h: assert h.read(1),x
cp=dict(date='2026-11-27',timezone='Asia/Shanghai',status='completed_verified',
    active_object='Neuron2026_Ankle2_proteome_audit_v1_20261127',last_confirmed_result='25 scans; 90 full-matrix families; animal-level PP/PD; all requested roles written',
    input_paths=[r['path'] for r in inputs['inputs']],canonical_research_summary=inputs['canonical_log_read_only'],canonical_log_policy='read, not modified at explicit newest request',
    related_checkpoint_note='Spotiphy_S8_1 sibling had source files but no completed checkpoint present during inspection; not required input.',
    artifacts={x:{'path':str(D/x),'sha256':sha(D/x),'bytes':(D/x).stat().st_size} for x in outputs},
    verification=dict(worksheet_scans=len(scan),family_tests=len(families),ledger_rows=ledger_rows,all_BH_recomputed_from_ledger=True,
      source_hashes_reopened=True,canonical_hash_verified=True),
    next_action='none_required; if future external validation is requested, retain current audit and use new version directory',
    limitations=['NegativeCell channel-to-MouseID unverified','4M OPC QC exclusion','Astrocytes Ankle2 WT no quantification','Zfp335 no auditable row','S8.6 is not an RNA–protein uncoupling test'])
(D/'checkpoint.json').write_text(json.dumps(cp,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
assert read('checkpoint.json')['status']=='completed_verified'
print('Verified',len(outputs)+1,'artifacts;',ledger_rows,'tested rows;',len(families),'families;',len(disease_hits),'disease/spatial BH hits.')

