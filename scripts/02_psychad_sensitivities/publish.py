from pathlib import Path
import csv
import hashlib
import json
from statistics import median

B = Path(__file__).resolve().parent
ROOT = B.parents[1]
GENES = ("ZNF335", "ANKLE2")
BASE = B.parent / "PsychAD_two_gene_models_v1_20261127"

def load(name):
    return json.loads((B / name).read_text(encoding="utf-8"))

def save(name, obj):
    (B / name).write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

def rows(name):
    with (B / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

metadata, cfg = load("metadata_review.json"), load("frozen_design.json")
review, run = load("implementation_review.json"), load("run_summary.json")
inp = load("frozen_inputs.json")
plan_hash = sha(B / "PLAN.md")
assert (B / "PLAN.sha256").read_text().split()[0] == plan_hash
assert all(sha(ROOT / p) == h for p, h in inp.items())
maxdiff = max(review["max_abs"].values())
assert metadata["status"] == review["status"] == "PASS" and metadata["mismatch"] == 0
assert review["pairs"] == run["matched_pairs"] and review["cap"] == run["cap"] and maxdiff < 2e-6
assert (B / "R_exit_status.txt").read_text().strip() == "0"

meta = rows("donor_subclass_proportions.csv")
groups = rows("source_distribution.csv")
assert groups == [{"Source":"M","group":"AD","donors":"332","nuclei":"181652"},
                  {"Source":"M","group":"Control","donors":"264","nuclei":"162851"}]
assert len(meta) == 596 and sum(int(x["n_inhibitory"]) for x in meta) == 344503
sub = []
for group in ("All", "AD", "Control"):
    z = [r for r in meta if group == "All" or r["group"] == group]
    n = sum(int(r["n_inhibitory"]) for r in z)
    for k in cfg["subclasses"]:
        counts = [int(r[k + "_n"]) for r in z]
        sub.append((group, k, len(z), n, sum(counts), sum(counts)/n,
                    median(float(r[k]) for r in z), counts.count(0), counts.count(0)/len(z)))
with (B / "subclass_distribution.csv").open("w", encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(("group","subclass","donors","all_IN_nuclei","subclass_nuclei","pooled_fraction",
                "median_donor_fraction","zero_donors","zero_donor_fraction"))
    w.writerows(sub)

table = {(r["model"], r["stat"]): r for r in rows("sensitivity_summary.csv")}
def number(value):
    return None if value in ("", None) else float(value)

def fmt(value, spec):
    return "NA" if value is None else format(value, spec)

def val(model, stat, col="estimate"):
    return number(table[model,stat][col])

def interval(m, s, prefix=""):
    estimate = val(m,s)
    if estimate is None:
        return "不可估"
    lo, hi = (fmt(val(m,s,col), ".3f") for col in ("CI_low_or_min","CI_high_or_max"))
    return f'{prefix}{estimate:.3f} [{lo}, {hi}]'

cor_rows = []
for m, label, n, kind in [
    ("Full_base","广义 IN 全队列基线","332 / 264","95% CI"),
    ("A_subclass","全队列亚型校正","332 / 264","95% CI"),
    ("D1_window","D1 共同年龄窗",f'{run["window"][0]} / {run["window"][1]}',"95% CI"),
    ("D1_matched","D1 1:1 匹配",f'{review["pairs"]} / {review["pairs"]}',"95% CI"),
    ("D2a","D2-a 匹配对内等期望深度",f'{review["pairs"]} / {review["pairs"]}',"种子范围"),
    ("D2b","D2-b 全队列封顶","332 / 264","种子范围"),
]:
    cor_rows.append("| " + " | ".join([label,n,*[interval(m,s) for s in ("r_AD","r_Control","delta_r")],kind]) + " |")

seed_b = rows("D2_seed_B.csv")
seed_cor = rows("D2_seed_correlations.csv")
sb = {g:[r for r in seed_b if r["gene"] == g] for g in GENES}
assert all(len(v) == 20 for v in sb.values())
seed_props = []
effects = []
for m, label in [("B_subclass", "全队列亚型校正"),("D1_matched_B", "D1 匹配")]:
    for g in GENES:
        effects.append(f"| {label} | {g} | {interval(m,g)} | {fmt(val(m,g,'P'),'.6g')} | {fmt(val(m,g,'Holm2'),'.6g')} |")

def seed_count(values, threshold, total):
    if not values:
        return "NA"
    count = f'{sum(x < threshold for x in values)}/{len(values)}'
    return count if len(values) == total else f'{count}（另有 {total-len(values)} 个 NA）'

for g, v in sb.items():
    estimates = [x for r in v if (x := number(r["estimate"])) is not None]
    hh = [x for r in v if (x := number(r["Holm2"])) is not None]
    hh_range = f'{min(hh):.4g}–{max(hh):.4g}' if hh else "NA"
    seed_props.append(f'- {g}：log2FC 中位数和种子范围 {interval("D2b_B",g)}；负向 '
                      f'{seed_count(estimates,0,len(v))}，Holm2 < 0.05 为 '
                      f'{seed_count(hh,.05,len(v))}（Holm2 范围 {hh_range}）。')
negative = {m: sum(float(r["delta_r"]) < 0 for r in seed_cor if r["mode"] == m) for m in ("D2a","D2b")}
assert all(sum(r["mode"] == m for r in seed_cor) == 20 for m in negative)
rank = [r for r in rows("design_diagnostics.csv") if "subclass" in r["model"]]
assert len(rank) == 3 and all(x["rank"] == x["columns"] == "10" for x in rank)
sex_counts = {k: sum(int(r["sex"]) == k for r in rows("matched_pairs.csv")) for k in (0,1)}
assert sum(sex_counts.values()) == review["pairs"]
full_donors = rows("donor_analysis.csv")
capped = {g: sum(int(x["group"]) == g and int(x["lib"]) > run["cap"] for x in full_donors) for g in (0,1)}
subtable = [f"| {k} | {num:,} | {pct:.2%} | {md:.2%} | {zero} ({zp:.2%}) |"
            for gr,k,_,_,num,pct,md,zero,zp in sub if gr=="All"]
comp = interval("A_subclass", "r_base_minus_r_adjusted_AD")
loo_lo, loo_hi = run["case_LOO_range"]
balance = "\n".join(f"- {k}：{v[0]:+.3f} → {v[1]:+.3f}" for k,v in run["matched_balance"].items())
report = f"""# PsychAD MSSM：IN 亚型组成与等深度敏感性（2026-11-28）

**结论：校正亚型组成后，AD 组内的正相关减弱但仍存在。AD 组低于对照的相关差对全队列深度封顶更敏感，不宜写成稳健的 AD 特异性耦合减弱。两基因在 AD 组的表达量较低，在亚型校正、匹配和封顶下采样三个检验中方向一致。**

## 数据核对与冻结

- 当前 h5ad 仅访问需要的 obs 元数据，固定 ETag `{metadata["ETag"]}`，新增 Range 缓存 {metadata["new_network_bytes"]:,} 字节。344,503 核的供体 ID、疾病与 AD/Control 标签逐核一致，0 错配。全队列包括 332 位 AD、264 位对照，并保留 1 位双零 AD 供体。没有读取远端表达矩阵。
- `Source` 全部为 `M`：AD 332 位 / 181,652 核，对照 264 位 / 162,851 核。Source 不是已知技术批次；没有供体间变化，相关及差异表达的 Source 扩展模型均不可辨识，未拟合；未使用 `SubID_export_synapse`。
- 事前保留 7 个类别，`IN_PVALB` 为参照，使用其余 6 个比例；三个全队列亚型设计均为 10/10 满秩，标准化条件数 {min(float(x["condition"]) for x in rank):.2f}–{max(float(x["condition"]) for x in rank):.2f}。完整预设见 [PLAN.md](PLAN.md)，SHA256 `{plan_hash}`。

| 亚型 | 核数 | 总核占比 | 供体占比中位数 | 该亚型计数为 0 的供体（占比） |
|---|---:|---:|---:|---:|
{chr(10).join(subtable)}

## 共表达：供体级部分 Spearman

`Δr = r_AD − r_Control`。全队列、年龄窗、匹配结果的括号为 5,000 次 bootstrap 的 95% CI；D1 对匹配对重抽。D2 括号是 20 个固定种子的最小值、最大值，**不是 95% CI**。D2 各列独立取中位数，因此两组 r 的中位数之差不必等于 Δr 的中位数。

广义 IN 全队列基线与 [2026-11-27 主建模报告](../PsychAD_two_gene_models_v1_20261127/REPORT.md) 的点估计在报告精度下完全一致（按 r_AD / r_Control / Δr 顺序为 0.349 / 0.501 / -0.152）；仅 95% CI 不同（本次 [0.249, 0.451] / [0.399, 0.594] / [-0.289, -0.006]；2026-11-27 独立重抽为 [0.249, 0.446] / [0.398, 0.595] / [-0.288, -0.012]），这是本次使用固定种子 2026112801 同批重抽、以计算配对组成衰减 `Δr_comp` 时产生的常规蒙特卡洛尾差。

| 规格 | AD / 对照供体 | r_AD | r_Control | Δr | 括号类型 |
|---|---:|---:|---:|---:|---|
{chr(10).join(cor_rows)}

- **组成衰减 `Δr_comp = r_AD,base − r_AD,subclass`**：{comp}（同一次供体重抽的配对 95% CI）。AD 的 332 次 LOO：r = {loo_lo:.3f}–{loo_hi:.3f}。组成校正后仍保留正相关；这不是直接调控或因果证据。
- **D1：**年龄窗 {cfg["age_window"][0]:.2f}–{cfg["age_window"][1]:.2f} 岁，卡尺 {cfg["caliper"]:.1f}，无放回配对 {review["pairs"]} 对（男性 {sex_counts[1]} 对、女性 {sex_counts[0]} 对）。标准化均值差（匹配前共同年龄窗 → 匹配后）：
{balance}
- **D2-a：**只稀释匹配对中较深供体，匹配对的期望深度而非实际 UMI 完全相同；Δr 在 {negative["D2a"]}/20 个种子中为负。这些种子共享供体，并非独立复现。
- **D2-b：**AD 深度第 25 百分位封顶为 {run["cap"]:,} UMI/供体；原深度高于封顶的 AD {capped[1]} 位、对照 {capped[0]} 位被下采样，低于或等于封顶者保留原深度。Δr 在 {negative["D2b"]}/20 个种子中为负，范围跨零；该检验不能区分生物学变化和降低深度带来的测量误差。

## 单基因组间差异：AD 相对对照

quasi-Poisson 均值、实际文库 offset、HC3，预设两基因 Holm 校正。

| 规格 | 基因 | log2FC [95% CI] | P | Holm2 |
|---|---|---:|---:|---:|
{chr(10).join(effects)}

**D2-b（20 个种子）：**
{chr(10).join(seed_props)}

## 核验、限制及后续

- Python 重得原广义 IN 基线点估计；独立 R 在固定抽样索引及保存的稀释供体计数上重算相关、bootstrap 抽样与区间、LOO、匹配和亚型模型的 HC3/Holm，以及所有 D2 种子模型。最大绝对差 **{maxdiff:.5g}**（低于 8.17×10⁻¹⁵，远低于 Python/R 交叉复核验收阈值 2×10⁻⁶）。R 未重放 NumPy 的随机数流。
- 作者病理 `AD` 标签不等同于临床 AD 痴呆，作者 `Control` 不等同于临床正常；本分析不用于临床诊断，也不能用于推断直接调控或因果关系。
- 没有经核实的跨研究供体 ID 桥，也未对 MSBB / ROSMAP 进行跨研究供体去重。
- 缺失 PMI、RIN 与明确的技术批次变量；`Source` 全为 `M`，含义并非已知技术批次；未使用 `SubID_export_synapse`。
- 这些是同一队列内的敏感性检查，不是独立验证。2026-11-27 的广义 IN 仍为主对照。可以报告此队列中两基因在 AD 组较低，并在 AD 组内仍呈正相关；组间相关差写为依赖分析规格。若要判断是否普遍存在，下一步在独立 AD 单核队列锁定同规格复核，不据此改变已冻结规则。
- `research summary.md` 与冻结输入复核 SHA256 未变；所有输出和新缓存仅在本版本目录。
- 关键输出：[模型总表](sensitivity_summary.csv)、[供体亚型比例](donor_subclass_proportions.csv)、[亚型分布](subclass_distribution.csv)、[Source](source_distribution.csv)、[匹配对](matched_pairs.csv)、[R 复核](implementation_review.json)、[SHA256 清单](artifact_sha256.json)、[续接检查点](checkpoint.json)。
"""
(B / "REPORT.md").write_text(report, encoding="utf-8")
required = [
    "PLAN.md", "PLAN.sha256", "extract_subclass_source.py", "run_sensitivities.py",
    "verify_sensitivities.R", "donor_subclass_proportions.csv", "source_distribution.csv",
    "matched_pairs.csv", "sensitivity_summary.csv", "implementation_review.json", "REPORT.md",
]
save("checkpoint.json", {
    "date": "2026-11-28", "state": "completed_sensitivities_pending_independent_review",
    "active_object": str(B), "last_confirmed_result": "Python and independent R implementations agree; external review pending.",
    "acceptance_event": "Frozen metadata, matching, subclass and depth analyses, Python/R review, and reopened checked artifacts.",
    "next_executable_action": "Independent reviewer opens REPORT.md and reproduces numeric checks from recorded inputs.",
    "canonical_summary": {"path": str(ROOT / "research summary.md"), "updated": False, "reason": "User explicitly prohibited changes.", "sha256": inp["research summary.md"]},
    "baseline": str(BASE), "locked_inputs": str(B / "frozen_inputs.json"), "plan_sha256": plan_hash,
    "artifacts": [str(B / x) for x in required + ["checkpoint.json", "artifact_sha256.json"]],
    "n": {"AD":332,"Control":264,"nuclei":344503,"matched_pairs":review["pairs"]},
    "verification": {"Python":0,"R":0,"max_abs":maxdiff,"protected_input_hashes_match":True}
})
paths = sorted(p for p in B.rglob("*") if p.is_file() and p.name != "artifact_sha256.json")
assert all((B / n) in paths for n in required + ["checkpoint.json"])
assert all(p.suffix != ".part" for p in paths)
save("artifact_sha256.json", {
    "root": str(B),
    "files": {p.relative_to(B).as_posix(): {"sha256": sha(p), "bytes": p.stat().st_size} for p in paths},
    "excluded": ["artifact_sha256.json"]
})
manifest = load("artifact_sha256.json")["files"]
for p, entry in manifest.items():
    q = B / p
    assert sha(q) == entry["sha256"] and q.stat().st_size == entry["bytes"], q
assert all(sha(ROOT / p) == h for p, h in inp.items())
assert "344,503" in (B / "REPORT.md").read_text(encoding="utf-8")
assert load("checkpoint.json")["state"] == "completed_sensitivities_pending_independent_review"
print(f"VERIFIED {len(manifest)} versioned files; R max absolute difference {maxdiff:.3g}")
print(B)
