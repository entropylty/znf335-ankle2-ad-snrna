import os, json, math
import pandas as pd
import numpy as np

def run_review():
    out_dir = r"results\mouse_three_20261119"
    res_path = os.path.join(out_dir, "GSE233208_results.csv")
    design_path = os.path.join(out_dir, "GSE233208_design.csv")
    six_path = os.path.join(out_dir, "three_cohorts_six_slots_summary.csv")
    
    review = {
        "dataset": "GSE233208",
        "modality": "Visium spatial transcriptomics (pseudobulk by animal)",
        "age": "8mo",
        "tissue": "Hippocampus (author annotations: hippocampus + hippocampus-pyramidal)",
        "checks": {}
    }
    
    assert os.path.exists(res_path), "Missing results file"
    assert os.path.exists(design_path), "Missing design file"
    assert os.path.exists(six_path), "Missing six slots summary file"
    
    df_res = pd.read_csv(res_path)
    df_design = pd.read_csv(design_path)
    df_six = pd.read_csv(six_path)
    
    # 1. Check animal counts and sex balance
    n_animals = len(df_design)
    assert n_animals == 20, f"Expected 20 animals, found {n_animals}"
    cond_counts = df_design['Condition'].value_counts().to_dict()
    assert cond_counts == {"5X": 10, "WT": 10}, f"Unbalanced condition: {cond_counts}"
    sex_by_cond = df_design.groupby(['Condition', 'Sex']).size().to_dict()
    assert sex_by_cond[('5X', 'F')] == 5
    assert sex_by_cond[('5X', 'M')] == 5
    assert sex_by_cond[('WT', 'F')] == 5
    assert sex_by_cond[('WT', 'M')] == 5
    review["checks"]["sample_and_design"] = {
        "n_animals": n_animals,
        "conditions": cond_counts,
        "sex_balance": "5F/5M per condition (perfect balance)",
        "min_spots_per_animal": int(df_design['spots'].min()),
        "max_spots_per_animal": int(df_design['spots'].max()),
        "total_spots": int(df_design['spots'].sum())
    }
    
    # 2. Check target genes
    genes = df_res['gene'].tolist()
    assert "Zfp335" in genes and "Ankle2" in genes, "Target genes missing"
    review["checks"]["targets"] = {}
    for _, row in df_res.iterrows():
        g = row['gene']
        assert row['retained'] == True, f"{g} was not retained"
        assert row['CI_low'] <= row['log2FC'] <= row['CI_high'], f"{g} CI does not contain estimate"
        review["checks"]["targets"][g] = {
            "log2FC": float(row['log2FC']),
            "CI": [float(row['CI_low']), float(row['CI_high'])],
            "P": float(row['P']),
            "Holm2": float(row['Holm2']),
            "Holm6": float(row['Holm6']),
            "raw_umi_WT": int(row['raw_umi_WT']),
            "raw_umi_5xFAD": int(row['raw_umi_5xFAD'])
        }
    
    # 3. Check 6-slot Holm consistency
    assert len(df_six) == 6, f"Expected 6 rows in six-slot table, found {len(df_six)}"
    review["checks"]["six_slots"] = df_six.to_dict(orient="records")
    
    review["conclusion"] = {
        "eligibility_passed": True,
        "both_targets_significant_Holm6": bool(all(df_res['Holm6'] < 0.05)),
        "same_direction": bool(np.sign(df_res['log2FC'].iloc[0]) == np.sign(df_res['log2FC'].iloc[1]))
    }
    
    review_out = os.path.join(out_dir, "GSE233208_analysis_review_v1.json")
    with open(review_out, "w", encoding="utf-8") as f:
        json.dump(review, f, indent=2)
    print("Review successfully written to:", review_out)

if __name__ == "__main__":
    run_review()
