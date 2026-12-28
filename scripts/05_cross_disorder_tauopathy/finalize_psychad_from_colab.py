"""Finalize PsychAD donor counts and receipt from SHA256-verified Colab Census projection."""
import hashlib, json
from pathlib import Path
import numpy as np, pandas as pd

B = Path(__file__).resolve().parent
G = B.parent / 'tauopathy_cross_disease_gate_v1_20261210'
X = B.parent / 'PsychAD_direct_crosswalk_v1_20261125'
C = B.parent / 'PsychAD_two_gene_counts_v1_20261125'

def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def sha(p):
    with open(p, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def dump(name, obj):
    (B / name).write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')

assert sha(B / 'PLAN.md') == read(B / 'plan_freeze_receipt.json')['plan_sha256']
colab_rec = read(B / 'psychad_colab_receipt.json')
assert colab_rec['state'] == 'PASS_colab_projection'
assert sha(B / 'psychad_projection_colab.npz') == colab_rec['output_sha256']

labels = {
    'AD': 'Alzheimer disease',
    'Control': 'normal',
    'tauopathy': 'tauopathy',
    'LBD': 'Lewy body dementia',
    'VaD': 'vascular dementia',
    'FTD': 'frontotemporal dementia',
}
ns = dict(zip(labels, [332, 264, 29, 32, 27, 10]))
nc = dict(zip(labels, [181652, 162851, 16655, 24728, 19230, 4055]))
gids = {'ZNF335': 11128, 'ANKLE2': 8352}

meta_file = G / 'psychad_donor_metadata_snapshot.csv'
old_file = C / 'donor_counts.csv'
old_nuc = C / 'exact_cell_counts.npz'
xwalk = X / 'verified_crosswalk.npz'
assert sha(xwalk) == read(X / 'independent_review.json')['crosswalk_sha256']
hist = read(C / 'extraction_receipt.json')
assert all(sha(f) == hist['files'][f.name] for f in [old_file, old_nuc])
assert read(B / 'psychad_identity_receipt.json')['state'] == 'PASS'

m = pd.read_csv(meta_file, dtype={'donor_id': str})
m = m[m.gate20 & m.disease.isin(labels.values())].copy()
m = m[
    (~m.disease.isin(['Alzheimer disease', 'normal']))
    | ((m.disease == 'Alzheimer disease') & (m.AD == 1) & (m.Control == 0))
    | ((m.disease == 'normal') & (m.AD == 0) & (m.Control == 1))
]
m['group'] = m.disease.map({v: k for k, v in labels.items()})
assert m.groupby('group').size().to_dict() == ns and m.groupby('group').n_IN.sum().to_dict() == nc

with np.load(B / 'psychad_coordinates.npz', allow_pickle=False) as z:
    c = {k: z[k] for k in z.files}
with np.load(B / 'psychad_projection_colab.npz', allow_pickle=False) as z:
    sel = z['coordinate']
    values = z['values']

assert np.array_equal(sel, c['coordinate'])
assert values.shape == (len(sel), 2) and np.isfinite(values).all() and (values >= 0).all()

with np.load(old_nuc, allow_pickle=False) as zz:
    i = np.searchsorted(sel, zz['census_coordinate'])
    assert np.array_equal(sel[i], zz['census_coordinate'])
    assert np.array_equal(values[i], np.column_stack([zz[g] for g in gids]))
assert (c['depth'] >= values.sum(axis=1)).all()

p = pd.DataFrame(dict(
    census_coordinate=sel,
    h5ad_row=c['h5ad_row'],
    donor_id=c['donor'],
    library_raw_sum=c['depth'],
    ZNF335_UMI=values[:, 0],
    ANKLE2_UMI=values[:, 1],
))
for g in gids:
    p[g + '_positive_nuclei'] = (p[g + '_UMI'] > 0).astype(int)

keys = list(p.columns[3:])
a = p.groupby('donor_id')[keys].sum()
a['n_inhibitory'] = p.groupby('donor_id').size()
d = m.merge(a, left_on='donor_id', right_index=True, validate='one_to_one').rename(columns={'Age': 'age'})
assert (d.n_IN == d.n_inhibitory).all() and d.n_inhibitory.sum() == len(p)
assert np.array_equal(d[keys].sum().to_numpy(), p[keys].sum().to_numpy())

old = pd.read_csv(old_file, dtype={'donor': str}).rename(columns={'donor': 'donor_id'}).set_index('donor_id').sort_index()
new = d[d.group.isin(['AD', 'Control'])].set_index('donor_id').sort_index()
assert len(old) == 596 and old.index.equals(new.index)
olddiff = {k: int(np.count_nonzero(old[k].to_numpy() != new[k].to_numpy())) for k in old.columns}
assert not any(olddiff.values()), olddiff
for k in old.columns:
    d.loc[d.donor_id.isin(old.index), k] = old.loc[d.loc[d.donor_id.isin(old.index), 'donor_id'], k].to_numpy()

p.to_csv(B / 'psychad_in_nuclei.csv.gz', index=False, compression={'method': 'gzip', 'mtime': 0})
d.drop(columns=['obs_IN_depth_sum', 'obs_IN_depth_nucleus_median', 'n_valid_depth']).to_csv(
    B / 'psychad_cross_disease_counts.csv', index=False
)
dump('psychad_extraction_receipt.json', dict(
    state='PASS',
    extraction_transport='US Google Colab CPU runtime querying pinned CELLxGENE Census S3 release 2025-11-17 directly in 16 batches, SHA256 verified locally against 344,503 historical nuclei and 596 donors',
    colab_projection_sha256=colab_rec['output_sha256'],
    donors=len(d),
    nuclei=len(p),
    reference_donors_reused=596,
    reference_nuclei_exact=len(i),
    all_old_fields_discrepancies=olddiff,
    raw_depth_source='exact same-release Census obs.raw_sum, pinned source and 100% legacy bridge; not obs/n_counts',
    input_sha256={str(f.relative_to(B.parents[1])): sha(f) for f in [old_file, old_nuc, xwalk, meta_file]},
    outputs={k: sha(B / k) for k in ['psychad_cross_disease_counts.csv', 'psychad_in_nuclei.csv.gz']},
))
print(f"PASS: 694 donors ({len(p)} nuclei) written; 596 reference donors 10/10 fields zero-diff: {olddiff}")
