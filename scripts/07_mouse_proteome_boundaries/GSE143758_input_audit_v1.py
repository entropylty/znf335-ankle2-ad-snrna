import csv
import gzip
import hashlib
import json
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

root = Path.cwd()
src = root / 'data/source/GSE143758'
out = root / 'results/mouse_three_20261119'
matrix = next(src.glob('*7m*counts*'))
soft = next(src.glob('*family.soft.gz'))
asc = next(src.glob('*.zip'))
genes = ('Zfp335', 'Ankle2')
expected_sha = 'a4138fb1fc94c0878525bb478d2c2a88f2e8353aeb8505675d5d9efcadd47e59'
with matrix.open('rb') as f:
    sha = hashlib.file_digest(f, 'sha256').hexdigest()
assert sha == expected_sha
with gzip.open(soft, 'rt', encoding='utf8') as f:
    blocks = re.split(r'(?m)^\^SAMPLE = ', f.read())[1:]
samples = {}
for block in blocks:
    ls = block.splitlines()
    fields = defaultdict(list)
    for line in ls[1:]:
        k, sep, v = line.partition(' = ')
        if sep:
            fields[k].append(v)
    if 'Admouse_Hippocampus_7m_AllNuclei_UMIcounts.txt' not in fields['!Sample_description']:
        continue
    meta = dict(item.split(': ', 1) for item in fields['!Sample_characteristics_ch1'] if ': ' in item)
    title, = fields['!Sample_title']
    assert title not in samples
    samples[title] = {'gsm': ls[0], 'age_months': meta['age'], 'strain': meta['strain']}
assert len(samples) == 9
with zipfile.ZipFile(asc) as z:
    assert z.testzip() is None
    files = [n for n in z.namelist() if not n.endswith('/') and not n.startswith('__MACOSX/')]
    assert files and all('ASC' in n for n in files)
with gzip.open(matrix, 'rb') as f:
    nuclei = [x.strip(b'"').decode('ascii') for x in f.readline().rstrip().split(b'\t')]
    assert len(nuclei) == len(set(nuclei))
    by_nucleus = []
    for key in nuclei:
        prefix, barcode = key.rsplit('_', 1)
        assert re.fullmatch('[ACGT]+', barcode)
        by_nucleus.append(prefix)
    counts = Counter(by_nucleus)
    stats = {}
    row_count = 0
    for row in f:
        row_count += 1
        assert row.count(b'\t') == len(nuclei), (row_count, row[:50])
        symbol = row.split(b'\t',1)[0].strip(b'"').decode('ascii')
        if symbol in genes:
            assert symbol not in stats
            umi = Counter()
            detected = Counter()
            for prefix, x in zip(by_nucleus, row.rstrip().split(b'\t')[1:], strict=True):
                assert x.isdigit(), (symbol, x)
                n = int(x)
                umi[prefix] += n
                detected[prefix] += int(n > 0)
            stats[symbol] = (umi, detected)
assert set(stats) == set(genes)
rows = []
for prefix, n in sorted(counts.items()):
    title = prefix.split('_', 1)[1]
    match = samples.get(title, {})
    r = {'library_prefix': prefix, 'all_nuclei': n, 'exact_gsm': match.get('gsm', ''),
         'geo_age_months': match.get('age_months', ''), 'geo_strain': match.get('strain', '')}
    for g in genes:
        r[g + '_umi'] = stats[g][0][prefix]
        r[g + '_detected_nuclei'] = stats[g][1][prefix]
    rows.append(r)
qc_csv = out/'GSE143758_library_input_qc_v1.csv'
review = out/'GSE143758_input_review_v1.json'
with qc_csv.open('x', newline='', encoding='utf8') as f:
    w = csv.DictWriter(f, rows[0].keys())
    w.writeheader()
    w.writerows(rows)
with qc_csv.open(newline='', encoding='utf8') as f:
    reopened = list(csv.DictReader(f))
assert sum(int(x['all_nuclei']) for x in reopened) == len(nuclei)
assert sum(bool(x['exact_gsm']) for x in reopened) == 4
doc = {
    'cohort':'GSE143758', 'date':'2026-11-19', 'stage':'input_qc_reviewed',
    'matrix': str(matrix), 'bytes': matrix.stat().st_size, 'sha256':sha,
    'genes': row_count, 'unique_nuclei': len(nuclei), 'matrix_library_prefixes': len(rows),
    'source_geo': 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143758',
    'source_paper': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC9262034/',
    'geo_matrix_sample_records': samples, 'exact_library_title_matches': 4,
    'exact_match_nuclei': sum(r['all_nuclei'] for r in rows if r['exact_gsm']),
    'author_asc_zip_entries':files,
    'target_detected_all_nuclei': {g: sum(stats[g][1].values()) for g in genes},
    'target_umi_all_nuclei': {g: sum(stats[g][0].values()) for g in genes},
    'checks':['prior SHA256 exact match','matrix gzip read to EOF','all rows have expected field count',
              'matrix nucleus IDs unique','each target occurs once and counts are nonnegative integers',
              'ASC zip CRC','QC CSV reopen verifies totals'],
    'scope':'All-nuclei totals are technical coverage only, not inhibitory pseudobulk or a genotype test.',
    'qc_csv':str(qc_csv)
}
with review.open('x',encoding='utf8') as f:
    json.dump(doc,f,indent=2,ensure_ascii=False)
assert json.loads(review.read_text(encoding='utf8')) == doc
print(json.dumps(doc, indent=2, ensure_ascii=True))
