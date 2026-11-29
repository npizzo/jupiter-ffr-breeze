from pathlib import Path
import csv, json, hashlib, datetime, statistics

root = Path('/scratch3/workspace/nicholas_pizzo_uri_edu-jupiter-cai-benchmark-20261127')
comparison = root / 'b0-resolution-comparison-v1'
result = {'status': 'HOLD', 'full_fine_comparison': 'PENDING',
          'timestamp_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
          'window': [416, 464], 'cases': {},
          'reason': 'Completed coarse-fixed-length branch exceeds predeclared 20% cutoff vorticity-variance limit. Both coarse branches must pass; B7 not released.',
          'qualification': 'Exploratory engineering screen, not proof of numerical pathology or a literature error bound. Fine-grid comparisons remain pending.'}
for case in ('coarse-native', 'coarse-fixed-length'):
    source = comparison / case / 'resolution-diagnostics.csv'
    rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(source.open()) if 416 <= float(row['time']) <= 464]
    assert [r['time'] for r in rows] == list(range(416, 465, 4))
    stats = {k: statistics.mean(row[k] for row in rows) for k in rows[0]}
    checks = {key: stats[key] < threshold for key, threshold in [('velocity_cutoff_fraction', .05), ('w_cutoff_fraction', .05), ('zeta_cutoff_fraction', .20)]}
    result['cases'][case] = {'mean': stats, 'cutoff_checks': checks, 'frames': len(rows), 'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest()}
assert not all(result['cases']['coarse-fixed-length']['cutoff_checks'].values())
out = comparison / 'completed-coarse-review.json'
out.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
