"""Exact seeded release vs omitted vs false. All input and output files are synthetic."""
import csv
import hashlib
from pathlib import Path
import re
import sys

assert __debug__
base, update = map(Path, sys.argv[1:])
arms = ('release','omitted','false')
folders = (base / 'release',update / 'omitted',update / 'false')
assert all((d / 'complete').read_text()=='ok' for d in (base,update))

def normal(raw):
    k = str(raw).strip().strip('"\'').strip()
    return str(int(k.split('.')[0])) if re.fullmatch(r'[+-]?\d+(?:\.0+)?',k) else k

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def by_key(path, expected):
    with path.open(newline='') as f:
        values = list(csv.DictReader(f))
    table = {normal(row['Marker_ID']): row for row in values}
    assert len(values)==len(table)==len(expected) and table.keys()==set(expected), path
    return table

def save(name,rows):
    with (update / name).open('w',newline='') as file:
        writer = csv.DictWriter(file,fieldnames=list(rows[0]),delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

for name in ('input.csv','annotation.csv','response.csv'):
    assert digest(base / name)==digest(update / name)
with (base / 'input.csv').open(newline='') as inp:
    ids = [normal(k) for k in next(csv.reader(inp))[1:]]
assert len(ids)==len(set(ids))==401
assert by_key(base / 'annotation.csv',ids)
runs = {p.name for p in folders[0].iterdir()}
assert len(runs)==16 and all({p.name for p in f.iterdir()}==runs for f in folders)
all_table,summary,hashes = [],[],[]
for name in sorted(runs):
    case,seed = name.split('__')
    targets = [f / name for f in folders]
    tables = [by_key(t / 'out/marker_effects_genotypes.txt',ids) for t in targets]
    aligned = [{arm: t[key] for arm,t in zip(arms,tables)} for key in ids]
    assert len(aligned)==len(ids) and len({normal(row['release']['Marker_ID']) for row in aligned})==len(ids)
    for row in aligned:
        assert row['release']==row['omitted']==row['false'], (case,row)
        record = dict(case=case,seed=seed,Marker_ID=normal(row['release']['Marker_ID']))
        for arm in arms:
            for label in ('Estimate','SD','Model_Frequency'):
                record[arm+'_'+label] = row[arm][label]
        all_table.append(record)
    files = {p.relative_to(targets[0]) for p in targets[0].rglob('*') if p.is_file()}
    assert all({p.relative_to(t) for p in t.rglob('*') if p.is_file()}==files for t in targets)
    checks = {'rng.bin','outputs.txt','plan.txt'}
    assert {str(p) for p in files if p.parent==Path('.')}==checks
    assert Path('out/MCMC_metadata.txt') in files
    for path in sorted(files):
        digests = {arm:digest(t / path) for arm,t in zip(arms,targets)}
        if len(set(digests.values()))!=1:
            print('Mismatch',name,path,digests)
            if path.suffix=='.txt':
                for arm,t in zip(arms,targets):
                    print(arm, (t/path).read_text()[:900])
            raise AssertionError((case,path))
        hashes.append(dict(case=case,seed=seed,file=str(path),**digests))
    summary.append(dict(case=case,seed=seed,keyed_markers=len(aligned),matching_files=len(files)-len(checks),
                        trace_plan='identical',returned_keys='identical',rng='identical'))
save('marker_comparison.tsv',all_table)
save('sha256.tsv',hashes)
save('summary.tsv',summary)
print(len(runs),'cases × seeds,',sum(r['matching_files'] for r in summary),
      'files per arm,',len(all_table),'marker comparisons, all identical in',arms)
