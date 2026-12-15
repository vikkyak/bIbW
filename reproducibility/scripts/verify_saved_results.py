import csv, pathlib, statistics, math
base=pathlib.Path("reproducibility/results_original")
for f in sorted(base.glob("*_fc_matrix*.csv")):
    with f.open() as stream: rows=list(csv.DictReader(stream,delimiter="\t"))
    assert len(rows)==50 and len(rows[0])==30
    assert all(math.isfinite(float(v)) for row in rows for v in row.values())
    med={key:statistics.median(float(row[key]) for row in rows) for key in rows[0]}
    assert med["Pro_F1"]==max(v for k,v in med.items() if k.endswith("_F1"))
    assert med["Pro_Sen"]==max(v for k,v in med.items() if k.endswith("_Sen"))
    print(f.name,len(rows),"Pro F1",med["Pro_F1"],"Pro sensitivity",med["Pro_Sen"],"Pro bias",med["Pro_bias"])
assert len(list(base.glob("*_fc_matrix*.csv")))==6
