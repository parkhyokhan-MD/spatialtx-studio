"""Exploratory comparison on previously examined HER2ST sections. No model fitting.
Scores use only RNA. Labels limit the evaluation, after scoring. Zero evidence
edges receive last rank, with expected hits for ties. Also compare common support.
"""
from pathlib import Path
import sys
import pandas as pd
import numpy as np
from benchmark_her2 import IDS, metrics, read_sample, attach, score
from spatialtx_desktop.weighted_boundary import weighted_boundary
from spatialtx_desktop.tissue_review import review


def score_edges(spots, edges):
    i,j=edges.i.to_numpy(),edges.j.to_numpy()
    _,delta,weighted=weighted_boundary(spots.C,spots.S,spots.C_input_mean,spots.S_input_mean,i,j)
    assert np.allclose(np.abs(spots.R.to_numpy()[i]-spots.R.to_numpy()[j]),edges.legacy_delta)
    return pd.DataFrame(dict(legacy_delta=edges.legacy_delta,legacy_first=edges.legacy_first,
        direction_delta=delta,weighted_delta=weighted))


def from_raw(root):
    """Score sections first. Pathology is joined only after all RNA scores are fixed."""
    for name in IDS:
        spots, edges, _, _ = review(read_sample(root, name), "square", epithelial=True)
        attach(root, name, spots)
        if spots.pathology.isna().any():
            raise ValueError(f"Unmatched spots in {name}")
        score(name, spots, edges)
        z = edges[["legacy_delta", "legacy_first", "direction_delta", "W"]]
        yield name, edges, z.rename(columns={"W": "weighted_delta"})


def from_exports(run, refs):
    for name in IDS:
        s=pd.read_csv(run/name/"mapper_review.csv", float_precision="round_trip")
        e=pd.read_csv(refs/name/"edges.csv", float_precision="round_trip")
        for side in ["i","j"]:
            if not np.array_equal(s.barcode.to_numpy()[e[side]],e["barcode_"+side].to_numpy()):
                raise ValueError(f"Barcode order mismatch in {name}")
        yield name, e, score_edges(s,e)


def summarize(inputs,out):
    out.mkdir(parents=True, exist_ok=True)
    rows=[]
    for name,e,z in inputs:
        for endpoint in ["CS","ES"]:
            y=e[endpoint+"_ref"]
            for subset,mask in [("all",y.notna()),("common",y.notna()&z.direction_delta.notna())]:
                if not mask.any(): continue
                for k in z.columns:
                    for frac in [.05,.10]:
                        rows.append(dict(sample=name,endpoint=endpoint,subset=subset,method=k,
                                         fraction=frac,unsupported=int(z[k][mask].isna().sum()),
                                         **metrics(y[mask],z[k][mask].fillna(-1),frac)))
    df=pd.DataFrame(rows)
    df.to_csv(out/"direction_by_sample.csv",index=False)
    pooled=df.groupby(["subset","endpoint","fraction","method"])[["N","P","K","TP","unsupported"]].sum()
    pooled["precision"]=pooled.TP/pooled.K
    pooled["recall"]=pooled.TP/pooled.P
    pooled.to_csv(out/"direction_summary.csv")
    print(pooled.round(4).to_string())


def compare(run,refs,out):
    summarize(from_exports(run,refs), out)


if __name__=="__main__":
    if len(sys.argv)!=4:
        raise SystemExit("Usage: python benchmark_direction.py --raw HER2ST_DIR OUTPUT\n"
                         "   or: python benchmark_direction.py MAPPER_DIR REF_DIR OUTPUT")
    if sys.argv[1]=="--raw":
        summarize(from_raw(Path(sys.argv[2])), Path(sys.argv[3]))
    else:
        compare(*map(Path,sys.argv[1:4]))
