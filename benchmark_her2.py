"""Reproduce the locked HER2ST benchmark. Run from the source root."""
from pathlib import Path
import json, hashlib, sys
import anndata as ad
import pandas as pd
import numpy as np
from scipy import sparse
from PIL import Image
from spatialtx_desktop.tissue_review import review, export_review

IDS = 'A1 B1 C1 D1 E1 F1 G2 H1'.split()


def read_sample(root, name):
    raw = pd.read_csv(root/(name+".tsv.gz"),sep="\t",index_col=0,dtype=None)
    sel = pd.read_csv(root/(name+"_selection.tsv"),sep="\t")
    sel.index = sel.x.astype(str)+'x'+sel.y.astype(str)
    assert sel.index.is_unique and raw.index.is_unique
    sel = sel.loc[raw.index]
    with Image.open(root/(name+".jpg")) as image:
        scale=1800/max(image.size)
        image.thumbnail((1800,1800))
        im=np.array(image.convert("RGB"))
    a=ad.AnnData(sparse.csr_matrix(raw.to_numpy()),obs=pd.DataFrame(index=raw.index),var=pd.DataFrame(index=raw.columns))
    a.obs["array_row"]=sel.y
    a.obs["array_col"]=sel.x
    a.obs["in_tissue"]=sel.selected
    a.obsm["spatial"]=sel[['pixel_x','pixel_y']].to_numpy(float)
    a.uns["spatial"]={name:dict(images=dict(hires=im),scalefactors=dict(tissue_hires_scalef=scale))}
    return a


def attach(root,name,spots):
    ref=pd.read_csv(root/(name+'_labeled_coordinates.tsv'),sep='\t')
    coords=ref.dropna(subset=['x','y']).copy()
    coord=coords[['x','y']].to_numpy()
    assert np.max(np.abs(coord-np.round(coord)))<.5
    coords.index=coords.x.round().astype(int).astype(str)+'x'+coords.y.round().astype(int).astype(str)
    assert coords.index.is_unique
    spots["pathology"]=spots.barcode.map(coords.label)
    print(name, "missing coordinates",len(ref)-len(coords),"unmatched RNA",spots.pathology.isna().sum())
    return len(ref)-len(coords)


def metrics(y,score,fraction):
    y=np.asarray(y,bool)
    vals=np.asarray(score,float)
    assert len(y)>0 and np.isfinite(vals).all()
    count=int(np.ceil(len(y)*fraction))
    _,idx,n=np.unique(-vals,return_inverse=True,return_counts=True)
    pos=np.bincount(idx,weights=y,minlength=len(n))
    k=np.minimum(n,np.maximum(0,count-(n.cumsum()-n)))
    tp=(k*pos/n).sum()
    ap=((pos.cumsum()/n.cumsum())*pos).sum()/sum(y) if y.any() else np.nan
    return dict(N=len(y),P=int(y.sum()),K=count,TP=tp,precision=tp/count,
                recall=tp/y.sum() if y.any() else np.nan,AP=ap,
                above_zero=int((vals>0).sum()),tie=int(n[np.searchsorted(n.cumsum(),count)]))


def score(name,spots,edges):
    rows=[]
    left=spots.pathology.to_numpy()[edges.i]
    right=spots.pathology.to_numpy()[edges.j]
    for endpoint,label in [('ES','invasive cancer'),('CS','immune infiltrate')]:
        classes=[label,'connective tissue']
        valid=np.isin(left,classes)&np.isin(right,classes)&edges.eligible.to_numpy()
        y=(left!=right)[valid]
        edges[endpoint+'_ref']=np.where(valid,(left!=right).astype(float),np.nan)
        if not len(y): continue
        for key in ['legacy_delta','legacy_first','CS','ES']:
            for frac in [.05,.10]:
                rows.append(dict(sample=name,endpoint=endpoint,method=key,fraction=frac,
                                 **metrics(y,edges[key].to_numpy()[valid],frac)))
    return rows


def run(root,out,html=True):
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    qc=[]
    for name in IDS:
        a=read_sample(root,name)
        result=review(a,"square",True)
        spots,edges,info,_=result
        skipped=attach(root,name,spots)
        rows+=score(name,spots,edges)
        qc.append(dict(sample=name, skipped_labels=skipped,**info))
        print(name,info,flush=True)
        if html:
            export_review(result,out/name,name+" · HER2ST")
    scores=pd.DataFrame(rows)
    scores.to_csv(out/"metrics.csv",index=False)
    pd.DataFrame(qc).to_csv(out/"qc.csv",index=False)
    summary=scores.groupby(['endpoint','fraction','method'])[['N','P','K','TP']].sum()
    summary['precision']=summary.TP/summary.K
    summary['recall']=summary.TP/summary.P
    summary['prevalence']=summary.P/summary.N
    summary['macro_AP']=scores.groupby(['endpoint','fraction','method']).AP.mean()
    summary.to_csv(out/"pooled.csv")
    print(summary.to_string())
    (out/"checksums.json").write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in root.iterdir() if f.is_file()},indent=2))
if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),"--csv-only" not in sys.argv)
