"""Standalone entry point for the separate tissue review branch."""
from pathlib import Path
import json
from datetime import datetime
import anndata as ad
from .tissue_review import review, export_review


def run(path, output, kind="visium", epithelial=False, reference=False):
    a=ad.read_h5ad(path)
    if not {"array_row","array_col"} <= set(a.obs):
        raise ValueError("Tissue Review needs obs array_row and array_col.")
    if reference and (kind!="square" or not epithelial):
        raise ValueError("The HER2ST reference is restricted to epithelial square-grid research samples.")
    result=review(a,kind,epithelial)
    spots,edges,meta,_=result
    if reference:
        from .tissue_reference import features,predict,GENES
        model=json.loads(Path(__file__).with_name("her2_reference.json").read_text())
        missing=sorted(set(GENES)-set(a.var_names))
        if len(missing)>len(GENES)*.2:
            raise ValueError("Over 20% of reference features missing. Reference disabled.")
        predict(features(a,spots,edges),spots,edges,model)
        meta["missing_genes"]["HER2ST"]=missing
        meta["reference_training"]=model["training"]
    now=datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    return export_review(result,Path(output)/("tissue_"+now),Path(path).stem)


def main():
    import argparse
    p=argparse.ArgumentParser(description="Tissue Review, fixed raw-count X only")
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--platform",choices=["square","visium"],default="visium")
    p.add_argument("--epithelial",action="store_true")
    p.add_argument("--her2-reference",action="store_true")
    args=p.parse_args()
    print(run(args.input,args.output,args.platform,args.epithelial,args.her2_reference))


if __name__=="__main__":
    main()
