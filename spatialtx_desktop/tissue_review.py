"""Opt-in tissue review. No modification of the legacy Main Mapper scores."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import sparse
from . import workflow as w
from .weighted_boundary import weighted_boundary

EPITHELIAL = ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7"]


def lattice(grid, kind):
    if kind not in {"visium", "square"}:
        raise ValueError("Choose visium (standard hex) or square.")
    if not np.isfinite(grid).all() or not np.equal(grid, np.round(grid)).all():
        raise ValueError("Integer array coordinates required.")
    if kind == "visium" and len(np.unique(grid.sum(1) % 2)) > 1:
        raise ValueError("Invalid Visium parity. Check platform and array coordinates.")
    loc = {tuple(row): i for i, row in enumerate(grid.astype(int))}
    if len(loc) != len(grid):
        raise ValueError("Duplicate grid sites. Use one section at a time.")
    steps = [(0, 2), (1, 1), (1, -1)] if kind == "visium" else [(0, 1), (1, 0)]
    pairs = [(i, loc[r+dr, c+dc]) for (r,c), i in loc.items()
             for dr,dc in steps if (r+dr, c+dc) in loc]
    if not pairs:
        raise ValueError("No adjacent sites. Check platform.")
    return np.array(pairs, int).T


def geometry(a):
    xy, _, status, _ = w._extract_coords(a)
    if status != "PASS" or len(np.unique(xy, axis=0)) != len(xy):
        raise ValueError("Unique finite obsm['spatial'] coordinates required.")
    if not a.obs_names.is_unique or not a.var_names.is_unique:
        raise ValueError("Unique barcodes and gene names required.")
    for col, axis in (("pxl_col_in_fullres", 0), ("pxl_row_in_fullres", 1)):
        if col in a.obs and not np.allclose(xy[:, axis], a.obs[col], atol=.01):
            raise ValueError("Pixel coordinates disagree with obsm. Check x/y and scale.")
    libs = a.uns.get("spatial", {})
    if len(libs) > 1 or any(k in a.obs and a.obs[k].nunique() > 1
                            for k in ("library_id", "sample_id", "slide_id")):
        raise ValueError("Split multiple sections before review.")
    lib = next(iter(libs.values()), {})
    for key in ("hires", "lowres"):
        if key in lib.get("images", {}):
            im = np.asarray(lib["images"][key])
            scale = float(lib.get("scalefactors", {}).get("tissue_"+key+"_scalef", np.nan))
            if not np.isfinite(scale) or scale <= 0 or im.ndim != 3 or im.shape[2] not in (3,4):
                raise ValueError("RGB image and positive matching scale required.")
            if not np.isfinite(im).all() or im.min() < 0 or im.max() > 255:
                raise ValueError("Expected finite RGB values in 0..1 or 0..255.")
            pixels = xy * scale
            inside = ((pixels >= 0) & (pixels < im.shape[1::-1])).all(1)
            d = float(lib["scalefactors"].get("spot_diameter_fullres", 0)) * scale
            rgb = (im[:, :, :3] * (255 if im.max() <= 1 else 1)).astype('uint8')
            return xy, pixels, inside, rgb, d, scale
    return xy, xy.copy(), np.ones(len(xy), bool), None, 0., 1.


def contrast(u, v, du, dv, i, j, allowed):
    # Opposing decreases across an edge. Require detection on each higher side.
    a, b = u[i]-u[j], v[j]-v[i]
    forward = np.where(du[i] & dv[j], np.minimum(a,b), 0.)
    reverse = np.where(du[j] & dv[i], np.minimum(-a,-b), 0.)
    return np.where(allowed, np.maximum(0., np.maximum(forward, reverse)), 0.)


def review(a, kind="visium", epithelial=False):
    xy, pixels, inside, image, diameter, scale = geometry(a)
    grid = a.obs[["array_row", "array_col"]].to_numpy(float)
    i,j = lattice(grid, kind)
    tissue = np.ones(a.n_obs, bool)
    if "in_tissue" in a.obs:
        v = pd.to_numeric(a.obs["in_tissue"], errors="coerce")
        if not v.isin([0,1]).all():
            raise ValueError("in_tissue must contain 0/1.")
        tissue = v.to_numpy(bool)
    matrix, _, _ = w.resolve_input(a, scale="raw_counts")
    depth = np.asarray(matrix.sum(axis=1), float).ravel()
    valid = tissue & inside & (depth > 0)
    if valid.sum() < 3:
        raise ValueError("Too few valid sites. Examine the image and scale.")
    baseline, legacy = w.score_adata(a, w.DEFAULT_C_GENES, w.DEFAULT_S_GENES)
    report = dict(platform=kind, spots=len(a), usable=int(valid.sum()),
                  outside=int((~inside).sum()) if image is not None else None,
                  image_scale=scale if image is not None else None,
                  missing_genes={}, settings="X raw counts, log1p per 10000, fixed panels, q80/q80/q60")
    def program(name, genes):
        idx, _, miss = w._gene_indices(a, genes)
        report["missing_genes"][name] = miss
        if len(idx) < 2:
            raise ValueError("Less than two available genes in "+name)
        mat = w._dense(matrix[:, idx]).astype(float)
        det = mat.sum(1) > 0
        z = np.full(len(a), np.nan)
        z[valid] = w._zscore_columns(np.log1p(mat[valid]*10000/depth[valid,None])).mean(1)
        return z, det
    C,dc = program("C",w.DEFAULT_C_GENES)
    S,ds = program("S",w.DEFAULT_S_GENES)
    R = C-S
    support = valid & (dc|ds) & ((R<=0)|dc) & ((R>=0)|ds)
    R[~support] = np.nan
    allowed = valid[i] & valid[j]
    def graph(mask):
        m = sparse.csr_matrix((np.ones(mask.sum()), (i[mask],j[mask])), shape=(len(a),len(a)))
        return m+m.T
    net = graph(allowed)
    degree = np.asarray(net.sum(1)).ravel()
    def smooth(z):
        return .5*(z + net @ np.nan_to_num(z)/np.maximum(1,degree))
    usable = support[i] & support[j]
    rnet = graph(usable)
    nr = np.asarray(rnet.sum(1)).ravel()
    dif = np.abs(R[i[usable]]-R[j[usable]])
    grad = np.zeros(len(a))
    np.add.at(grad,i[usable],dif)
    np.add.at(grad,j[usable],dif)
    G = grad / np.where(nr>0,nr,np.nan)
    co = valid & dc & ds & w._high_quantile(C,.8) & w._high_quantile(S,.8)
    new = co & w._high_quantile(G,.6)
    old = legacy['interface']
    frame = pd.DataFrame(dict(barcode=a.obs_names, x=pixels[:,0], y=pixels[:,1],
        array_row=grid[:,0],array_col=grid[:,1], depth=depth, in_tissue=tissue,
        in_frame=inside if image is not None else pd.NA, valid=valid,
        C_detected=dc,S_detected=ds,R_supported=support,neighbors=degree,G_neighbors=nr,
        legacy_R=legacy["R"],legacy_interface=old,C=C,S=S,R=R,G=G,co_high=co,interface=new))
    delta = np.abs(legacy["R"][i]-legacy["R"][j])
    first = (old[i]|old[j])*(1+delta.max())+delta
    edges = pd.DataFrame(dict(i=i,j=j,barcode_i=a.obs_names[i],barcode_j=a.obs_names[j],
        eligible=allowed,legacy_delta=delta,legacy_first=first,
        CS=contrast(smooth(C),smooth(S),dc,ds,i,j,allowed)))
    # Match benchmark_direction.py, not the depth-normalized Tissue Review branch.
    axes, dd, weighted = weighted_boundary(
        legacy["C"], legacy["S"], legacy["C_activity"], legacy["S_activity"], i, j)
    frame["activity_A"] = np.where(valid, axes.activity_A, np.nan)
    frame["direction_D"] = np.where(valid, axes.direction_D, np.nan)
    frame["coactivation_Q"] = np.where(valid, axes.ca_strength, np.nan)
    edges["direction_delta"] = np.where(allowed, dd, np.nan)
    edges["W"] = np.where(allowed, weighted, np.nan)
    report.update(W_source="Main Mapper fixed panels, pre-centering (" +
                  baseline["expression_transform"] + ")", W_experimental=True,
                  W_defined=int(edges.W.notna().sum()),
                  W_unavailable=int((allowed & ~np.isfinite(weighted)).sum()))
    if epithelial:
        E,de = program("E",EPITHELIAL)
        frame["E"] = E
        edges["ES"] = contrast(smooth(E),smooth(S),de,ds,i,j,allowed)
    report.update(R_supported=int(support.sum()),both_undetected=int((~dc&~ds).sum()),
                  no_G=int(np.isnan(G).sum()),direct_edges=int(allowed.sum()),
                  legacy_candidates=int(old.sum()),review_candidates=int(new.sum()),
                  shared=int((old&new).sum()),diameter=diameter if np.isfinite(diameter) and diameter>0 else 0.)
    return frame, edges, report, image


def export_review(result, folder, title):
    from .tissue_view import render
    spots, edges, meta, im = result
    folder = Path(folder)
    folder.mkdir(parents=True,exist_ok=False)
    spots.to_csv(folder/"spots.csv",index=False)
    edges.to_csv(folder/"edges.csv",index=False)
    (folder/"qc.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding="utf-8")
    dest=folder/"review.html"
    dest.write_text(render(spots,edges,meta,im,title),encoding="utf-8")
    return dest
