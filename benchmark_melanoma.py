from pathlib import Path
import sys
import anndata as ad
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from spatialtx_desktop.tissue_review import review,export_review
from spatialtx_desktop import workflow as w
def run(p,out,html):
    a=ad.read_h5ad(p)
    result=review(a)
    s,e,q,im=result
    print(q)
    print('positive R without C',((s.legacy_R>0)&~s.C_detected).sum(),((s.R>0)&~s.C_detected).sum())
    edges,_=w._knn(a.obsm['spatial'])
    print(len(edges),len(e),e.eligible.sum())
    r=round(q['diameter']/2)
    yy,xx=np.mgrid[-r:r+1,-r:r+1]
    disc=(xx**2+yy**2<=r*r).astype(float)
    for t in (20,30,40):
        z=fftconvolve((np.ptp(im,axis=2)>t).astype(float),disc/disc.sum(),mode='same').clip(0,1)
        f=map_coordinates(z,s[['y','x']].values.T,order=1)
        s['chroma'+str(t)]=np.where(s.in_frame,f,np.nan)
        for key in ('legacy_interface','interface'):
            print(t,key,sum(s[key]&(f>=.5)),s[key].sum(),np.median(f[s[key]]))
    if html:
        export_review(result,out,p.stem)
if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),"--csv-only" not in sys.argv)
