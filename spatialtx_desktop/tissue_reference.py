"""Exploratory, post-primary patient-held-out experiment. No image or pathologist label as input features."""
import numpy as np
from scipy.special import expit
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from .workflow import DEFAULT_C_GENES, DEFAULT_S_GENES
from .tissue_review import EPITHELIAL
GENES = DEFAULT_C_GENES+DEFAULT_S_GENES+EPITHELIAL+[
    "PTPRC","CD3D","CD3E","CD2","CD74","MS4A1","CD79A","CD68","LYZ","C1QA",
    "COL6A1","SPARC","ACTA2","TAGLN","FAP","PDGFRA","VIM","KRT14","KRT5","MUC1","ERBB2","ESR1"]


def features(a, spots, edges):
    valid=spots.valid.to_numpy()
    idx=a.var_names.get_indexer(GENES)
    x=np.zeros((len(a),len(idx)))
    mat=a.X[:,idx[idx>=0]]
    x[:,idx>=0]=mat.toarray() if hasattr(mat,'toarray') else mat
    x=np.log1p(10000*x/np.maximum(1,spots.depth.to_numpy()[:,None]))
    e=edges[edges.eligible]
    adj=csr_matrix((np.ones(len(e)),(e.i,e.j)),shape=(len(a),len(a)))
    adj=adj+adj.T
    z=x.copy()
    for _ in range(2):
        z=.5*(z+(adj@z)/np.maximum(1,adj.sum(1).A))
    return np.column_stack((x,z))


def train(x,y):
    if len(np.unique(y))!=2:
        raise ValueError("Both tissue classes are required")
    mu=x.mean(0)
    sd=np.maximum(.1,x.std(0))
    z=np.column_stack(((x-mu)/sd,np.ones(len(y))))
    weights=.5/np.where(y,y.mean(),1-y.mean())
    def objective(b):
        v=z@b
        penalty=np.r_[.01*b[:-1],0.]
        loss=weights@(np.logaddexp(0,v)-v*y)/len(y)+.5*penalty@b
        return loss, z.T@(weights*(expit(v)-y))/len(y)+penalty
    opt=minimize(objective,np.zeros(z.shape[1]),method='L-BFGS-B',jac=True)
    if not opt.success:
        raise ValueError(opt.message)
    return dict(mean=mu.tolist(),scale=sd.tolist(),coef=opt.x[:-1].tolist(),intercept=float(opt.x[-1]))


def predict(features,spots,edges,model):
    if model.get('genes')!=GENES:
        raise ValueError("Unexpected reference gene list")
    for k in ('ES','CS'):
        par=model[k]
        z=(features-np.asarray(par["mean"]))/np.asarray(par["scale"])
        p=expit(z@np.asarray(par["coef"])+par["intercept"])
        if not np.isfinite(p).all():
            raise ValueError("Invalid reference coefficients")
        p[~spots.valid.to_numpy()]=np.nan
        spots["reference_"+k]=p
        i,j=edges.i.to_numpy(),edges.j.to_numpy()
        edges["reference_"+k]=p[i]*(1-p[j])+(1-p[i])*p[j]
