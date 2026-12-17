from benchmark_her2 import *
from spatialtx_desktop.tissue_reference import features,train,predict,GENES

def learns(samples):
    model={'genes':GENES,'training':list(samples)}
    x=np.concatenate([v[0] for v in samples.values()])
    y=np.concatenate([v[1][0].pathology.to_numpy() for v in samples.values()])
    for key,cls in [('ES','invasive cancer'),('CS','immune infiltrate')]:
        mask=np.isin(y,[cls,'connective tissue'])
        model[key]=train(x[mask],(y[mask]==cls).astype(float))
    return model


def main(root,out,html):
    out.mkdir(exist_ok=True,parents=True)
    samples={}
    for name in IDS:
        a=read_sample(root,name)
        result=review(a,'square',True)
        s,e,q,im=result
        x=features(a,s,e)
        attach(root,name,s)
        samples[name]=(x,result)
    rows=[]
    masks=[]
    for name,(x,result) in samples.items():
        s,e,q,im=result
        model=learns({key:v for key,v in samples.items() if key!=name})
        assert name not in model['training']
        predict(x,s,e,model)
        q["reference_training"]=model["training"]
        rows+=score(name,s,e)
        for key in ['ES','CS']:
            eligible=e[key+'_ref'].notna()
            y=e.loc[eligible,key+'_ref'].values.astype(bool)
            for frac in [.05,.10]:
                rows.append(dict(sample=name,endpoint=key,method='held_out',fraction=frac,
                                 **metrics(y,e.loc[eligible,'reference_'+key],frac)))
            boundary=set(e.loc[e[key+'_ref']==1,'i'])|set(e.loc[e[key+'_ref']==1,'j'])
            domain=set(e.loc[eligible,'i'])|set(e.loc[eligible,'j'])
            for method in ('legacy_interface','interface'):
                candidates=set(s.index[s[method]])
                masks.append(dict(sample=name,endpoint=key,method=method,total=len(candidates),
                    N=len(domain),P=len(boundary),K=len(candidates&domain),TP=len(candidates&boundary)))
        if html:
            export_review(result,out/name,name+" · HER2ST")
        else:
            e.to_csv(out/(name+'.csv'),index=False)
    d=pd.DataFrame(rows)
    d.to_csv(out/'metrics.csv',index=False)
    m=pd.DataFrame(masks)
    m.to_csv(out/'masks.csv',index=False)
    print(m.groupby(['endpoint','method'])[['total','N','P','K','TP']].sum())
    summary=d.groupby(['endpoint','fraction','method'])[['N','P','K','TP']].sum()
    summary['precision']=summary.TP/summary.K
    summary['recall']=summary.TP/summary.P
    summary['macro_AP']=d.groupby(['endpoint','fraction','method']).AP.mean()
    summary.to_csv(out/"pooled.csv")
    print(summary.to_string())
    (out/"her2_reference.json").write_text(json.dumps(learns(samples),indent=2))
if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),"--csv-only" not in sys.argv)
