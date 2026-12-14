"""Local project 12 functions. No database access or shared writes."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import json, hashlib, datetime, time, resource
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student
# PORT: paths are relative to this repository. OLD (the R run that holds resultados/panel_mensual.csv and
# resultados/pronosticos_{cuantiles,colas}.csv) is given by the environment variable P12_OLD (set by
# run_parity.sh); PREVIEW is data/derived. EXTRACT37 (unpublished CPI article extraction) and BASE removed.
ROOT=Path(__file__).resolve().parents[1]
OLD=Path(os.environ.get('P12_OLD',str(ROOT/'results/_runs/current/r'))).resolve()
PREVIEW=ROOT/'data/derived'
def rel(p):
    # PORT: provenance paths are recorded relative to the repo when possible, else by file name only.
    p=Path(p).resolve()
    try:return str(p.relative_to(ROOT))
    except ValueError:return 'external/'+p.name
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def month(x): return int(str(x)[:4])*12+int(str(x)[5:7])-1
def date(t): return f'{t//12:04d}-{t%12+1:02d}-01'
def save(df,p): pd.DataFrame(df).to_csv(p,index=False)
def dump(x,p): Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
def lag(x,k): return pd.Series(x).shift(k).to_numpy()
def mm(a,b): return np.einsum('ij,jk->ik',a,b,optimize=False)
def mv(a,b): return np.einsum('ij,j->i',a,b,optimize=False)
def wis(y,q):
    q=np.asarray(q); return 2*np.mean((np.array([.1,.5,.9])-(np.asarray(y)[...,None]<q))*(np.asarray(y)[...,None]-q),axis=-1)
def fit(y,X,t,bw=13):
    y=np.asarray(y);X=np.asarray(X);t=np.asarray(t,dtype=int)
    assert len(np.unique(t))==len(t) and np.isfinite(X).all() and np.isfinite(y).all()
    n,k=X.shape; assert n>k and np.linalg.matrix_rank(X)==k
    Q,R=np.linalg.qr(X,mode='reduced');inv=np.linalg.solve(R,np.eye(k));bread=mm(inv,inv.T)
    b=np.linalg.solve(R,mv(Q.T,y));u=y-mv(X,b);score=mm(X,bread)*u[:,None]*np.sqrt(n/(n-k))
    lo,hi=t.min(),t.max();full=np.zeros((hi-lo+1,k));full[t-lo]=score
    V=hac_scores(full,bw);se=np.sqrt(np.maximum(0,np.diag(V)))
    return dict(b=b,V=V,se=se,score=score,t=t,n=n,k=k,condition=float(np.linalg.cond(X)),residual=u)
def hac_scores(score,bw):
    V=mm(score.T,score)
    for l in range(1,min(bw,len(score)-1)+1):
        a=mm(score[l:].T,score[:-l]);V+=(1-l/(bw+1))*(a+a.T)
    return (V+V.T)/2
def paired(delta,t,bw):
    delta=np.asarray(delta);mean=float(np.mean(delta));n=len(delta)
    empty=dict(n=n,delta=mean,se=None,lower=None,upper=None,p=None)
    if n<24:return dict(**empty,estado='menos24_objetivos')
    if np.ptp(delta)==0:return dict(**empty,estado='sin_variacion_empirica')
    f=fit(delta,np.ones((n,1)),t,bw);se=f['se'][0];c=student.ppf(.975,n-1)
    if se<=1e-12:return dict(**empty,estado='varianza_HAC_degenerada')
    return dict(n=n,delta=mean,se=float(se),lower=float(mean-c*se),upper=float(mean+c*se),p=float(2*student.sf(abs(mean/se),n-1)),estado='estimado_HAC_aproximado')
def seal(out,inputs,start,extra=None):
    inputs={rel(f):sha(f) for f in inputs}
    result={'estado':'ejecutada','fecha_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'segundos':time.monotonic()-start,'rss_max_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'inputs':inputs,'codigo':{rel(p):sha(p) for p in (ROOT/'code').glob('*.py')},'outputs':{str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file() and p.name not in ['ejecucion.json','reserva_calculo.json','stdout.log','stderr.log']},'duckdb':'no_abierta','privacidad':'local','revision_humana':'no_atribuida'}
    if extra:result.update(extra)
    dump(result,out/'ejecucion.json')
