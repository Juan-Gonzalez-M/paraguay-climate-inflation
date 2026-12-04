"""E01: algebraic CDF/Brier bounds, fixed forecasts. No refitting or database."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']: os.environ[k]='1'
from pathlib import Path
import sys,json,hashlib,gzip,datetime,resource
import numpy as np
import pandas as pd

# PORT: P fixed to '12' (only the project-12 branch is ported; the other branch reads unpublished project-37
# article data). Inputs: P12_PHASE = folder holding calibration12/ and colas_estabilidad/; P12_OLD = R run folder.
ROOT=Path(__file__).resolve().parents[1]; P='12'
PHASE=Path(os.environ['P12_PHASE']).resolve(); OLD=Path(os.environ['P12_OLD']).resolve(); REALPATH={}
def rel(p):
 p=Path(p).resolve()
 try: return str(p.relative_to(ROOT))
 except ValueError: return 'external/'+p.name
O=Path(sys.argv[1]); O.mkdir(parents=True,exist_ok=False)
H=PHASE.parent  # PORT: H/'final_02/...' replaced by PHASE/... below
inputs={}; checks={}; sums=[]; written=False
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
def register(p): k=rel(p);REALPATH[k]=p;inputs[k]=dict(sha256=sha(p),bytes=p.stat().st_size);return p
def dump(p,x): p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
def bound(q,z,y):
 # Quantile inclusions F(q-)<=tau<=F(q), not a continuous-density assumption.
 tau=np.array([.1,.5,.9]); lo=np.where(q<=z[:,None],tau,0).max(1)
 hi=np.where(q>z[:,None],tau,1).min(1)
 pl,pu=1-hi,1-lo; event=y>z
 return pl,pu,np.where(event,(1-pu)**2,pl**2),np.where(event,(1-pl)**2,pu**2)
def interp(q,z,factor):
 v=np.c_[q[:,0]-factor*(q[:,1]-q[:,0])/4,q,q[:,2]+factor*(q[:,2]-q[:,1])/4]
 p=np.zeros(len(q))
 for i,w in enumerate([.1,.4,.4,.1]):
  a,b=v[:,i],v[:,i+1]; delta=b-a
  frac=np.divide(b-z,delta,out=np.zeros(len(q)),where=delta!=0)
  p+=w*np.where(delta==0,z<a,np.clip(frac,0,1))
 return p
def enrich(a):
 q=a[['q10','q50','q90']].to_numpy();y=a.observado.to_numpy();z=a.umbral.to_numpy()
 assert np.isfinite(q).all() and np.isfinite(y).all() and np.isfinite(z).all()
 assert (np.diff(q,axis=1)>=0).all()
 a=a.copy();a['evento']=(y>z).astype(int)
 for name,v in zip(['p_min','p_max','brier_min','brier_max'],bound(q,z,y)):a[name]=v
 assert ((a.p_min>=0)&(a.p_max<=1)&(a.p_min<=a.p_max)&(a.brier_min<=a.brier_max)).all()
 for f in range(3):
  p=interp(q,z,f);b=(p-a.evento.to_numpy())**2
  assert ((p>=a.p_min-1e-12)&(p<=a.p_max+1e-12)).all()
  assert ((b>=a.brier_min-1e-12)&(b<=a.brier_max+1e-12)).all()
  a['p_cola'+str(f)]=p;a['brier_cola'+str(f)]=b
 errors=y[:,None]-q;tau=np.array([.1,.5,.9]);w=2*np.maximum(tau*errors,(tau-1)*errors).mean(1)
 diff=float(np.max(abs(w-a.wis.to_numpy()))) if len(a) else 0
 assert diff<1e-9
 checks['max_error_WIS']=max(checks.get('max_error_WIS',0),diff)
 checks['tripletas']=checks.get('tripletas',0)+len(a)
 checks['empates_cuantiles']=checks.get('empates_cuantiles',0)+int((np.diff(q,axis=1)==0).any(1).sum())
 checks['umbral_igual_cuantil']=checks.get('umbral_igual_cuantil',0)+int((q==z[:,None]).any(1).sum())
 a['ancho_p']=a.p_max-a.p_min
 return a
COLS=['codigo','grupo','origen','peso','producto_IRI','h','ventana','tipo','t','fin_resultado','modelo','observado','umbral','q10','q50','q90','wis','evento','p_min','p_max','brier_min','brier_max','p_cola0','p_cola1','p_cola2','brier_cola0','brier_cola1','brier_cola2','ancho_p']
VALUE=['evento','p_min','p_max','brier_min','brier_max','brier_cola0','brier_cola1','brier_cola2','wis','ancho_p']
KEY=['dominio','ponderacion','producto_IRI','h','ventana','tipo','modelo','t','fin_resultado']
def save_aggregate(a,stream):
 global written
 a[COLS].to_csv(stream,index=False,header=not written);written=True
 domains=['todos'] if P=='12' else ['todos','FyV','alimentos','nacional','importado']
 for domain in domains:
  x=a if domain=='todos' else a[(a.grupo==domain)|(a.origen==domain)]
  for weight in (['igual'] if P=='12' else ['igual','peso2017']):
   x=x.copy();x['dominio']=domain;x['ponderacion']=weight;x['w']=1. if weight=='igual' else x.peso
   x['n']=1
   for c in VALUE:x[c]*=x.w
   sums.append(x.groupby(KEY,observed=True)[['n','w']+VALUE].sum().reset_index())

# Independent synthetic test cases include threshold ties and total collapse.
q=np.array([[0,1,2],[0,1,2],[0,1,2],[1,1,1],[0,0,2],[0,2,2]],float)
z=np.array([-1,1,3,1,0,2],float);y=np.array([0,1,4,2,0,3],float)
pl,pu,l,u=bound(q,z,y)
assert np.allclose(pl,[.9,.1,0,0,.1,0]) and np.allclose(pu,[1,.5,.1,.1,.5,.1])
pd.DataFrame(dict(q10=q[:,0],q50=q[:,1],q90=q[:,2],umbral=z,observado=y,p_min=pl,p_max=pu,brier_min=l,brier_max=u)).to_csv(O/'CASOS_SINTETICOS.csv',index=False)
if P=='12':
 path=register(PHASE/'calibration12/CUANTILES_RECALIBRADOS.csv')
 panel=register(OLD/'resultados/panel_mensual.csv')
 z=pd.read_csv(panel,usecols=['t','umbral_origen_pp']).set_index('t').umbral_origen_pp
 a=pd.read_csv(path);a=a[(a.resultado=='headline')&(a.ventana=='expansiva')&(a.metodo=='cal60')&a.modelo.isin(['base','enso','enso_clima','climatologia'])&a.observado.notna()].copy()
 a['umbral']=a.t.map(z);a=a[a.umbral.notna()];a['codigo']='headline';a['grupo']='headline';a['origen']='publico';a['peso']=1.;a['producto_IRI']='no_aplica';a['tipo']='cal60'
 assert not a.duplicated(['h','t','modelo']).any()
 assert (a.max_objetivo_cal<=a.t-2).all() and (a.fin_resultado==a.t+a.h).all()
 with gzip.open(O/'COTAS_POR_PRONOSTICO.csv.gz','wt') as f:save_aggregate(enrich(a),f)
 legacy=register(PHASE/'colas_estabilidad/PROBABILIDADES_ALTERNATIVAS.csv')
 old=pd.read_csv(legacy);old=old[old.modelo.str.startswith('CDF_')&old.observado.notna()].copy();old.modelo=old.modelo.str.replace('CDF_','',regex=False)
 audit=old.merge(enrich(a),on=['h','t','modelo'],suffixes=('_old',''),validate='m:1')
 errors=[abs(r.probabilidad-getattr(r,'p_cola'+str(int(r.tail_factor)))) for r in audit.itertuples()]
 assert len(audit)==len(old) and max(errors)<1e-12
 checks['probabilidades_heredadas']=len(errors);checks['max_error_probabilidad']=max(errors)
 expected={'todos':1}
# PORT: the non-12 branch (project 37, unpublished CPI article data) was removed; P is fixed to '12'.
M=pd.concat(sums,ignore_index=True).groupby(KEY,observed=True)[['n','w']+VALUE].sum().reset_index();del sums
M['esperados']=M.dominio.map(expected);reject=M[M.n!=M.esperados].copy();M=M[M.n==M.esperados].copy()
for c in VALUE:M[c]/=M.w
M.to_csv(O/'COTAS_POR_MES.csv',index=False);reject.to_csv(O/'EXCLUSIONES_SOPORTE.csv',index=False)
group=[k for k in KEY if k not in ['t','fin_resultado']];metrics=M.groupby(group,observed=True).agg(n=('t','size'),**{c:(c,'mean') for c in VALUE}).reset_index();metrics.to_csv(O/'METRICAS.csv',index=False)
paired=[];base=M[M.modelo=='base'];join=[c for c in KEY if c!='modelo']
Z=M.merge(base,on=join,suffixes=('','_base'),validate='m:1')
assert len(Z)==len(M)
for sample in (['toda','desde2023','sin_ventanas2020_22'] if P=='12' else ['toda']):
 x=Z.copy()
 if sample=='desde2023':x=x[x.t>=2023*12]
 if sample=='sin_ventanas2020_22':x=x[~((x.fin_resultado>=2020*12)&(x.t-14<=2022*12+11))]
 x['delta_min']=x.brier_min-x.brier_max_base;x['delta_max']=x.brier_max-x.brier_min_base
 identical=x.modelo=='base';x.loc[identical,['delta_min','delta_max']]=0
 for f in range(3):x['delta_cola'+str(f)]=x['brier_cola'+str(f)]-x['brier_cola'+str(f)+'_base']
 for k,a in x.groupby(group,observed=True):
  r=dict(zip(group,k));r.update(muestra=sample,n=len(a),eventos_mensuales_media=float(a.evento.mean()),delta_min=float(a.delta_min.mean()),delta_max=float(a.delta_max.mean()),**{'delta_cola'+str(f):float(a['delta_cola'+str(f)].mean()) for f in range(3)})
  r['signo_identificado']='igual_objeto' if r['modelo']=='base' else 'mejora' if r['delta_max']<0 else 'deterioro' if r['delta_min']>0 else 'no_identificado'
  assert all(r['delta_min']-1e-12<=r['delta_cola'+str(f)]<=r['delta_max']+1e-12 for f in range(3));paired.append(r)
pd.DataFrame(paired).to_csv(O/'COMPARACIONES.csv',index=False)
checks['filas_mensuales']=len(M);checks['filas_rechazadas_soporte']=len(reject);checks['contrastes']=len(paired)
for p,r in inputs.items():assert sha(REALPATH[p])==r['sha256']
dump(O/'INSUMOS.json',inputs)
dump(O/'RESUMEN.json',dict(proyecto=P,fecha_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),checks=checks,expected=expected,maxrss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,python=sys.version,numpy=np.__version__,pandas=pd.__version__,lectura='cotas de compatibilidad, no intervalos de confianza ni probabilidades verdaderas; cuantiles fijos y posiblemente mal calibrados'))
print(json.dumps(checks),flush=True)
