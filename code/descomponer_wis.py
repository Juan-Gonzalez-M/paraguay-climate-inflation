"""E02, fixed forecasts only. Paired WIS decomposition, no model fitting."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
import sys,json,hashlib,resource,datetime
from pathlib import Path
import numpy as np
import pandas as pd
# PORT: P fixed to '12'; P12_PHASE = folder holding calibration12/. The non-12 branch (project 37 articles) is never run.
ROOT=Path(__file__).resolve().parents[1];P='12';O=Path(sys.argv[1]);O.mkdir(parents=True,exist_ok=False)
PHASE=Path(os.environ['P12_PHASE']).resolve();H=PHASE.parent
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
KEY=['codigo','producto_IRI','h','ventana','modelo','t','fin_resultado']
if P=='12':
 src=PHASE/'calibration12/CUANTILES_RECALIBRADOS.csv';before=sha(src)
 a=pd.read_csv(src);a=a[(a.resultado=='headline')&(a.ventana=='expansiva')&(a.metodo=='cal60')&a.modelo.isin(['base','enso','enso_clima','climatologia'])&a.h.isin([1,3,6,12])&a.observado.notna()].copy()
 a['codigo']='headline';a['grupo']='headline';a['origen']='publico';a['peso']=1.;a['producto_IRI']='no_aplica'
 a=a.rename(columns={c+'_sin_cal':c+'_original' for c in ['q10','q50','q90','wis']})
 a=a.rename(columns={c:c+'_recalibrado' for c in ['q10','q50','q90','wis']})
 expected={'todos':1}
# PORT: the non-12 branch (project 37, unpublished CPI article data) was removed; P is fixed to '12'.
assert not a.duplicated(KEY).any()
components=['mediana','anchura','inferior','superior'];values=[];err=0.
for typ in ['original','recalibrado']:
 l,m,u=[a[q+'_'+typ].to_numpy() for q in ['q10','q50','q90']];y=a.observado.to_numpy()
 assert np.isfinite(np.c_[l,m,u,y]).all() and (l<=m).all() and (m<=u).all()
 vals=[abs(y-m)/3,(u-l)/15,np.maximum(l-y,0)/1.5,np.maximum(y-u,0)/1.5]
 for c,v in zip(components,vals):a[c+'_'+typ]=v;values.append(c+'_'+typ)
 total=sum(vals);err=max(err,float(np.max(abs(total-a['wis_'+typ]))));assert err<1e-10
 a['cobertura_'+typ]=((y>=l)&(y<=u)).astype(float);values+=['wis_'+typ,'cobertura_'+typ]
for c in components+['wis','cobertura']:
 a['delta_'+c]=a[c+'_recalibrado']-a[c+'_original'];values.append('delta_'+c)
assert np.max(abs(a[['delta_'+c for c in components]].sum(axis=1)-a.delta_wis))<1e-10
a[KEY+['grupo','origen','peso','observado']+[q+'_'+t for t in ['original','recalibrado'] for q in ['q10','q50','q90']]+values].to_csv(O/'DESCOMPOSICION_POR_PRONOSTICO.csv.gz',index=False,compression='gzip')
month=[];rejected=[];gkey=['producto_IRI','h','ventana','modelo','t','fin_resultado']
for d,nexp in expected.items():
 x=a if d=='todos' else a[(a.grupo==d)|(a.origen==d)]
 for w in (['igual'] if P=='12' else ['igual','peso2017']):
  b=x.copy();b['w']=1. if w=='igual' else b.peso;b['n']=1
  for c in values:b[c]*=b.w
  z=b.groupby(gkey,observed=True)[['n','w']+values].sum().reset_index();z['dominio']=d;z['ponderacion']=w
  rejected.append(z[z.n!=nexp]);z=z[z.n==nexp]
  for c in values:z[c]/=z.w
  month.append(z)
M=pd.concat(month,ignore_index=True);M.to_csv(O/'DESCOMPOSICION_POR_MES.csv',index=False)
pd.concat(rejected,ignore_index=True).to_csv(O/'EXCLUSIONES_SOPORTE.csv',index=False)
gkey=['dominio','ponderacion','producto_IRI','h','ventana','modelo']
summary=M.groupby(gkey,observed=True).agg(n=('t','size'),**{c:(c,'mean') for c in values}).reset_index();summary.to_csv(O/'DESCOMPOSICION_MEDIA.csv',index=False)
assert np.max(abs(summary[['delta_'+c for c in components]].sum(axis=1)-summary.delta_wis))<1e-10
assert before==sha(src)
record=dict(fecha_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),proyecto=P,insumo=(str(src.relative_to(ROOT)) if src.is_relative_to(ROOT) else 'external/'+src.name),sha256=before,bytes=src.stat().st_size,emisiones_pareadas=len(a),filas_mensuales=len(M),grupos=len(summary),max_error_wis=err,maxrss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,python=sys.version,numpy=np.__version__,pandas=pd.__version__)
(O/'RESUMEN.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n');print(json.dumps(record),flush=True)
