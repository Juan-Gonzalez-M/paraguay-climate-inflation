"""Embargoed sequential recalibration of frozen distributions and probabilities."""
from common12 import *
from scipy.special import expit,logit
from scipy.optimize import brentq
import sys
start=time.monotonic();out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
q=pd.read_csv(OLD/'resultados/pronosticos_cuantiles.csv',usecols=lambda c:not c.startswith('coef'))
forecasts=[];tails=[];attempts=[];metrics=[];contrasts=[];calibration=[];blocks=[]
for key,g in q.groupby(['resultado','h','ventana','modelo'],sort=True):
    g=g.sort_values('t');T=g.t.to_numpy();ends=g.fin_resultado.to_numpy();Y=g.observado.to_numpy();Q=g[['q10','q50','q90']].to_numpy()
    for i in range(len(g)):
        ids=np.flatnonzero((ends<=T[i]-2)&np.isfinite(Y))
        for method in ['cal60','cal_expansiva']:
            train=ids[-60:] if method=='cal60' else ids
            if len(train)<36:continue
            assert np.all(ends[train]<=T[i]-2)
            errors=Y[train,None]-Q[train]
            shifts=np.array([np.quantile(errors[:,j],tau,method='linear') for j,tau in enumerate([.1,.5,.9])])
            raw=Q[i]+shifts;values=np.sort(raw)
            forecasts.append(dict(resultado=key[0],h=int(key[1]),ventana=key[2],modelo=key[3],metodo=method,t=int(T[i]),fin_resultado=int(ends[i]),n_cal=len(train),max_objetivo_cal=int(ends[train].max()),min_origen_cal=int(T[train].min()),max_origen_cal=int(T[train].max()),observado=float(Y[i]),q10=float(values[0]),q50=float(values[1]),q90=float(values[2]),q10_shift=float(shifts[0]),q50_shift=float(shifts[1]),q90_shift=float(shifts[2]),cruce_cal=bool(np.any(np.diff(raw)<0)),q10_sin_cal=float(Q[i,0]),q50_sin_cal=float(Q[i,1]),q90_sin_cal=float(Q[i,2])))
f=pd.DataFrame(forecasts);n_quantile_forecasts=len(f)
f['wis']=wis(f.observado.to_numpy(),f[['q10','q50','q90']].to_numpy());f['wis_sin_cal']=wis(f.observado.to_numpy(),f[['q10_sin_cal','q50_sin_cal','q90_sin_cal']].to_numpy())
f['cobertura']=((f.observado>=f.q10)&(f.observado<=f.q90)).astype(float);f['mae']=abs(f.observado-f.q50)
f['cobertura_sin_cal']=((f.observado>=f.q10_sin_cal)&(f.observado<=f.q90_sin_cal)).astype(float)
save(f,out/'CUANTILES_RECALIBRADOS.csv');del forecasts,q
def groupsamples(g):
    # Calendar windows: evaluate known history, never label these as untouched holdouts.
    yield 'toda',g
    yield '2010_2019',g[g.fin_resultado<month('2020-01')]
    yield '2020_2022',g[(g.t>=month('2020-01'))&(g.fin_resultado<=month('2022-12'))]
    yield '2023_2026',g[g.t>=month('2023-01')]
    yield 'sin_2020_2022_ventana_anual',g[~((g.fin_resultado>=month('2020-01'))&(g.t-14<=month('2022-12')))]
for key,g in f[f.observado.notna()].groupby(['resultado','h','ventana','modelo','metodo']):
    for sample,z in groupsamples(g):
        if len(z)<12:continue
        meta=dict(resultado=key[0],h=int(key[1]),ventana=key[2],modelo=key[3],metodo=key[4],muestra=sample)
        metrics.append(dict(**meta,n=len(z),wis=float(z.wis.mean()),wis_sin_cal=float(z.wis_sin_cal.mean()),cobertura80=float(z.cobertura.mean()),cobertura_sin_cal=float(z.cobertura_sin_cal.mean()),ancho=float((z.q90-z.q10).mean()),mae=float(z.mae.mean()),bajo10=float((z.observado<z.q10).mean()),sobre90=float((z.observado>z.q90).mean())))
        if len(z)>=24:contrasts.append(dict(**meta,comparacion='calibrado_menos_original',**paired(z.wis-z.wis_sin_cal,z.t,max(12,key[1]+2))))
        # Approximate calendar HAC calibration uncertainty. Overlap is not iid Bernoulli.
        if sample=='toda':
            for j,tau in enumerate([.1,.5,.9]):
                hit=(z.observado<=z[['q10','q50','q90'][j]]).astype(float)-tau
                calibration.append(dict(**meta,tau=tau,**paired(hit,z.t,max(12,key[1]+2))))
# Compare model families on identical postcalibration origins, outcomes and method.
base=f[(f.modelo=='base')&f.observado.notna()]
for model in ['enso','enso_clima','random_walk','climatologia']:
    z=f[(f.modelo==model)&f.observado.notna()].merge(base,on=['resultado','h','ventana','metodo','t'],suffixes=('','_base'),validate='1:1')
    for key,g in z.groupby(['resultado','h','ventana','metodo']):
        if len(g)<24:continue
        contrasts.append(dict(resultado=key[0],h=int(key[1]),ventana=key[2],modelo=model,metodo=key[3],muestra='toda',comparacion='modelo_menos_base_calibrados',**paired(g.wis-g.wis_base,g.t,max(12,key[1]+2))))
save(metrics,out/'METRICAS_CUANTILES.csv');save(contrasts,out/'CONTRASTES_WIS.csv');save(calibration,out/'CALIBRACION_CUANTILES.csv')
# Paired moving-block uncertainty for main comparisons/calibration, fixed L12/L24.
rng=np.random.default_rng(120611)
for key,g in f[(f.resultado=='headline')&(f.ventana=='expansiva')&(f.metodo=='cal60')&f.h.isin([1,6,12])&f.observado.notna()].groupby(['h','modelo']):
    g=g.sort_values('t');assert np.all(np.diff(g.t)==1)
    val=np.column_stack([g.wis-g.wis_sin_cal,g.cobertura,g.cobertura_sin_cal])
    for L in [12,24]:
        n=len(g);starts=rng.integers(0,n-L+1,size=(1999,int(np.ceil(n/L))))
        ii=(starts[:,:,None]+np.arange(L)).reshape(1999,-1)[:,:n];bm=val[ii].mean(axis=1)
        for j,name in enumerate(['delta_WIS','cobertura80','cobertura80_original']):
            blocks.append(dict(h=int(key[0]),modelo=key[1],L=L,n=n,estadistico=name,estimacion=float(val[:,j].mean()),lower=float(np.quantile(bm[:,j],.025)),upper=float(np.quantile(bm[:,j],.975))))
save(blocks,out/'BLOQUES_CUANTILES.csv');del f,base,z
# Probability recalibration: comparable threshold must already equal current-origin threshold.
tc=pd.read_csv(OLD/'resultados/pronosticos_colas.csv',usecols=lambda c:c!='coeficientes');tc=tc[(tc['lambda']==1)|(tc['lambda']==0)]
for key,g in tc.groupby(['h','ventana','modelo','lambda']):
    g=g.sort_values('t');T=g.t.to_numpy();ends=g.fin_resultado.to_numpy();Y=g.observado.to_numpy();P=g.probabilidad.to_numpy();threshold=g.umbral.to_numpy()
    for i in range(len(g)):
        ids=np.flatnonzero((ends<=T[i]-2)&np.isfinite(Y)&(threshold==threshold[i]));ids=ids[-60:]
        if len(ids)<36:continue
        offset=logit(np.clip(P[ids],1e-8,1-1e-8));freq=(Y[ids].sum()+.5)/(len(ids)+1)
        methods={'mezcla50':float(.5*P[i]+.5*freq),'frecuencia_reciente':float(freq)}
        events=Y[ids].sum();none=len(ids)-events
        # Penalized intercept-only recalibration, a single parameter; record weak event support.
        if events>=5 and none>=5:
            shift=brentq(lambda a: np.sum(expit(offset+a)-Y[ids])+a,-40,40)
            methods['intercepto_ridge1']=float(expit(logit(np.clip(P[i],1e-8,1-1e-8))+shift))
        else:attempts.append(dict(h=int(key[0]),ventana=key[1],modelo=key[2],t=int(T[i]),metodo='intercepto_ridge1',estado='menos_5_eventos_o_noeventos',eventos=float(events),n=len(ids)))
        for method,pr in methods.items():tails.append(dict(h=int(key[0]),ventana=key[1],modelo=key[2],metodo=method,t=int(T[i]),fin_resultado=int(ends[i]),n_cal=len(ids),max_objetivo_cal=int(ends[ids].max()),umbral=float(threshold[i]),eventos_cal=float(events),no_eventos_cal=float(none),observado=float(Y[i]),probabilidad=pr,original=float(P[i]),brier=float((pr-Y[i])**2),brier_original=float((P[i]-Y[i])**2)))
tf=pd.DataFrame(tails);save(tf,out/'PROBABILIDADES_RECALIBRADAS.csv');save(attempts,out/'INTENTOS_CALIBRACION_COLAS.csv')
tm=[];tp=[]
for key,g in tf[tf.observado.notna()].groupby(['h','ventana','modelo','metodo']):
    for sample,z in groupsamples(g):
        if len(z)<12:continue
        meta=dict(h=int(key[0]),ventana=key[1],modelo=key[2],metodo=key[3],muestra=sample)
        tm.append(dict(**meta,n=len(z),brier=float(z.brier.mean()),brier_original=float(z.brier_original.mean()),prob_media=float(z.probabilidad.mean()),frecuencia=float(z.observado.mean()),eventos=int(z.observado.sum())))
        if len(z)>=24:tp.append(dict(**meta,**paired(z.brier-z.brier_original,z.t,max(12,key[0]+2))))
save(tm,out/'METRICAS_COLAS.csv');save(tp,out/'CONTRASTES_BRIER.csv')
dump({'n_cuantiles_recalibrados':n_quantile_forecasts,'n_filas_metricas':len(metrics),'n_probabilidades':len(tf),'n_weak_event_attempts':len(attempts),'min_calibration':36,'quantile_windows':[60,'expansiva'],'cutoff':'objective<=origin-2','probability_threshold':'same origin threshold only','selection':'none; fixed methods; retrospective history already explored'},out/'RESUMEN.json')
seal(out,[OLD/'resultados/pronosticos_cuantiles.csv',OLD/'resultados/pronosticos_colas.csv'],start)
print('calibration PASS',len(metrics),len(tf),flush=True)
