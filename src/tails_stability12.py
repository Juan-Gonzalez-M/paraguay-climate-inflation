"""New postreview questions: tail coherence, rare-event support and annual-window stability."""
from common12 import *
import sys
start=time.monotonic();out=Path(sys.argv[1]).resolve();phase=Path(sys.argv[2]).resolve();out.mkdir(exist_ok=True,parents=True)
p=pd.read_csv(OLD/'resultados/panel_mensual.csv');tp=p.t.to_numpy(dtype=int);Y=p.pi_headline.to_numpy();meta=p.set_index('t').umbral_origen_pp
raw=pd.read_csv(OLD/'resultados/pronosticos_colas.csv',usecols=lambda c:c!='coeficientes');raw=raw[(raw['lambda']==1)&(raw.ventana=='expansiva')]
rows=[];metrics=[];pairedrows=[];reliability=[]
# Recent reference: classify known past inflation levels with current-origin threshold, not past target labels.
for r in raw[raw.modelo=='base'].itertuples():
    ids=np.flatnonzero((tp<=r.t-2)&np.isfinite(Y))
    for window in [60,120]:
        train=ids[-window:]
        if len(train)<window:continue
        probability=(np.sum(Y[train]>r.umbral)+.5)/(len(train)+1)
        rows.append(dict(h=r.h,t=r.t,fin_resultado=r.fin_resultado,modelo='frecuencia_'+str(window),probabilidad=float(probability),observado=float(r.observado),umbral=float(r.umbral),max_label_train=int(tp[train].max()),n_train=len(train),eventos_train=int(np.sum(Y[train]>r.umbral)),tail_factor=-1))
# Piecewise-linear quantile CDF is an assumption, with atoms and bounded tails explicitly retained.
q=pd.read_csv(phase/'calibration12/CUANTILES_RECALIBRADOS.csv');q=q[(q.resultado=='headline')&(q.ventana=='expansiva')&(q.metodo=='cal60')&q.modelo.isin(['base','enso','enso_clima','climatologia'])]
def prob_above(threshold,q,factor):
    v=np.r_[q[0]-factor*(q[1]-q[0])/4,q,q[2]+factor*(q[2]-q[1])/4];weights=[.1,.4,.4,.1];prob=0.
    for a,b,w in zip(v[:-1],v[1:],weights):
        prob+=w*((threshold<a) if b==a else np.clip((b-threshold)/(b-a),0,1))
    return float(prob)
for r in q.itertuples():
    if r.t not in meta.index or not np.isfinite(meta.loc[r.t]):continue
    threshold=float(meta.loc[r.t])
    for factor in [0,1,2]:rows.append(dict(h=r.h,t=r.t,fin_resultado=r.fin_resultado,modelo='CDF_'+r.modelo,probabilidad=prob_above(threshold,[r.q10,r.q50,r.q90],factor),observado=float(r.observado>threshold) if np.isfinite(r.observado) else np.nan,umbral=threshold,max_label_train=r.max_objetivo_cal,n_train=r.n_cal,eventos_train=-1,tail_factor=factor))
f=pd.DataFrame(rows);f['brier']=(f.probabilidad-f.observado)**2;save(f,out/'PROBABILIDADES_ALTERNATIVAS.csv')
ref=raw[raw.modelo=='base'][['h','t','brier','observado','probabilidad']]
matched=f.merge(ref,on=['h','t'],suffixes=('','_logit'),validate='m:1');matched=matched[matched.observado.notna()]
for key,g in matched.groupby(['h','modelo','tail_factor']):
    for sample,z in [('toda',g),('desde2023',g[g.t>=month('2023-01')]),('sin2020_22_ventana_anual',g[~((g.fin_resultado>=month('2020-01'))&(g.t-14<=month('2022-12')))])]:
        if len(z)<12:continue
        m=dict(h=int(key[0]),modelo=key[1],tail_factor=int(key[2]),muestra=sample)
        metrics.append(dict(**m,n=len(z),brier=float(z.brier.mean()),brier_logit_base=float(z.brier_logit.mean()),prob_media=float(z.probabilidad.mean()),frecuencia=float(z.observado.mean()),eventos=int(z.observado.sum())))
        if len(z)>=24:
            pairedrows.append(dict(**m,**paired(z.brier-z.brier_logit,z.t,max(12,key[0]+2))))
            reliability.append(dict(**m,estadistico='error_calibracion_media',**paired(z.probabilidad-z.observado,z.t,max(12,key[0]+2))))
save(metrics,out/'METRICAS_COLAS_ALTERNATIVAS.csv');save(pairedrows,out/'CONTRASTES_COLAS_ALTERNATIVAS.csv');save(reliability,out/'CALIBRACION_COLAS_ALTERNATIVAS.csv')
# PORT: the rest of the original script (food-to-core propagation, SAE stress re-estimation and
# breadth/diffusion inputs) reads measurement12 outputs built from the unpublished 465-article CPI
# extraction (project 37) and is not ported. CUANTILES_EXCLUSION_ANUAL (annual-window sensitivity of the
# calibrated quantiles) only reads calibration12 and is kept verbatim.
allq=pd.read_csv(phase/'calibration12/CUANTILES_RECALIBRADOS.csv');sel=allq[allq.observado.notna()&~((allq.fin_resultado>=month('2020-01'))&(allq.t-14<=month('2022-12')))];qm=[]
for key,g in sel.groupby(['resultado','h','ventana','modelo','metodo']):
    if len(g)<12:continue
    qm.append(dict(resultado=key[0],h=int(key[1]),ventana=key[2],modelo=key[3],metodo=key[4],n=len(g),wis=float(g.wis.mean()),wis_sin_cal=float(g.wis_sin_cal.mean()),coverage=float(g.cobertura.mean())))
save(qm,out/'CUANTILES_EXCLUSION_ANUAL.csv')
dump({'probabilities':len(f),'CDF':'bounded interpolation assumption and factors0/1/2; not identified distribution','rare_event':'report actual events, no operational reliability inferred','port':'measurement12-dependent blocks not ported'},out/'RESUMEN.json')
seal(out,[OLD/'resultados/pronosticos_colas.csv',OLD/'resultados/panel_mensual.csv',phase/'calibration12/CUANTILES_RECALIBRADOS.csv'],start)
print('tails stability PASS',len(f),flush=True)
