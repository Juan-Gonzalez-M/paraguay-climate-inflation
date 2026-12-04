"""Corrected drought curves, common covariance, direct differences and episodes."""
from common12 import *
import sys
start=time.monotonic();out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
p=pd.read_csv(OLD/'resultados/panel_mensual.csv');t=p.t.to_numpy(dtype=int)
names=['ipc_bienes_alimenticios','ipc_alimenticios_sin_fyv','ipc15_cuadro_15_frutas_y_verduras_indice','ipc_indice','ipcsae']
Y={s:p['y_'+s].to_numpy() for s in names};globalx=p[['c_alimentos_indice_mundial','c_pyg_usd_prom_venta']].to_numpy()
season=np.eye(12)[t%12][:,1:]
fits=[];samples=[];covs=[];diag=[];reproduction=[];episodes=[];influence=[]
spei=p.PY_spei_6.to_numpy();ev=np.where((spei<=-1)&(t>=month('1995-02')))[0]
runs=[]
for i in ev:
    if runs and t[i]-t[runs[-1][-1]]<=4:runs[-1].append(i)
    else:runs.append([i])
for j,r in enumerate(r for r in runs if len(r)>=3):
    episodes.append(dict(episodio=f'D{j+1:02d}',inicio=int(t[r[0]]),fin=int(t[r[-1]]),primera=date(t[r[0]]),ultima=date(t[r[-1]]),meses_severos=len(r),min_spei6=float(np.nanmin(spei[r]))))
save(episodes,out/'EPISODIOS.csv')
def design(s,h,scale=6,variant='base',other=None,delete=None):
    y=Y[s];dy=y-lag(y,1);sp=p[f'PY_spei_{scale}'].to_numpy();dry=-np.minimum(sp,0);wet=np.maximum(sp,0)
    # own lags and monthly FE match archived12R; dry sign now positive.
    cols=[np.ones(len(t)),dry,wet,lag(dy,1),lag(dy,2)];terms=['intercept','dry','wet','own_lag1','own_lag2']
    if variant!='no_globals':
        gx=globalx if variant not in ['globals_lag1','dynamic'] else np.column_stack([lag(globalx[:,i],1) for i in range(2)])
        cols.extend(gx.T);terms+=['global_food','fx']
    if variant=='dynamic':
        cols.extend([lag(dry,1),lag(wet,1),lag(dry,2),lag(wet,2)]);terms+=['dry_lag1','wet_lag1','dry_lag2','wet_lag2']
    if other:
        dy2=Y[other]-lag(Y[other],1);cols.extend([lag(dy2,1),lag(dy2,2)]);terms+=['other_lag1','other_lag2']
    X=np.column_stack(cols+[season[:,j] for j in range(11)]);terms+=['month'+str(j) for j in range(2,13)]
    dep=lag(y,-h)-lag(y,1)
    if other:dep-=lag(Y[other],-h)-lag(Y[other],1)
    keep=np.isfinite(dep)&np.isfinite(X).all(axis=1)&(t>=month('1995-02'))&(t<=month('2026-07'))
    if variant in ['from2008','common2008']:keep&=t>=month('2008-01')
    if variant=='from2018':keep&=t>=month('2018-01')
    if variant=='exclude_full_COVID':keep&=~((t+h>=month('2020-01'))&(t-3<=month('2022-12')))
    if variant=='exclude_origin_COVID':keep&=~((t>=month('2020-01'))&(t<=month('2022-12')))
    if delete:keep&=~((t+h>=delete['inicio'])&(t-3<=delete['fin']))
    return dep,X,keep,terms
def curve(s,scale,variant,other=None,delete=None):
    ff=[]
    for h in range(13):
        y,X,keep,terms=design(s,h,scale,variant,other,delete)
        n=keep.sum();k=X.shape[1]
        if n<max(60,3*k) or np.linalg.matrix_rank(X[keep])<k:return None
        f=fit(y[keep],X[keep],t[keep],24 if variant=='HAC24' else 13);ff.append(f)
    S=np.zeros((len(t),13))
    for h,f in enumerate(ff):S[np.searchsorted(t,f['t']),h]=f['score'][:,1]
    V=hac_scores(S,24 if variant=='HAC24' else 13)
    eigen=np.linalg.eigvalsh(V);assert eigen.min()>-1e-8
    # Cholesky gives a continuous, deterministic factor; eigenvector signs are arbitrary.
    se=np.sqrt(np.diag(V));rng=np.random.default_rng(120610);assert eigen.min()>0
    Z=mm(rng.normal(size=(100000,13)),np.linalg.cholesky(V).T)
    critical=float(np.quantile(np.max(np.abs(Z)/se,axis=1),.95))
    result=[]
    for h,f in enumerate(ff):
        crit=student.ppf(.975,f['n']-f['k']);b=float(f['b'][1]);sv=float(se[h]);meta=dict(resultado=s,segundo=other or '',escala_spei=scale,variante=variant,episodio_excluido=delete['episodio'] if delete else '',h=h,n=f['n'],k=f['k'],beta_sequia=b,se=sv,inferior=b-crit*sv,superior=b+crit*sv,supt_inferior=b-critical*sv,supt_superior=b+critical*sv,supt_crit=critical,condicion=f['condition'])
        result.append(meta)
        if delete is None:
            samples.extend(dict(resultado=s,segundo=other or '',escala_spei=scale,variante=variant,h=h,t=int(tt),fecha=date(tt)) for tt in f['t'])
    covs.extend(dict(resultado=s,segundo=other or '',escala_spei=scale,variante=variant,episodio_excluido=delete['episodio'] if delete else '',h=i,j=j,covarianza=float(V[i,j])) for i in range(13) for j in range(13))
    diag.append(dict(resultado=s,segundo=other or '',escala_spei=scale,variante=variant,episodio_excluido=delete['episodio'] if delete else '',eigen_min=float(eigen.min()),ancho_HAC=24 if variant=='HAC24' else 13))
    return result
# PORT: the original block here re-estimated the archived 12R/12R_v2 LP runs
# (outputs/portafolio_implementacion/12/sequia_inflacion_12r*/resultados/lp_sequia_inflacion*.csv) and asserted
# |diff|<1e-7. Those archived runs are not in the expediente, so REPRODUCCION_12R.csv is not produced. The block
# only checks reproduction; it does not feed CURVAS.csv.
for s in names:
    variants=['base','HAC24','exclude_full_COVID','from2008','no_globals','globals_lag1','dynamic']
    for var in variants:
        z=curve(s,6,var)
        if z:fits+=z
    if s==names[0]:
        for scale in [3,12]:fits+=curve(s,scale,'base')
        for var in ['exclude_origin_COVID','from2018']:fits+=curve(s,6,var)
for s,other in [(names[2],names[1]),(names[0],names[4]),(names[2],names[4])]:
    for var in ['base','common2008','exclude_full_COVID']:
        z=curve(s,6,var,other)
        if z:fits+=z
# Deleting full severe drought blocks tests concentration in realized episodes.
for ep in episodes:
    for s in [names[0],names[2],names[4]]:
        z=curve(s,6,'base',delete=ep)
        if z:influence+=z
save(fits,out/'CURVAS.csv');save(influence,out/'RETIRAR_EPISODIOS.csv');save(samples,out/'MUESTRAS.csv');save(covs,out/'COVARIANZAS_CURVA.csv');save(diag,out/'DIAGNOSTICOS.csv')
dump({'archived_rows_reproduced':'not_ported','curves_rows':len(fits),'episode_rows':len(influence),'episodes':len(episodes),'simultaneous_band':'Gaussian approximate, common Bartlett13/24 covariance, postselection SPEI6 not corrected','unit':'100log price change per +1 standardized dryness; not annual inflation pp'},out/'RESUMEN.json')
seal(out,[OLD/'resultados/panel_mensual.csv',PREVIEW/'series_mensual.csv',PREVIEW/'clima_spei.csv'],start)
print('curves PASS',len(fits),len(episodes),flush=True)
