# Calendar-distance HAC: no compression across missing emissions.
hac12<-function(y,x,t,bw=12L,min_n=60L){
 n<-length(y);k<-ncol(x);stopifnot(length(t)==n,!anyDuplicated(t))
 if(n<max(min_n,3*k))return(list(status='muestra_insuficiente',n=n,k=k))
 fit<-lm.fit(x,y);if(fit$rank<k)return(list(status='rango_deficiente',n=n,k=k))
 bread0<-chol2inv(qr.R(fit$qr));bread<-matrix(0,k,k);bread[fit$qr$pivot,fit$qr$pivot]<-bread0
 u<-x*as.numeric(fit$residuals);meat<-crossprod(u)
 for(l in seq_len(bw)){j<-match(t-l,t);ok<-!is.na(j);a<-crossprod(u[ok,,drop=FALSE],u[j[ok],,drop=FALSE]);meat<-meat+(1-l/(bw+1))*(a+t(a))}
 v<-bread%*%meat%*%bread*n/(n-k);se<-sqrt(pmax(0,diag(v)));crit<-qt(.975,n-k)
 list(status='estimado',n=n,k=k,b=fit$coefficients,v=v,se=se,lower=fit$coefficients-crit*se,upper=fit$coefficients+crit*se,p=2*pt(-abs(fit$coefficients/se),n-k),rmse=sqrt(mean(fit$residuals^2)),condition=kappa(x))
}
basis12<-function(z,linear=FALSE){if(linear)return(cbind(enso_lineal=z));warm<-pmax(z,0);cold<-pmax(-z,0);cbind(calida=warm,calida05=pmax(warm-.5,0),calida15=pmax(warm-1.5,0),fria=cold,fria05=pmax(cold-.5,0),fria15=pmax(cold-1.5,0))}
exposure12<-function(p,model){
 if(model%in%c('ENSO','ENSO_lineal','RONI'))return(basis12(lag12(p[[if(model=='RONI')'roni'else 'oni']],1L),model=='ENSO_lineal'))
 if(model=='SPEI')return(cbind(sequia_3=-p$PY_spei_3,sequia_12=-p$PY_spei_12))
 geo<-switch(model,fisico='PY',fisico_agro='PY_AGRO',fisico_asuncion='PY_00');cbind(lluvia_100mm=p[[paste0(geo,'_precipitacion')]]/100,temperatura_C=p[[paste0(geo,'_temperatura_media')]],dias_calor=p[[paste0(geo,'_dias_tmax_ge_35C')]])
}
design12<-function(p,s,h,model,variant='base'){
 y<-p[[paste0('y_',s)]];dy<-y-lag12(y);z<-exposure12(p,model);X<-cbind(intercepto=1,dy_lag=lag12(dy),dy_estacional=lag12(dy,12L),tendencia=(p$t-min(p$t))/12,z)
 # Global food and FX are conditional sensitivities; domestic food is never a control.
 if(variant=='controles_globales')X<-cbind(X,alimentos_mundiales_lag=lag12(p$c_alimentos_indice_mundial),FX_lag=lag12(p$c_pyg_usd_prom_venta))
 for(m in 2:12){X<-cbind(X,as.numeric(p$estacion==m));colnames(X)[ncol(X)]<-paste0('mes',m)}
 response<-lead12(y,h)-lag12(y);reason<-rep('incluida',nrow(p));reason[p$fecha<'1995-01-01']<-'antes_1995'
 if(variant=='desde2018')reason[p$fecha<'2018-01-01']<-'antes_2018'
 if(variant=='sin_2020_2022')reason[p$t+h>=month12('2020-01-01')&p$t-13L<=month12('2022-12-01')]<-'ventana_toca_2020_2022'
 ok<-is.finite(response)&apply(X,1,function(v)all(is.finite(v)));reason[reason=='incluida'&!ok]<-'faltante_resultado_o_predictor'
 list(x=X,y=response,z=z,keep=reason=='incluida',reason=reason)
}
fit12<-function(p,outcomes,out){
 fits<-coef<-account<-contrasts<-list();a<-b<-c<-d<-0L
 for(s in outcomes$serie){
  for(model in c('ENSO','ENSO_lineal','RONI','fisico','fisico_agro','fisico_asuncion','SPEI'))for(variant in c('base','HAC24','controles_globales','desde2018','sin_2020_2022'))for(h in c(0L,1L,3L,6L,12L,24L)){
   z<-design12(p,s,h,model,variant);bw<-if(variant=='HAC24')max(24L,h+1L)else max(12L,h+1L);f<-hac12(z$y[z$keep],z$x[z$keep,,drop=FALSE],p$t[z$keep],bw=bw,min_n=84L);meta<-data.frame(serie=s,modelo=model,variante=variant,h=h,HAC=bw,familia=outcomes$familia[match(s,outcomes$serie)]);a<-a+1L
   fits[[a]]<-cbind(meta,estado=f$status,n=f$n,k=f$k,primera=if(any(z$keep))min(p$fecha[z$keep])else '',ultima=if(any(z$keep))max(p$fecha[z$keep])else '',rmse=if(f$status=='estimado')f$rmse else NA_real_,condicion=if(f$status=='estimado')f$condition else NA_real_,tiempos=paste(p$t[z$keep],collapse=';'))
   for(reason in unique(z$reason)){c<-c+1L;account[[c]]<-cbind(meta,clasificacion=reason,n=sum(z$reason==reason),tiempos=paste(p$t[z$reason==reason],collapse=';'))}
   if(f$status!='estimado')next
   ix<-match(colnames(z$z),names(f$b));b<-b+1L;coef[[b]]<-cbind(meta[rep(1L,length(ix)),,drop=FALSE],termino=names(f$b)[ix],coeficiente=unname(f$b[ix]),se=f$se[ix],inferior=unname(f$lower[ix]),superior=unname(f$upper[ix]),p=unname(f$p[ix]))
   if(model%in%c('ENSO','ENSO_lineal','RONI'))for(amplitude in c(.5,1,1.5,2))for(phase in c(-1,1)){
    q<-rep(0,length(f$b));q[ix]<-basis12(phase*amplitude,model=='ENSO_lineal');exposure<-lag12(p[[if(model=='RONI')'roni'else 'oni']]);support<-phase*amplitude>=min(exposure[z$keep])&&phase*amplitude<=max(exposure[z$keep]);estimate<-sum(q*f$b);se<-sqrt(max(0,as.numeric(t(q)%*%f$v%*%q)));crit<-qt(.975,f$n-f$k);d<-d+1L;contrasts[[d]]<-cbind(meta,amplitud=amplitude,fase=phase,soporte=support,estimacion=if(support)estimate else NA_real_,se=if(support)se else NA_real_,inferior=if(support)estimate-crit*se else NA_real_,superior=if(support)estimate+crit*se else NA_real_)
   }
  };cat('Propagacion:',s,'terminada\n')
 }
 write12(do.call(rbind,fits),'ajustes_componentes',out);write12(do.call(rbind,account),'contabilidad_componentes',out);cc<-do.call(rbind,coef);cc$p_holm<-NA_real_
 for(g in unique(paste(cc$familia,cc$modelo,cc$variante))){ix<-which(paste(cc$familia,cc$modelo,cc$variante)==g);cc$p_holm[ix]<-p.adjust(cc$p[ix],'holm')};write12(cc,'coeficientes_componentes',out);write12(do.call(rbind,contrasts),'perfiles_ENSO',out)
}
# Common sample and identical regressors for each pair: coefficient difference is estimated directly.
pairs12<-function(p,out){
 pairs<-list(alimentos_SAE=c('ipc_alimentos_div','ipcsae'),alimentos_sin_alimentos=c('ipc_alimentos_div','ipc_sin_alimentos'),bienes_servicios=c('ipc_total_bienes','ipc_servicios'),transables_no_transables=c('ipc_transables_sin_fyv','ipc_no_transables'),libres_administrados=c('ipc_bienes_libres','ipc_administrados'));result<-list()
 for(pair in names(pairs))for(h in c(0L,3L,6L,12L)){
  a<-design12(p,pairs[[pair]][1],h,'ENSO');b<-design12(p,pairs[[pair]][2],h,'ENSO');X<-cbind(a$x,dy_segundo_lag=b$x[,'dy_lag'],dy_segundo_estacional=b$x[,'dy_estacional']);ok<-a$keep&b$keep;f<-hac12((a$y-b$y)[ok],X[ok,,drop=FALSE],p$t[ok],bw=max(12L,h+1L),min_n=84L)
  if(f$status!='estimado'){result[[length(result)+1L]]<-data.frame(par=pair,h=h,estado=f$status,n=f$n,restricciones=6L,wald=NA_real_,p=NA_real_);next}
  ix<-match(colnames(a$z),names(f$b));V<-f$v[ix,ix];rank<-qr(V)$rank;wald<-if(rank==length(ix))as.numeric(t(f$b[ix])%*%solve(V,f$b[ix]))else NA_real_;result[[length(result)+1L]]<-data.frame(par=pair,h=h,estado=if(rank==length(ix))'estimado'else 'covarianza_singular',n=f$n,restricciones=length(ix),wald=wald,p=if(is.finite(wald)&&wald>=0)pchisq(wald,length(ix),lower.tail=FALSE)else NA_real_)
 };r<-do.call(rbind,result);r$p_holm<-p.adjust(r$p,'holm');write12(r,'contrastes_conjuntos_componentes',out)
}
