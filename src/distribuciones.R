# Quantile and probability evaluation; distributions are explicit, not inferred from EVE medians.
pinball12<-function(y,q,tau)(tau-as.numeric(y<q))*(y-q)
wis12<-function(y,q){stopifnot(length(q)==3L,all(diff(q)>=0));interval<-q[3]-q[1]+10*max(q[1]-y,0)+10*max(y-q[3],0);(.5*abs(y-q[2])+.1*interval)/1.5}
# Full CRPS of a bounded piecewise-linear quantile function. Tail length is an explicit sensitivity.
crps12<-function(y,q,tail_factor=1){
 stopifnot(all(diff(q)>=0),tail_factor>=0);prob<-c(0,.1,.5,.9,1);value<-c(q[1]-tail_factor*.25*(q[2]-q[1]),q,q[3]+tail_factor*.25*(q[3]-q[2]));score<-0
 for(i in 1:4){l<-prob[i];r<-prob[i+1L];b<-(value[i+1L]-value[i])/(r-l);a<-value[i]-b*l;cut<-if(b>0)min(r,max(l,(y-a)/b))else if(y>=a)r else l
  primitive<-function(l,r,negative){v<-(y-a)*(r*r-l*l)/2-b*(r^3-l^3)/3;if(negative)v<-v-(y-a)*(r-l)+b*(r*r-l*l)/2;v}
  score<-score+primitive(l,cut,FALSE)+primitive(cut,r,TRUE)
 };2*score
}
forecast_design12<-function(p,target,h,model='base'){
 y<-p[[paste0('pi_',target)]];X<-cbind(intercepto=1,pi_lag2=lag12(y,2L),cambio_pi_lag2=lag12(y,2L)-lag12(y,3L),alimentos_lag2=lag12(p$c_alimentos_indice_mundial,2L),fx_lag2=lag12(p$c_pyg_usd_prom_venta,2L),sin1=sin(2*pi*p$estacion/12),cos1=cos(2*pi*p$estacion/12),sin2=sin(4*pi*p$estacion/12),cos2=cos(4*pi*p$estacion/12))
 if(model!='base'){enso<-lag12(p$oni,3L);warm<-pmax(enso,0);cold<-pmax(-enso,0);X<-cbind(X,calida=warm,calida05=pmax(warm-.5,0),fria=cold,fria05=pmax(cold-.5,0))}
 if(model=='enso_clima')X<-cbind(X,lluvia_lag2=lag12(p$PY_precipitacion,2L)/100,temperatura_lag2=lag12(p$PY_temperatura_media,2L),calor_lag2=lag12(p$PY_dias_tmax_ge_35C,2L))
 list(x=X,y=lead12(y,h),last=lag12(y,2L),end=p$t+h,last_predictor=p$t-2L,complete=apply(X,1,function(v)all(is.finite(v))))
}
scale12<-function(X,newx){center<-colMeans(X);scale<-apply(X,2,sd);center[1]<-0;scale[1]<-1;if(any(!is.finite(scale)|scale<1e-10))return(NULL);list(x=sweep(sweep(X,2,center,'-'),2,scale,'/'),newx=(newx-center)/scale,center=center,scale=scale)}
quantile12<-function(X,Y,newx){
 sc<-scale12(X,newx);if(is.null(sc)||qr(X)$rank<ncol(X))return(list(status='rango_deficiente'))
 values<-numeric(3);coefs<-matrix(NA_real_,ncol(X),3L);messages<-character();states<-character()
 for(j in 1:3){fit<-tryCatch(withCallingHandlers(quantreg::rq.fit.fnb(sc$x,Y,tau=c(.1,.5,.9)[j]),warning=function(w){messages<<-c(messages,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  if(inherits(fit,'error'))return(list(status='error_cuantil',message=conditionMessage(fit)))
  values[j]<-sum(sc$newx*fit$coefficients);coef<-fit$coefficients/sc$scale;coef[1]<-coef[1]-sum(sc$center*coef);coefs[,j]<-coef
 }
 if(any(!is.finite(values)))return(list(status='prediccion_no_finita'))
 list(status='estimado',raw=values,q=sort(values),crossed=any(diff(values)<0),warnings=paste(unique(messages),collapse=' | '),coefficients=coefs)
}
# Stable convex ridge logistic likelihood; intercept unpenalized, scaling fitted on training only.
logit12<-function(X,Y,newx,lambda=1){
 sc<-scale12(X,newx);if(is.null(sc))return(list(status='rango_deficiente'))
 if(sum(Y)<8L||sum(1-Y)<8L)return(list(status='pocos_eventos_o_no_eventos'))
 X<-sc$x;b<-rep(0,ncol(X));b[1]<-qlogis((sum(Y)+.5)/(length(Y)+1));pen<-c(0,rep(lambda,ncol(X)-1L));objective<-function(b){eta<-as.numeric(X%*%b);sum(pmax(eta,0)+log1p(exp(-abs(eta)))-Y*eta)+sum(pen*b*b)/2}
 converged<-FALSE;iteration<-0L
 for(iteration in 1:100){eta<-as.numeric(X%*%b);prob<-plogis(eta);gradient<-as.numeric(crossprod(X,prob-Y))+pen*b;H<-crossprod(X,X*as.numeric(prob*(1-prob)))+diag(pen);step<-tryCatch(solve(H,gradient),error=function(e)NULL);if(is.null(step))return(list(status='hessiano_singular'))
  rate<-1;old<-objective(b);while(rate>2^-20&&objective(b-rate*step)>old+1e-10)rate<-rate/2
  candidate<-b-rate*step;if(max(abs(candidate-b))<1e-8){b<-candidate;converged<-TRUE;break};b<-candidate
 }
 if(!converged)return(list(status='sin_convergencia'))
 {coef<-b/sc$scale;coef[1]<-coef[1]-sum(sc$center*coef);list(status='estimado',probability=plogis(sum(sc$newx*b)),iterations=iteration,coefficients=coef)}
}
append12<-function(x,name,out){if(is.null(x)||!nrow(x))return(invisible(NULL));file<-file.path(out,paste0(name,'.csv'));exists<-file.exists(file);write.table(x,file,sep=',',row.names=FALSE,col.names=!exists,append=exists,na='',qmethod='double')}
distributions12<-function(p,out){
 preds<-attempts<-tails<-tail_attempts<-list();a<-b<-c<-d<-0L
 targets<-c('headline','alimentos','subyacente','subyacente_x1','sae')
 for(target in targets)for(h in 1:12){
  preds<-attempts<-tails<-tail_attempts<-list();a<-b<-c<-d<-0L
  designs<-lapply(c('base','enso','enso_clima'),function(model)forecast_design12(p,target,h,model));names(designs)<-c('base','enso','enso_clima');z<-designs$enso_clima;valid<-z$complete&is.finite(z$y)&p$fecha>='1995-01-01'
  for(window in c('expansiva','ultimos120'))for(i in which(p$fecha>='2010-01-01')){
   train<-which(valid&z$end<=p$t[i]-2L);if(window=='ultimos120')train<-tail(train,120L);state<-if(!z$complete[i])'predictores_objetivo_faltantes'else if(length(train)<max(120L,5L*ncol(z$x)))'muestra_insuficiente'else 'estimado';stopifnot(all(z$end[train]<=p$t[i]-2L))
   meta<-data.frame(resultado=target,h=h,ventana=window,t=p$t[i],fecha=p$fecha[i],fin_resultado=z$end[i],fin_predictor=z$last_predictor[i],fin_entrenamiento=if(length(train))max(z$end[train])else NA_integer_,n=length(train))
   for(model in c('base','enso','enso_clima','random_walk','climatologia')){
    fit<-list(status=state)
    if(state=='estimado'){
     if(model%in%names(designs))fit<-quantile12(designs[[model]]$x[train,,drop=FALSE],z$y[train],designs[[model]]$x[i,])
     else {values<-if(model=='random_walk')z$last[i]+quantile(z$y[train]-z$last[train],c(.1,.5,.9),type=7)else quantile(z$y[train],c(.1,.5,.9),type=7);fit<-list(status='estimado',raw=unname(values),q=unname(values),crossed=FALSE,warnings='')}
    }
    a<-a+1L;attempts[[a]]<-cbind(meta,modelo=model,estado=fit$status,advertencias=if(is.null(fit$warnings))''else fit$warnings)
    if(fit$status!='estimado')next
    q<-fit$q;y<-z$y[i];b<-b+1L;preds[[b]]<-cbind(meta,modelo=model,coef_q10=if(is.null(fit$coefficients))''else paste(fit$coefficients[,1],collapse=';'),coef_q50=if(is.null(fit$coefficients))''else paste(fit$coefficients[,2],collapse=';'),coef_q90=if(is.null(fit$coefficients))''else paste(fit$coefficients[,3],collapse=';'),observado=y,q10_raw=fit$raw[1],q50_raw=fit$raw[2],q90_raw=fit$raw[3],q10=q[1],q50=q[2],q90=q[3],cruce=fit$crossed,wis=if(is.finite(y))wis12(y,q)else NA_real_,crps_cola0=if(is.finite(y))crps12(y,q,0)else NA_real_,crps_cola1=if(is.finite(y))crps12(y,q,1)else NA_real_,crps_cola2=if(is.finite(y))crps12(y,q,2)else NA_real_,error_mediana=y-q[2],cobertura80=if(is.finite(y))y>=q[1]&&y<=q[3]else NA,bajo10=if(is.finite(y))y<q[1]else NA,sobre90=if(is.finite(y))y>q[3]else NA)
   }
   if(target!='headline'||!is.finite(p$umbral_origen_pp[i]))next
   threshold<-p$umbral_origen_pp[i];Y<-as.numeric(z$y[train]>threshold)
   for(model in c('base','enso','enso_clima','frecuencia','persistencia'))for(lambda in if(model%in%names(designs))c(.1,1,10)else 0){
    fit<-list(status=state)
    if(state=='estimado')fit<-if(model=='frecuencia')list(status='estimado',probability=(sum(Y)+.5)/(length(Y)+1),iterations=0L)else if(model=='persistencia')list(status='estimado',probability=as.numeric(z$last[i]>threshold),iterations=0L)else logit12(designs[[model]]$x[train,,drop=FALSE],Y,designs[[model]]$x[i,],lambda)
    c<-c+1L;tail_attempts[[c]]<-cbind(meta,modelo=model,lambda=lambda,umbral=threshold,eventos=sum(Y),no_eventos=sum(1-Y),estado=fit$status)
    if(fit$status!='estimado')next
    obs<-if(is.finite(z$y[i]))as.numeric(z$y[i]>threshold)else NA_real_;pr<-fit$probability;d<-d+1L;tails[[d]]<-cbind(meta,modelo=model,lambda=lambda,umbral=threshold,eventos=sum(Y),no_eventos=sum(1-Y),coeficientes=if(is.null(fit$coefficients))''else paste(fit$coefficients,collapse=';'),probabilidad=pr,observado=obs,brier=(pr-obs)^2,iteraciones=fit$iterations)
   }
  };append12(do.call(rbind,attempts),'intentos_cuantiles',out);append12(do.call(rbind,preds),'pronosticos_cuantiles',out);append12(do.call(rbind,tail_attempts),'intentos_colas',out);append12(do.call(rbind,tails),'pronosticos_colas',out);rm(preds,attempts,tails,tail_attempts);invisible(gc());cat('Distribuciones:',target,'h',h,'terminado\n')
 }
 invisible(NULL)
}
