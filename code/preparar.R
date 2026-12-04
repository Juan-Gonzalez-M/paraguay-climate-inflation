month12<-function(x)as.integer(substr(x,1,4))*12L+as.integer(substr(x,6,7))-1L
date12<-function(t)sprintf('%04d-%02d-01',t%/%12L,t%%12L+1L)
lag12<-function(x,k=1L){if(k==0L)return(x);if(k>=length(x))return(rep(NA_real_,length(x)));c(rep(NA_real_,k),head(x,-k))}
lead12<-function(x,k=1L){if(k==0L)return(x);if(k>=length(x))return(rep(NA_real_,length(x)));c(tail(x,-k),rep(NA_real_,k))}
num12<-function(x)as.numeric(ifelse(is.na(x)|x%in%c('','NA'),NA_character_,x))
write12<-function(x,name,out)write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE,na='')
# PORT: load12() removed; it existed only for the CPI-weights reconciliation (original lines 35-37, unpublished 465-article weights) and the abasto stage, neither of which is ported.
prepare12<-function(preview,out,evidence){
 dir.create(out,recursive=TRUE,showWarnings=FALSE);raw<-read.csv(file.path(preview,'series_mensual.csv'));dic<-read.csv(file.path(preview,'diccionario_series.csv'));contract<-read.csv(file.path(evidence,'contratos_analiticos.csv'));ad<-read.csv(file.path(preview,'00_admision_series.csv'));stopifnot(!anyDuplicated(raw[,c('serie','fecha')]),all(is.finite(raw$valor)),all(as.Date(raw$fecha_fin)>=as.Date(raw$fecha)))
 dic$unidad_analitica<-dic$unidad;dic$interpretacion<-dic$descripcion;ix<-match(dic$candidate_id,contract$candidate_id);ok<-!is.na(ix);dic$unidad_analitica[ok]<-contract$unidad_analitica[ix[ok]];dic$interpretacion[ok]<-contract$significado_analitico[ix[ok]]
 dic$clase<-ifelse(dic$unidad_analitica=='INDEX'&dic$fuente=='economic_annex','resultado_indice','auxiliar');dic$clase[dic$serie=='tpm']<-'excluida_TPM_etiqueta_no_resuelta';dic$clase[dic$candidate_id=='economic_annex:cuadro_15:7e0c7e9a22da7694c97a8e14']<-'indice_general_alternativo_contrastado'
 raw$fila_preview<-seq_len(nrow(raw));raw$clasificacion<-dic$clase[match(raw$serie,dic$serie)];write12(raw,'contabilidad_preview',out);write12(dic,'contrato_series',out)
 p<-data.frame(fecha=as.character(seq(as.Date('1981-01-01'),as.Date('2026-08-01'),by='month')));p$t<-month12(p$fecha);p$estacion<-p$t%%12L+1L
 for(s in unique(raw$serie)){d<-raw[raw$serie==s,];p[[s]]<-d$valor[match(p$fecha,d$fecha)]}
 outcomes<-dic[dic$clase=='resultado_indice',];outcomes$familia<-ifelse(grepl('^ipp',outcomes$serie),'IPP',ifelse(grepl('^ipc_grupo',outcomes$serie),'grupos_IPC','IPC_agregados'));outcomes$transformacion<-'100_log_indice; inflacion_ratio_12m_por_separado'
 for(s in outcomes$serie){v<-p[[s]];stopifnot(all(v[is.finite(v)]>0));p[[paste0('y_',s)]]<-100*log(v);p[[paste0('pi_',s)]]<-100*(v/lag12(v,12L)-1);p[[paste0('dm_',s)]]<-100*(log(v)-lag12(log(v)))}
 # Headline and core inflation: published percentages, not a rounded log approximation.
 targets<-c(headline='economic_annex:cuadro_15:080dbf95a46f3bcb97aeb69d',subyacente='economic_annex:cuadro_15:e2716d5d388cb5491db427df',subyacente_x1='economic_annex:cuadro_15:4567714ecf0fa94d38d2a9b2')
 for(name in names(targets)){alias<-dic$serie[dic$candidate_id==targets[name]];stopifnot(length(alias)==1L);p[[paste0('pi_',name)]]<-p[[alias]]}
 p$pi_alimentos<-p$pi_ipc_alimentos_div;p$pi_sae<-p$pi_ipcsae
 p$check_pi_headline_indice<-p$pi_headline-p$pi_ipc_indice
 for(s in c('alimentos_indice_mundial','commodities_indice','pyg_usd_prom_venta')){v<-p[[s]];p[[paste0('c_',s)]]<-100*(log(v)-lag12(log(v)))}
 for(s in grep('^eve_',names(p),value=TRUE))p[[paste0(s,'_pp')]]<-100*p[[s]]
 # Climate rows remain intact; read only selected geographies into memory, account for all rows per block.
 climate<-counts<-list();a<-b<-0L
 for(id in c('precipitacion','temperatura_era5','spi','spei')){offset<-0L;insumos$por_bloques(id,function(x){x$fila_fuente<-offset+seq_len(nrow(x));offset<<-offset+nrow(x);use<-x$id_geo%in%c('PY','PY-AGRO','PY-00')&x$variable%in%c('precipitacion','temperatura_media','dias_tmax_ge_35C','spi_3','spei_3','spei_6','spei_12');cl<-ifelse(use,'geografia_variable_seleccionada','fuera_especificacion');tab<-as.data.frame(table(cl));names(tab)<-c('clasificacion','n');tab$id<-id;tab$primera_fila<-offset-nrow(x)+1L;tab$ultima_fila<-offset;b<<-b+1L;counts[[b]]<<-tab;if(any(use)){a<<-a+1L;x<-x[use,];x$id_insumo<-id;climate[[a]]<<-x}},tamano=1000L)}
 cl<-do.call(rbind,climate);stopifnot(!anyDuplicated(cl[,c('id_geo','fecha','variable')]),all(cl$frecuencia=='mensual'))
 cl$incluida<-cl$flag%in%c('','NA','ponderado_superficie_16_cultivos_2007_08');cl$valor_analitico<-num12(cl$valor);cl$incluida<-cl$incluida&is.finite(cl$valor_analitico);cl$razon<-ifelse(cl$incluida,'valor_finito_flag_admitido','flag_calidad_o_valor_faltante');write12(cl,'clima_seleccionado',out);write12(do.call(rbind,counts),'contabilidad_clima',out)
 for(geo in unique(cl$id_geo))for(v in unique(cl$variable)){d<-cl[cl$id_geo==geo&cl$variable==v,];d$valor_analitico[!d$incluida]<-NA_real_;p[[paste0(gsub('-','_',geo),'_',v)]]<-d$valor_analitico[match(p$fecha,d$fecha)]}
 # Current-year target held fixed at forecast origin; no future changes in target enter predictors. # PORT: eventos_meta.csv now read from the evidence dir (data/derived); was proyectos/16_e3_expectativas_anclaje/analisis/eventos_meta.csv
 events<-read.csv(file.path(evidence,'eventos_meta.csv'));p$meta_origen_pp<-NA_real_;p$meta_origen_pp[p$fecha>='2011-05-01']<-5
 for(i in seq_len(nrow(events))){effective<-month12(events$fecha_documental[i])+1L;p$meta_origen_pp[p$t>=effective]<-events$meta_nueva_pp[i]};p$umbral_origen_pp<-p$meta_origen_pp+2
 write12(p,'panel_mensual',out);write12(outcomes,'resultados_especificados',out)
 # PORT: original lines 34-37 (CPI weights parent-child reconciliation -> conciliacion_ponderadores.csv) removed: they read the unpublished 465-article weights and do not feed panel_mensual.csv.
 list(panel=p,outcomes=outcomes,dictionary=dic)
}
