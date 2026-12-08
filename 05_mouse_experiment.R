# LUXFICO Table S20: IL10 KO mouse experiment
# Install as needed: install.packages(c('readxl','dplyr','tidyr','purrr','survival',
# 'emmeans','lme4','lmerTest','ordinal','ggplot2','vegan','broom','survminer'))
suppressPackageStartupMessages({
 library(readxl); library(dplyr); library(tidyr); library(purrr)
 library(survival); library(emmeans); library(lme4); library(lmerTest)
 library(ordinal); library(ggplot2); library(vegan); library(broom)
})
set.seed(20261112)
# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")
output_dir <- file.path(output_root, 'mouse_S20')
dir.create(output_dir, recursive=TRUE,showWarnings=FALSE)
HEADER_ROW <- 5L # Table S20 headers start in row 5 (re-check: this was set when the data were in S21)
MAX_ROWS <- 500L; MAX_COLS <- 350L
END_DAY <- 49
REL_WT_SCALE <- 'percent' # 'percent', 'ratio', or 'percent_change'; verify against grams
MICROBIOTA_SCALE <- 'percent' # relative abundance already in % (0-100; per-mouse rows sum to 100). 'relative' = fractions 0-1, 'absolute' = counts
# If present, set to exact column name; otherwise confirm all non-events followed to D49.
FOLLOWUP_COL <- NULL
ASSUME_COMPLETE_FOLLOWUP <- FALSE # set TRUE only after verification
CAGE_COL <- NULL # exact cage identifier if available; required for cage-level inference
# This script uses mouse-level models; cage adjustment requires design information.
# Do not interpret mouse-level p-values as definitive if treatment assigned by cage.
options(contrasts=c('contr.treatment','contr.poly'))
write_out <- function(x,name) write.csv(as.data.frame(x),file.path(output_dir,paste0(name,'.csv')),row.names=FALSE,na='')
issues <- list()
record <- function(label,msg) {issues[[length(issues)+1L]] <<- data.frame(analysis=label,message=as.character(msg)); message(label,': ',msg)}
safe <- function(label,expr) tryCatch(withCallingHandlers(expr,warning=function(w){record(label,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e){record(label,conditionMessage(e)); NULL})
num <- function(x,label='') {
 x <- trimws(as.character(x)); missing <- is.na(x)|toupper(x)%in%c('','NA','N/A','ND','BDL','BSL','<LOD','<LOQ','-')
 y <- suppressWarnings(as.numeric(x)); bad <- !missing & is.na(y)
 if(any(bad)) record(label,paste('Non-numeric values excluded:',paste(unique(x[bad]),collapse=', ')))
 if(any(toupper(x)%in%c('BDL','BSL','<LOD','<LOQ'))) record(label,'Censored values excluded from numerical model; requires LOD-specific sensitivity analysis')
 y[missing] <- NA_real_; y
}
# Bounded read avoids enormous formatted Excel used ranges.
probe <- read_excel(workbook_file,sheet='Table S20',range=cell_limits(c(HEADER_ROW,1),c(HEADER_ROW,MAX_COLS)),col_names=FALSE,col_types='text')
h <- trimws(as.character(unlist(probe[1,],use.names=FALSE)))
last_col <- max(which(!is.na(h)&nzchar(h)))
if(last_col==MAX_COLS) stop('Increase MAX_COLS after checking worksheet')
raw <- read_excel(workbook_file,sheet='Table S20',range=cell_limits(c(HEADER_ROW,1),c(HEADER_ROW+MAX_ROWS,last_col)),col_types='text',.name_repair='minimal')
names(raw) <- trimws(gsub('\u00a0',' ',names(raw),fixed=TRUE))
raw <- raw[,!is.na(names(raw))&nzchar(names(raw)),drop=FALSE] # drop spacer columns with blank headers (present in S20)
if(anyDuplicated(names(raw))) stop('Duplicate headers in Table S20')
stopifnot(all(c('ID','Colonization','Diet','Sex','WT_LOSS_ONSET')%in%names(raw)))
if(!is.na(raw$ID[nrow(raw)])) stop('Increase MAX_ROWS after checking worksheet')
# Assay blanks (IDs "blank1", "blank2", ...) are not mice: kept aside for the GH101 activity panel only
is_blank <- !is.na(raw$ID)&grepl('^\\s*blank',raw$ID,ignore.case=TRUE)
blanks <- raw[is_blank,,drop=FALSE]; raw <- raw[!is_blank,,drop=FALSE]
# Cecal LCN-2 is supplied in pg/g (Cecal_LCN2_pg.g). Any column still named *_LCN2_pg.mg (pg/mg, e.g. fecal days) is converted here to pg/g (x1000), so every analysis/plot below is in pg/g.
# Text entries (BDL/BSL) are kept as is; they are replaced by the detection limit (LCN2_LOD, pg/g) where needed. Column names keep the sheet's '.pg.mg' spelling.
for(cn_l in grep('LCN2_pg\\.mg$',names(raw),value=TRUE)) {x_l <- as.character(raw[[cn_l]]); n_l <- suppressWarnings(as.numeric(x_l)); raw[[cn_l]] <- ifelse(!is.na(n_l),as.character(n_l*1000),x_l)}
message('Assay blanks set aside: ',nrow(blanks),if(nrow(blanks)) paste0(' (',paste(blanks$ID,collapse=', '),')') else " (none found: expected IDs starting with 'blank')")
df <- raw %>% filter(!is.na(ID),nzchar(trimws(ID))) %>% mutate(ID=trimws(ID),
 COL=factor(gsub('\\s+','',toupper(Colonization)),levels=c('BC2','MT','14SM','14SM+BC2','14SM+MT')),
 DIET=factor(trimws(toupper(Diet)),levels=c('FF','FR')),
 SEX=factor(case_when(toupper(trimws(Sex))%in%c('M','MALE')~'M',toupper(trimws(Sex))%in%c('F','FEMALE')~'F',TRUE~NA_character_)),
 COMMUNITY=factor(ifelse(grepl('14SM',COL),'14SM','Mono'),levels=c('Mono','14SM')),
 SPECIES=factor(ifelse(grepl('MT$',COL),'MT','BC2'),levels=c('BC2','MT')),
 group=interaction(COL,DIET,sep=' / ',drop=TRUE))
if(anyDuplicated(df$ID)) stop('Expected one row per mouse; duplicated ID found')
if(anyNA(df$COL)) stop('Unrecognized colonization labels')
# Rows with Diet = NA are gavage mixes (inocula), not mice: keep them only for the composition streamplot
gavage <- df %>% filter(is.na(DIET))
if(any(!toupper(trimws(gavage$Diet))%in%c('','NA','N/A')&!is.na(gavage$Diet))) stop('Unrecognized (non-NA) diet labels: ',paste(unique(gavage$Diet),collapse=', '))
df <- df %>% filter(!is.na(DIET)) %>% droplevels()
# 14SM-only mice (no MT/BC2 added) were added to S21 later: kept in df_all for the body-weight figures only;
# all models/contrasts below use df (the four original colonizations), whose COMMUNITY/SPECIES coding assumes MT or BC2.
df_all <- df
df <- df %>% filter(COL!='14SM') %>% droplevels()
if(anyNA(df$DIET)) stop('Unrecognized diet labels')
message('Gavage mixes set aside: ',nrow(gavage),' (',paste(gavage$ID,collapse=', '),'); mice analysed: ',nrow(df))
if(anyNA(df$SEX)) record('metadata','Missing/unrecognized sex: adjusted models omit these mice')
if(!is.null(CAGE_COL)) {stopifnot(CAGE_COL%in%names(df)); df$CAGE <- factor(df[[CAGE_COL]])}
write_out(count(df,COL,DIET,SEX),'group_counts')
if(!is.null(CAGE_COL)) write_out(count(df,CAGE,COL,DIET),'cage_design')
# Prespecified 12 contrasts on EMM grid. Positive = first group minus second.
contrast_grid <- function(emm,by_day=FALSE) {
 g <- as.data.frame(emm); pairs <- list()
 add <- function(a,b,label) {v <- rep(0,nrow(g)); ia <- which(g$COL==a[1]&g$DIET==a[2]); ib <- which(g$COL==b[1]&g$DIET==b[2]); if(length(ia)==1&&length(ib)==1){v[ia]<-1;v[ib]<- -1;pairs[[label]]<<-v}}
 for(c in levels(df$COL)) add(c(c,'FR'),c(c,'FF'),paste0(c,': FR - FF'))
 for(d in levels(df$DIET)) {
  add(c('MT',d),c('BC2',d),paste0(d,': MT - BC2'))
  add(c('14SM+MT',d),c('14SM+BC2',d),paste0(d,': 14SM+MT - 14SM+BC2'))
  add(c('14SM+MT',d),c('MT',d),paste0(d,': 14SM+MT - MT'))
  add(c('14SM+BC2',d),c('BC2',d),paste0(d,': 14SM+BC2 - BC2'))
 }
 pairs
}
extract_contrasts <- function(fit,endpoint,family,scale='difference',day=NULL,ordinal_fit=FALSE){
 emm <- if(ordinal_fit) emmeans(fit,~COL*DIET,mode='latent') else if(is.null(day)) emmeans(fit,~COL*DIET) else emmeans(fit,~COL*DIET,at=list(DAY=day))
 a <- as.data.frame(summary(contrast(emm,method=contrast_grid(emm)),infer=c(TRUE,TRUE),adjust='none'))
 lo<-intersect(c('lower.CL','asymp.LCL'),names(a))[1];hi<-intersect(c('upper.CL','asymp.UCL'),names(a))[1]
 a$CI_low<-a[[lo]];a$CI_high<-a[[hi]];a$effect<-a$estimate
 if(scale!='difference'){a$effect<-exp(a$estimate);a$CI_low<-exp(a$CI_low);a$CI_high<-exp(a$CI_high)}
 a$endpoint<-endpoint;a$family<-family;a$scale<-scale;a$day<-if(is.null(day)) NA_real_ else as.numeric(day);a
}
# Ordinal scores: cumulative-link models are not estimable here (singular Hessian, sparse cells), so the same 12
# prespecified comparisons are done with Wilcoxon rank-sum tests (normal approximation, ties) and Hodges-Lehmann
# shifts with CIs. d needs columns COL, DIET and numeric Y. Positive = first group minus second.
wilcox_contrasts <- function(d) {
 g <- function(cn,dt) d$Y[d$COL==cn&d$DIET==dt]
 wt <- function(label,a,b) {
  w <- if(length(a)>=1&&length(b)>=1) tryCatch(suppressWarnings(wilcox.test(a,b,exact=FALSE,conf.int=TRUE)),error=function(e)NULL) else NULL
  p <- if(length(a)>=1&&length(b)>=1) suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value) else NA_real_
  data.frame(contrast=label,n_1=length(a),n_2=length(b),median_1=median(a),median_2=median(b),p.value=p,
   effect=if(is.null(w)) NA_real_ else unname(w$estimate),CI_low=if(is.null(w)) NA_real_ else w$conf.int[1],CI_high=if(is.null(w)) NA_real_ else w$conf.int[2])
 }
 bind_rows(
  lapply(levels(d$COL),function(cn) wt(paste0(cn,': FR - FF'),g(cn,'FR'),g(cn,'FF'))),
  lapply(levels(d$DIET),function(dt) bind_rows(
   wt(paste0(dt,': MT - BC2'),g('MT',dt),g('BC2',dt)),
   wt(paste0(dt,': 14SM+MT - 14SM+BC2'),g('14SM+MT',dt),g('14SM+BC2',dt)),
   wt(paste0(dt,': 14SM+MT - MT'),g('14SM+MT',dt),g('MT',dt)),
   wt(paste0(dt,': 14SM+BC2 - BC2'),g('14SM+BC2',dt),g('BC2',dt)))))
}
results <- list(); omnibus <- list(); descriptives <- list()
collect <- function(x) if(!is.null(x)) results[[length(results)+1L]] <<- x
collect_test <- function(fit,endpoint,family) {
 t <- safe(endpoint,as.data.frame(joint_tests(fit)))
 if(!is.null(t)){t$endpoint<-endpoint;t$family<-family;omnibus[[length(omnibus)+1L]]<<-t}
}
# 1. Survival: time to defined weight-loss onset, NOT time to death.
# Follow-up = last day with a body weight. HEP (humane endpoint) is not a column in the sheet, so it is inferred:
# removed before END_DAY and last weight <= HEP_FRAC x the mouse's maximum weight. Check HEP_calls.csv.
HEP_FRAC <- 0.80
wcols <- grep('^WT_D-?[0-9]+_GRAMS$',names(df),value=TRUE); wday <- as.integer(sub('^WT_D(-?[0-9]+)_GRAMS$','\\1',wcols))
wm <- suppressWarnings(sapply(df[wcols],as.numeric)); wm <- wm[,order(wday),drop=FALSE]; wday <- sort(wday)
df$LAST_WT_DAY <- apply(wm,1,function(x) if(all(is.na(x))) NA_real_ else max(wday[!is.na(x)]))
df$BW_MAX <- apply(wm,1,function(x) if(all(is.na(x[wday>=0]))) NA_real_ else max(x[wday>=0],na.rm=TRUE)) # max weight from diet switch (D0) on
last_w <- sapply(seq_len(nrow(wm)),function(i) if(is.na(df$LAST_WT_DAY[i])) NA_real_ else wm[i,match(df$LAST_WT_DAY[i],wday)])
df$HEP <- !is.na(df$LAST_WT_DAY) & df$LAST_WT_DAY<END_DAY & !is.na(last_w) & last_w<=HEP_FRAC*df$BW_MAX
df$LAST_WT_REL <- round(100*last_w/df$BW_MAX,1)
# Weight-loss onset recomputed from the daily weights: first visit from which every later visit is >5% below the
# mouse's running maximum weight since D0 (BWmax to date; loss >=5%; no recovery), with at least 2 such visits. NA = no onset.
ONSET_SOURCE <- 'weights' # 'weights' = computed here; 'sheet' = use WT_LOSS_ONSET as supplied
ONSET_LOSS <- 0.05; ONSET_MIN_VISITS <- 2L
onset_from_weights <- function(x) {
 k <- which(!is.na(x)&wday>=0); if(length(k)<ONSET_MIN_VISITS) return(NA_real_) # running max starts at diet switch (D0)
 xx <- x[k]; dd <- wday[k]; flag <- (1-xx/cummax(xx))>=ONSET_LOSS-1e-9; m <- length(xx)
 for(j in seq_len(m-ONSET_MIN_VISITS+1L)) if(all(flag[j:m])) return(dd[j])
 NA_real_
}
df$WT_LOSS_ONSET_SHEET <- df$WT_LOSS_ONSET
df$WT_LOSS_ONSET_CALC <- apply(wm,1,onset_from_weights)
write_out(df %>% transmute(ID,COL,DIET,onset_sheet=WT_LOSS_ONSET_SHEET,onset_from_weights=WT_LOSS_ONSET_CALC,agree=replace_na(ifelse((is.na(num(WT_LOSS_ONSET_SHEET,'WT_LOSS_ONSET'))&is.na(WT_LOSS_ONSET_CALC))|(!is.na(WT_LOSS_ONSET_CALC)&num(WT_LOSS_ONSET_SHEET,'WT_LOSS_ONSET')==WT_LOSS_ONSET_CALC),'yes','NO'),'NO')),'onset_comparison')
if(ONSET_SOURCE=='weights') df$WT_LOSS_ONSET <- as.character(df$WT_LOSS_ONSET_CALC)
write_out(df %>% select(ID,COL,DIET,WT_LOSS_ONSET,LAST_WT_DAY,LAST_WT_REL,BW_MAX,HEP),'HEP_calls')
if(is.null(FOLLOWUP_COL)) FOLLOWUP_COL <- 'LAST_WT_DAY'
onset <- num(df$WT_LOSS_ONSET,'WT_LOSS_ONSET')
missing_onset <- is.na(df$WT_LOSS_ONSET)|toupper(trimws(df$WT_LOSS_ONSET))%in%c('','NA','N/A')
if(any(is.na(onset)&!missing_onset)) stop('Resolve nonnumeric onset entries before survival analysis')
if(any(onset<0|onset>END_DAY,na.rm=TRUE)) stop('Onset outside follow-up range')
df$status <- as.integer(!is.na(onset))
if(!is.null(FOLLOWUP_COL)) {stopifnot(FOLLOWUP_COL%in%names(df));df$last_followup<-num(df[[FOLLOWUP_COL]],FOLLOWUP_COL)} else {df$last_followup<-ifelse(df$status==1,onset,if(ASSUME_COMPLETE_FOLLOWUP) END_DAY else NA_real_)}
df$time<-ifelse(df$status==1,onset,df$last_followup)
if(any(df$time<0|df$time>END_DAY,na.rm=TRUE))stop('Invalid follow-up time')
if(any(df$status==1 & onset>df$last_followup,na.rm=TRUE))stop('Onset after last follow-up')
write_out(df %>% select(ID,COL,DIET,SEX,status,time,last_followup),'survival_input')
write_out(df %>% group_by(COL,DIET) %>% summarise(n=n(),events=sum(status),unknown_followup=sum(is.na(time)),.groups='drop'),'survival_counts')
if(all(!is.na(df$time))) {
 km<-survfit(Surv(time,status)~group,data=df)
 write_out(broom::tidy(km),'KM_estimates')
 # Publication-style KM: % free of weight-loss onset; ticks = censored (last follow-up), dagger = HEP
 km_plot <- function(community,file) {
  sub <- df %>% filter(COMMUNITY==community) %>% droplevels()
  lab <- function(cn,dt) paste0(dt,' ',cn,'  (n=',sum(sub$COL==cn&sub$DIET==dt),')')
  grid <- expand.grid(COL=levels(sub$COL),DIET=c('FR','FF'),stringsAsFactors=FALSE) %>% mutate(lab=mapply(lab,COL,DIET),sp=ifelse(grepl('MT$',COL),'MT','BC2'))
  curves <- list(); cens <- list(); hep <- list()
  for(i in seq_len(nrow(grid))) {
   s <- sub %>% filter(COL==grid$COL[i],DIET==grid$DIET[i]); if(nrow(s)==0) next
   sf <- survfit(Surv(time,status)~1,data=s)
   sv <- function(t) {k<-which(sf$time<=t); if(length(k)) 100*sf$surv[max(k)] else 100}
   curves[[i]] <- data.frame(t=c(0,sf$time),y=c(100,100*sf$surv),lab=grid$lab[i])
   ct <- s %>% filter(status==0) %>% pull(time); if(length(ct)) cens[[i]] <- data.frame(t=ct,y=sapply(ct,sv),lab=grid$lab[i])
   ht <- s %>% filter(HEP) %>% pull(LAST_WT_DAY); if(length(ht)) hep[[i]] <- data.frame(t=ht,y=sapply(ht,sv),lab=grid$lab[i])
  }
  curves <- bind_rows(curves); cens <- bind_rows(cens); hep <- bind_rows(hep)
  # extend each curve to its last follow-up so the line runs to the end of observation
  endt <- sub %>% mutate(lab=mapply(lab,COL,DIET)) %>% group_by(lab) %>% summarise(t=max(time),.groups='drop')
  curves <- curves %>% group_by(lab) %>% group_modify(~bind_rows(.x,data.frame(t=endt$t[endt$lab==.y$lab],y=tail(.x$y,1)))) %>% ungroup()
  clr <- setNames(ifelse(grid$DIET=='FR','#1B8A3E','#E41A1C'),grid$lab)
  lt <- setNames(ifelse(grid$sp=='MT','solid','22'),grid$lab); lw <- setNames(ifelse(grid$sp=='MT',.7,1.8),grid$lab)
  p <- ggplot(curves,aes(t,y,color=lab,linetype=lab,linewidth=lab))+geom_step(direction='hv')+
   scale_color_manual(values=clr,breaks=grid$lab)+scale_linetype_manual(values=lt,breaks=grid$lab)+scale_linewidth_manual(values=lw,breaks=grid$lab)+
   scale_x_continuous(limits=c(0,50),breaks=seq(0,50,10),expand=expansion(mult=c(0,.02)))+scale_y_continuous(limits=c(0,105),breaks=c(0,50,100),expand=expansion(mult=0))+
   labs(title='Time to weight loss onset',subtitle='(≥5% BWmax for ≥2 checks)',x='Days after diet switch',y='Percent without weight loss',caption='† HEP (weight loss >20% BWmax); ticks = censored at last follow-up')+
   guides(color=guide_legend(nrow=2,title=NULL),linetype=guide_legend(nrow=2,title=NULL),linewidth=guide_legend(nrow=2,title=NULL))+
   theme_classic(base_size=14)+theme(legend.position='bottom',legend.key.width=grid::unit(1.6,'cm'),plot.title=element_text(hjust=.5),plot.subtitle=element_text(hjust=.5),plot.caption=element_text(hjust=0,size=10))
  if(nrow(cens)) p <- p+geom_point(data=cens,aes(t,y,color=lab),shape=124,size=3,inherit.aes=FALSE,show.legend=FALSE)
  if(nrow(hep)) p <- p+geom_text(data=hep,aes(t,y+5,label='†',color=lab),size=6,inherit.aes=FALSE,show.legend=FALSE)
  ggsave(file.path(output_dir,file),p,width=7.5,height=7.5)
 }
 safe('KM_plot_14SM',km_plot('14SM','KM_14SM.pdf'))
 safe('KM_plot_mono',km_plot('Mono','KM_mono.pdf'))
 pdf(file.path(output_dir,'KM.pdf'),width=9,height=6);plot(km,col=seq_along(levels(df$group)),lty=1:8,xlab='Days after diet switch',ylab='Probability free of weight-loss onset',mark.time=TRUE);legend('bottomleft',levels(df$group),col=seq_along(levels(df$group)),lty=1:8,cex=.75,bty='n');dev.off()
 safe('logrank', {lr<-survdiff(Surv(time,status)~group,data=df);write_out(data.frame(chisq=lr$chisq,df=length(lr$n)-1,p=pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE)),'logrank_global')})
 if(requireNamespace('survminer',quietly=TRUE)) safe('pairwise_logrank',write_out(as.data.frame(as.table(survminer::pairwise_survdiff(Surv(time,status)~group,data=df,p.adjust.method='BH')$p.value)),'logrank_pairwise_BH'))
 df$DS_WT<-num(df[['WT_D0_GRAMS']],'D0 weight')
 models<-list(unadjusted=Surv(time,status)~COL*DIET,sex=Surv(time,status)~COL*DIET+SEX,baseline_weight=Surv(time,status)~COL*DIET+SEX+DS_WT,additive=Surv(time,status)~COL+DIET+SEX+DS_WT)
 for(nm in names(models)) safe(paste0('cox_',nm),{
  fit<-coxph(models[[nm]],data=df,ties='efron',x=TRUE,model=TRUE)
  write_out(broom::tidy(fit,exponentiate=TRUE,conf.int=TRUE),paste0('cox_',nm))
  if(any(!is.finite(coef(fit)))||any(abs(coef(fit))>10,na.rm=TRUE)) record(nm,'Possible separation/sparse events: ordinary Cox HR/CI unreliable; consider penalized Cox')
  safe(paste0('PH_',nm),write_out(as.data.frame(cox.zph(fit)$table)%>% tibble::rownames_to_column('term'),paste0('cox_PH_',nm)))
  if(nm!='additive') collect(safe(nm,extract_contrasts(fit,paste0('onset_',nm),paste0('survival_',nm),'hazard_ratio')))
 })
} else record('survival','Skipped: censoring times unknown. Set FOLLOWUP_COL or verify complete follow-up and set ASSUME_COMPLETE_FOLLOWUP=TRUE')
# 2. Terminal endpoints. No arbitrary pseudocount for zero or BDL.
endpoint_fit <- function(col,family,logscale=FALSE,ord=FALSE) safe(col,{
 if(!col%in%names(df)) stop('Column absent')
 d<-df %>% mutate(Y=num(.data[[col]],col)) %>% filter(!is.na(Y))
 descriptives[[length(descriptives)+1L]] <<- d %>% group_by(COL,DIET) %>% summarise(n=n(),median=median(Y),q1=quantile(Y,.25),q3=quantile(Y,.75),mean=mean(Y),sd=sd(Y),.groups='drop') %>% mutate(endpoint=col)
 if(logscale&&any(d$Y<=0)) stop('Nonpositive values: specify assay-specific handling before log model')
 if(ord) { # ordinal: Wilcoxon contrasts (see wilcox_contrasts); effect = Hodges-Lehmann shift in score points
  w<-wilcox_contrasts(d);w$endpoint<-col;w$family<-family;w$scale<-'HL_shift_score';w$day<-NA_real_;collect(w)
 } else {
  if(logscale)d$Y<-log(d$Y);fit<-lm(Y~COL*DIET+SEX,data=d)
  collect(extract_contrasts(fit,col,family,if(logscale)'ratio' else 'difference'))
  collect_test(fit,col,family)
  # Same fitted cell means, reparameterized for biological interaction tests.
  fact <- lm(Y~COMMUNITY*SPECIES*DIET+SEX,data=d)
  collect_test(fact,paste0(col,'_factorial'),family)
  saveRDS(fit,file.path(output_dir,paste0('fit_',make.names(col),'.rds')))
 }
})
hist_cols<-c('Inflammation Assessment Score','Epithelial Damage Assessment Score','Hyperplasia-Dysplasia Assessment Score','Submucosal edema Assessment Score','Cecal histology score')
for(v in hist_cols) endpoint_fit(v,if(v=='Cecal histology score')'histology_total' else 'histology_components',ord=TRUE)
endpoint_fit('Mucus thickness_um','mucus',logscale=FALSE)
# Mucus thickness summary (raw um): mean and SD per colonization x diet
safe('mucus_summary',write_out(df %>% mutate(Y=num(`Mucus thickness_um`,'Mucus thickness_um')) %>% filter(!is.na(Y)) %>% group_by(COL,DIET) %>% summarise(n=n(),mean_um=mean(Y),sd_um=sd(Y),.groups='drop'),'mucus_thickness_summary'))
# Mucus power: FR vs FF within each colonization, two-sample t-test on the raw um scale (same scale as the mucus model).
# Observed ("post hoc") power is a function of the p-value and only descriptive; the minimum detectable fold change
# and the n/group needed for the observed effect are the useful outputs for planning. Check n_per_group_* before use:
# n_FR/n_FF count mice with a mucus value; with ~6 mice/group the SD estimate is still imprecise.
safe('mucus_power',{
 pw <- df %>% mutate(Y=num(`Mucus thickness_um`,'Mucus thickness_um')) %>% filter(!is.na(Y)) %>% mutate(L=Y) %>% # raw um scale
  group_by(COL) %>% group_modify(~{
   a<-.x$L[.x$DIET=='FR'];b<-.x$L[.x$DIET=='FF'];n1<-length(a);n2<-length(b)
   if(n1<2||n2<2) return(tibble(n_FR=n1,n_FF=n2))
   sp<-sqrt(((n1-1)*var(a)+(n2-1)*var(b))/(n1+n2-2));d<-mean(a)-mean(b);n<-2/(1/n1+1/n2)
   nreq<-function(pow) tryCatch(ceiling(power.t.test(delta=abs(d),sd=sp,power=pow)$n),error=function(e)NA_real_)
   tibble(n_FR=n1,n_FF=n2,mean_diff_FR_minus_FF_um=d,pooled_sd_um=sp,cohens_d=d/sp,
    observed_power=power.t.test(n=n,delta=abs(d),sd=sp)$power,
    min_detectable_diff_um_80=power.t.test(n=n,power=.8,sd=sp)$delta,
    n_per_group_80=nreq(.8),n_per_group_90=nreq(.9))
  }) %>% ungroup()
 write_out(pw,'mucus_power')
})
# Boxplots (all mice shown) with group comparisons from the same model as the endpoint fit
# (lm on log scale if logscale, ~COL*DIET+SEX). p-values: unadjusted and BH across the 12 prespecified comparisons;
# brackets show BH-adjusted p. Fig 1: colonizations compared within each diet. Fig 2: diets compared within each colonization.
# Fixed plot-area sizes (cm, height x width). 2-colonization panels (14SM+MT vs 14SM+BC2): 3.5 x 3; combined plots with
# 4 colonizations: 4 x 5; combined plot incl. 14SM (5 colonizations): 4 x 6.5.
PANEL_H2 <- 3.5; PANEL_W2 <- 3; PANEL_H <- 4; PANEL_W4 <- 5; PANEL_W5 <- 6.5; PANEL_H_WL <- 8 # 8 = height of the all-groups weight-loss plot when every p-value is drawn
SHOW_ALL_P <- TRUE # TRUE: draw brackets/p-values for every planned comparison (panel_*, weight-loss plots); FALSE: only p < 0.05
PLOT_P <- 'BH' # p-values printed on brackets: 'raw' = unadjusted contrast p; 'BH' = BH-adjusted over the 12 comparisons (both are in the CSVs)
DIET_COL <- c(FR='#1B8A3E',FF='#E41A1C')
# Point style per colonization: circle (14SM+MT), circle+x (MT), triangle (14SM), square (14SM+BC2), square+x (BC2); black border, fill = diet
COL_SHAPE <- c('14SM+MT'=21,'MT'=21,'14SM'=24,'14SM+BC2'=22,'BC2'=22); X_COLS <- c('MT','BC2')
# Deterministic horizontal spread: points in the same group whose y values lie within thr of each other (chained) are
# spaced evenly around the group's x position, so tied/near-tied values (e.g. histology scores) never overlap.
dodge_x <- function(x,y,thr,step=.2,maxhalf=.36) {
 off <- numeric(length(x))
 for(g in unique(x)) {i <- which(x==g); o <- i[order(y[i])]; cl <- cumsum(c(1,diff(y[o])>thr))
  for(k in unique(cl)) {j <- o[cl==k]; n <- length(j); if(n>1) {s <- min(step,2*maxhalf/(n-1)); off[j] <- (seq_len(n)-(n+1)/2)*s}}}
 x+off
}
point_layers <- function(pd,x='xj',y='Y',size=2.2) list(
 geom_point(data=pd,aes(x=.data[[x]],y=.data[[y]],shape=COL,fill=DIET),color='black',size=size,stroke=.6,inherit.aes=FALSE),
 geom_point(data=pd[pd$COL%in%X_COLS,],aes(x=.data[[x]],y=.data[[y]]),shape=4,color='black',size=size*.55,stroke=.5,inherit.aes=FALSE),
 scale_shape_manual(values=COL_SHAPE,guide='none'),scale_fill_manual(values=DIET_COL,breaks=c('FR','FF'),guide=guide_legend(override.aes=list(shape=21,size=3))))
# BSL (below sensitivity limit) text in the sheet: numb(bsl=TRUE) scores it as 0 (lowest, tied) for rank tests and plotting.
LCN2_LOD <- 78.1 # LCN-2 detection limit in pg/g (= 0.0781 pg/mg); BDL/BSL entries are plotted/ranked at this value
numb <- function(x,label,bsl=NULL) if(!is.null(bsl)) num(ifelse(toupper(trimws(as.character(x)))%in%c('BSL','BDL'),as.character(bsl),as.character(x)),label) else num(x,label)
stat_boxplots <- function(col,ylab,tag,logscale=FALSE,ord=FALSE,logaxis=FALSE,rank=FALSE,bsl=NULL,zlab='0') safe(paste0('boxplot_',tag),{
 d <- df %>% mutate(Y=numb(.data[[col]],col,bsl)) %>% filter(!is.na(Y))
 fo <- if(logscale) log(Y)~COL*DIET+SEX else Y~COL*DIET+SEX
 if(logscale&&any(d$Y<=0)) {record(paste0('boxplot_',tag),'Zero/nonpositive values: lm on log scale not possible, Wilcoxon rank-sum used instead'); logscale <- FALSE; rank <- TRUE}
 if(ord||rank) {
  s <- wilcox_contrasts(d)
 } else {
  fit <- lm(fo,data=d); emm <- emmeans(fit,~COL*DIET)
  s <- as.data.frame(summary(contrast(emm,method=contrast_grid(emm)),adjust='none'))
 }
 # Planned family (8): FR vs FF within each colonization + colonization pairs among FF mice only. FR-FR pairs are
# exploratory (no disease expected in FR): kept unadjusted in the CSV, not plotted, not part of the BH family.
 s$planned <- grepl('FR - FF$',s$contrast)|grepl('^FF: ',s$contrast)
 s$p_BH <- NA_real_; s$p_BH[s$planned] <- p.adjust(s$p.value[s$planned],'BH'); s$test <- if(ord||rank) 'Wilcoxon rank-sum' else 'lm contrast (t)'; write_out(s,paste0(tag,'_group_comparisons'))
 if(!any(!is.na(s$p_BH))) stop('No estimable comparisons')
 ylab <- if(ord) paste0(ylab,' (ordinal score)') else ylab
 zf0 <- if(logaxis&&any(d$Y<=0)) 10^(floor(log10(min(d$Y[d$Y>0])))-1) else 0 # axis floor for zeros on a log axis (defined before use in the note)
 s$p_plot <- if(PLOT_P=='raw') ifelse(s$planned,s$p.value,NA_real_) else s$p_BH; ptag <- if(PLOT_P=='raw') 'p' else 'p(BH)'
 padj <- if(PLOT_P=='raw') 'unadjusted p (BH-adjusted values in CSV); planned: FR vs FF per colonization, colonizations within FF' else 'BH-adjusted p across 8 planned comparisons (FR vs FF per colonization; colonizations within FF)'
 note <- if(ord) paste0('Ordinal score; Wilcoxon rank-sum tests; ',padj) else if(rank) paste0('Wilcoxon rank-sum tests',if(!is.null(bsl)) paste0('; values below the detection limit (BDL/BSL) plotted at the limit (',bsl,' pg/g)') else if(logaxis&&zf0>0) '; zeros shown at the axis floor' else '','; ',padj) else paste0('Brackets: ',padj)
 cp <- tibble(a=c('MT','14SM+MT','14SM+MT','14SM+BC2'),b=c('BC2','14SM+BC2','MT','BC2'))
 cmp <- bind_rows(
  tibble(type='col',pnl=rep(levels(df$DIET),each=nrow(cp)),g1=rep(cp$b,2),g2=rep(cp$a,2),label=paste0(rep(levels(df$DIET),each=nrow(cp)),': ',rep(cp$a,2),' - ',rep(cp$b,2))),
  tibble(type='diet',pnl=levels(df$COL),g1='FF',g2='FR',label=paste0(levels(df$COL),': FR - FF'))) %>%
  left_join(select(s,contrast,p.value,p_BH=p_plot),by=c('label'='contrast')) %>% filter(!is.na(p_BH))
 star <- function(p) ifelse(p<.001,'***',ifelse(p<.01,'**',ifelse(p<.05,'*','ns')))
 draw <- function(type) {
  pd <- d %>% mutate(x=if(type=='col') as.character(COL) else as.character(DIET),pnl=if(type=='col') as.character(DIET) else as.character(COL))
  xl <- if(type=='col') levels(df$COL) else levels(df$DIET); pd$x <- factor(pd$x,levels=xl)
  pd$pnl <- factor(pd$pnl,levels=if(type=='col') levels(df$DIET) else levels(df$COL))
  br <- cmp %>% filter(type==!!type) %>% group_by(pnl) %>% mutate(k=row_number()) %>% ungroup() %>%
   mutate(x1=match(g1,xl),x2=match(g2,xl),y=max(pd$Y)*(1.05+.10*(k-1)),pnl=factor(pnl,levels=levels(pd$pnl)),
          txt=paste0(star(p_BH),' ',ptag,'=',ifelse(p_BH<.001,'<0.001',sprintf('%.3f',p_BH))))
  ggplot(pd,aes(x,Y,fill=DIET))+geom_boxplot(outlier.shape=NA,alpha=.35,width=.6)+
   geom_point(position=position_jitter(width=.12,height=0,seed=1),size=1.8)+facet_wrap(~pnl,nrow=1,scales='free_x')+
   geom_segment(data=br,aes(x=x1,xend=x2,y=y,yend=y),inherit.aes=FALSE)+
   geom_text(data=br,aes(x=(x1+x2)/2,y=y,label=txt),inherit.aes=FALSE,vjust=-.4,size=2.8)+
   scale_y_continuous(expand=expansion(mult=c(.05,.25)))+scale_fill_manual(values=c(FF='#4C78A8',FR='#E45756'))+
   theme_bw()+labs(x=NULL,y=ylab,fill='Diet',caption=note)+theme(axis.text.x=element_text(angle=30,hjust=1))
 }
 ggsave(file.path(output_dir,paste0(tag,'_box_colonization_within_diet.pdf')),draw('col'),width=11,height=5.5)
 ggsave(file.path(output_dir,paste0(tag,'_box_diet_within_colonization.pdf')),draw('diet'),width=12,height=5)
 # Combined single panel: FR/FF side by side within each colonization (FR vs FF bracket, black);
 # same-diet colonization comparisons stacked above in diet color. Brackets show BH-adjusted p.
 ord <- intersect(c('14SM+MT','MT','14SM+BC2','BC2'),levels(df$COL))
 # logaxis: plot log10 values with 10^k tick labels (brackets stacked in log units); zeros sit at a floor one decade below the smallest positive value, labelled 0
 zf0 <- if(logaxis&&any(d$Y<=0)) 10^(floor(log10(min(d$Y[d$Y>0])))-1) else 0
 ty <- function(y) if(logaxis) log10(pmax(y,zf0)) else y
 ymaxp <- max(ty(d$Y)); yminp <- if(logaxis) floor(min(ty(d$Y))) else 0; Rp <- max(ymaxp-yminp,1e-9); step <- Rp*(if(logaxis) .15 else .09); y0 <- ymaxp+Rp*.04
 xp <- function(cn,dt) (match(cn,ord)-1)*3+ifelse(dt=='FR',0,1)
 pl <- setNames(cmp$p_BH,cmp$label); fp <- function(p) ifelse(p<.001,'<0.001',sprintf('%.3f',p))
 lv <- tibble(a=c('14SM+MT','14SM+BC2','MT','14SM+MT'),b=c('MT','BC2','BC2','14SM+BC2'),lev=c(1,1,2,3))
 b1 <- tibble(x1=xp(ord,'FR'),x2=xp(ord,'FF'),lev=1,col='black',p=pl[paste0(ord,': FR - FF')])
 b2 <- bind_rows(lapply(c('FR','FF'),function(dt) lv %>% mutate(x1=xp(a,dt),x2=xp(b,dt),lev=1+lev,col=dt,p=pl[paste0(dt,': ',a,' - ',b)])))
 br <- bind_rows(b1,b2) %>% filter(!is.na(p)) %>% mutate(y=y0+(lev-1)*step,txt=fp(p))
 seg <- bind_rows(br %>% transmute(x=x1,xend=x2,y,yend=y,col),br %>% transmute(x=x1,xend=x1,y=y-step*.25,yend=y,col),br %>% transmute(x=x2,xend=x2,y=y-step*.25,yend=y,col))
 pd <- d %>% mutate(xp=xp(as.character(COL),as.character(DIET))) %>% as.data.frame(); pd$Yp <- ty(pd$Y); pd$xj <- dodge_x(pd$xp,pd$Yp,.06*Rp)
 cols <- c(DIET_COL,black='black')
 pc <- ggplot(pd,aes(xp,Yp,color=DIET,group=xp))+geom_boxplot(outlier.shape=NA,fill=NA,width=.75,linewidth=.4)+
  point_layers(pd,y='Yp',size=2.4)+
  geom_segment(data=seg,aes(x=x,xend=xend,y=y,yend=yend,color=col),inherit.aes=FALSE,linewidth=.35)+
  geom_text(data=br,aes(x=(x1+x2)/2,y=y,label=txt,color=col),inherit.aes=FALSE,vjust=-.4,size=2.6,show.legend=FALSE)+
  scale_color_manual(values=cols,breaks=c('FR','FF'))+
  scale_x_continuous(breaks=(seq_along(ord)-1)*3+.5,labels=ord)+
  scale_y_continuous(breaks=if(logaxis) yminp:ceiling(ymaxp) else function(l) pretty(c(0,ymaxp)),labels=if(logaxis) function(b) sapply(b,function(z) if(is.na(z)) '' else if(zf0>0&&isTRUE(all.equal(z,yminp))) zlab else paste0("10^",round(z))) else waiver(),
   limits=c(yminp-.06*(max(br$y)+step-yminp),max(br$y)+step),expand=expansion(mult=c(0,0)))+coord_cartesian(clip='off')+
  theme_classic()+labs(x=NULL,y=ylab,color='Diet',fill='Diet',caption=paste(strwrap(paste0(note,'; coloured brackets = same-diet colonization comparisons'),75),collapse='\n'))
 pc <- pc+theme(panel.widths=grid::unit(PANEL_W4,'cm'),panel.heights=grid::unit(PANEL_H,'cm'),plot.caption=element_text(size=5,hjust=0),plot.margin=margin(8,8,8,8))
 tryCatch(ggsave(file.path(output_dir,paste0(tag,'_box_combined.pdf')),pc,width=PANEL_W4+3.5,height=PANEL_H+4.5,units='cm'),
  error=function(e) record(paste0('boxplot_',tag),paste0('combined plot failed at rendering: ',conditionMessage(e))))
})
stat_boxplots('Mucus thickness_um','Mucus thickness (um)','mucus',logscale=FALSE)
stat_boxplots('Cecal histology score','Cecal histology score','cecal_histology',ord=TRUE)
stat_boxplots('Cecal_LCN2_pg.g','Cecal LCN-2 (pg/g cecal contents)','cecal_LCN2',logaxis=TRUE,rank=TRUE,bsl=LCN2_LOD) # BSL entries -> detection limit 78.1 pg/g (tied lowest in the rank tests)
# Remaining measures, all four colonizations (same planned comparisons). Histology sub-scores are ordinal (Wilcoxon);
# enzyme activities: lm on log scale, falling back to Wilcoxon (zeros at the log-axis floor) if any value is 0.
for(h in list(c('Inflammation Assessment Score','Inflammation score','inflammation'),c('Epithelial Damage Assessment Score','Epithelial damage score','epithelial_damage'),
              c('Hyperplasia-Dysplasia Assessment Score','Hyperplasia-dysplasia score','hyperplasia_dysplasia'),c('Submucosal edema Assessment Score','Submucosal edema score','submucosal_edema')))
 stat_boxplots(h[1],h[2],h[3],ord=TRUE)
for(e in list(c('FUC_nKat_per_mg','FUC activity (nKat/mg protein)','FUC'),c('GAL_nKat_per_mg','GAL activity (nKat/mg protein)','GAL'),c('GGN_nKat_per_mg','GH101 activity (nKat/mg protein)','GH101_activity'),
              c('GLUC_nKat_per_mg','GLUC activity (nKat/mg protein)','GLUC'),c('NAG_nKat_per_mg','NAG activity (nKat/mg protein)','NAG'),c('SULF_nKat_per_g','SULF activity (nKat/g)','SULF')))
 stat_boxplots(e[1],e[2],e[3],logscale=TRUE,logaxis=TRUE)
endpoint_fit('Cecal_LCN2_pg.g','cecal_LCN2',logscale=TRUE)
# Both units are protein-normalized; per g = 1000 * per mg.
# Analyze each enzyme once, using the preferred reporting unit.
enzyme_cols <- c(paste0(c('FUC','GAL','GGN','GLUC','NAG'),'_nKat_per_mg'),
                 'SULF_nKat_per_g')
for(v in enzyme_cols) endpoint_fit(v,'enzyme_activity',logscale=TRUE)
# 3. Repeated outcomes. Day categorical, mouse random intercept. D0 covariate
# for absolute body weight and fecal LCN2; D0 not also an outcome in those models.
long_model <- function(d,endpoint,family,days,logscale=FALSE,baseline=FALSE) safe(endpoint,{
 d<-d %>% filter(!is.na(Y),DAY>=0)
 write_out(d,paste0('long_',make.names(endpoint)))
 if(baseline){b<-d %>% filter(DAY==0) %>% select(ID,B=Y);d<-inner_join(filter(d,DAY>0),b,by='ID')}
 else d<-filter(d,DAY>0)
 if(logscale){if(any(d$Y<=0)|| (baseline&&any(d$B<=0))) stop('Nonpositive assay values need explicit handling');d$Y<-log(d$Y);if(baseline)d$B<-log(d$B)}
 d$DAY<-factor(d$DAY)
 fit<-lmer(as.formula(paste('Y~COL*DIET*DAY+SEX',if(baseline)'+B' else '', '+(1|ID)')),data=d,REML=TRUE)
 if(isSingular(fit)) record(endpoint,'Singular random-intercept model; review')
 saveRDS(fit,file.path(output_dir,paste0('fit_',make.names(endpoint),'.rds')))
 collect_test(fit,endpoint,family)
 for(day in intersect(as.character(days),levels(d$DAY))) collect(safe(paste(endpoint,day),extract_contrasts(fit,endpoint,family,if(logscale)'ratio' else 'difference',day=day)))
})
wide_long<-function(cols,pattern){df %>% select(ID,COL,DIET,SEX,all_of(cols)) %>% pivot_longer(all_of(cols),names_to='source',values_to='value') %>% mutate(DAY=as.integer(sub(pattern,'\\1',source)),Y=num(value,'longitudinal'))}
weight<-wide_long(grep('^WT_D-?[0-9]+_GRAMS$',names(df),value=TRUE),'^WT_D(-?[0-9]+)_GRAMS$')
rel<-wide_long(grep('^DS-REL-WT_D-?[0-9]+$',names(df),value=TRUE),'^DS-REL-WT_D(-?[0-9]+)$')
rel$Y<-switch(REL_WT_SCALE,percent=rel$Y,ratio=100*rel$Y,percent_change=100+rel$Y,stop('Invalid relative weight scale'))
base<-weight %>% filter(DAY==0) %>% select(ID,base=Y)
check<-weight %>% inner_join(base,by='ID') %>% mutate(calc=100*Y/base) %>% select(ID,DAY,calc) %>% inner_join(rel %>% select(ID,DAY,Y),by=c('ID','DAY'))
write_out(check,'relative_weight_validation')
if(any(abs(check$calc-check$Y)>1,na.rm=TRUE)) record('relative weight','Mismatch vs calculated percentage >1 point: using recalculated weight from grams instead')
# Recalculate from grams consistently; use preplanned common days, not extra sick-mouse visits.
rel<-weight %>% inner_join(base,by='ID') %>% mutate(Y=100*Y/base)
common_days<-c(0,7,14,21,28,35,42,49)
for(nm in c('relative_weight','absolute_weight')) {
 d<-if(nm=='relative_weight')rel else weight
 d<-filter(d,DAY%in%common_days)
 long_model(d,nm,'weight',c(14,21,49),baseline=nm=='absolute_weight')
 p<-ggplot(mutate(d,Colonization=COL),aes(DAY,Y,group=ID,color=DIET))+geom_line(alpha=.45)+geom_point(size=.8)+facet_wrap(~Colonization)+theme_bw()+labs(y=if(nm=='relative_weight')'Weight (% D0)' else 'Weight (g)')
 ggsave(file.path(output_dir,paste0(nm,'.pdf')),p,width=9,height=6)
}
lcn<-wide_long(grep('^D[0-9]+_LCN2_pg\\.(mg|g)$',names(df),value=TRUE),'^D([0-9]+)_LCN2_pg\\.(mg|g)$')
long_model(lcn,'fecal_LCN2','fecal_LCN2',c(18,24,49),logscale=TRUE,baseline=TRUE)
# 3b. Body-weight figures that include the 14SM-only mice (df_all). Statistics here are descriptive/rank-based.
wmat <- function(d) {
 wc <- grep('^WT_D-?[0-9]+_GRAMS$',names(d),value=TRUE); dy <- as.integer(sub('^WT_D(-?[0-9]+)_GRAMS$','\\1',wc)); o <- order(dy)
 m <- suppressWarnings(sapply(d[wc[o]],as.numeric)); colnames(m) <- dy[o]; rownames(m) <- d$ID; m
}
Wall <- wmat(df_all); wdays <- as.integer(colnames(Wall))
DIET_COL <- c(FR='#1B8A3E',FF='#E41A1C')
# (a) Weight change (% of D0): mean +/- SD (set RIBBON <- 'sem' for SEM), three 14SM groups, each curve stopped at its HEP/end day.
GROUP_END <- c('14SM+MT'=18,'14SM'=35,'14SM+BC2'=49) # last day plotted per group (edit to match HEP timing)
VLINES <- data.frame(x=c(18,35,49),lab=c('14SM+MT\nHEP','14SM\nHEP','Experiment\nend'),lt=c('solid','dotted','dashed'))
RIBBON <- 'sem'
safe('weight_change_14SM',{
 lg <- data.frame(ID=rep(df_all$ID,ncol(Wall)),COL=rep(as.character(df_all$COL),ncol(Wall)),DIET=rep(as.character(df_all$DIET),ncol(Wall)),
  DAY=rep(wdays,each=nrow(Wall)),Y=as.vector(100*Wall/Wall[,'0'])) %>% filter(COL%in%names(GROUP_END),DAY>=0,!is.na(Y),DAY<=GROUP_END[COL])
 nm <- df_all %>% filter(COL%in%names(GROUP_END)) %>% count(COL,DIET,name='n_mice')
 sm <- lg %>% group_by(COL,DIET,DAY) %>% summarise(n=n(),mean=mean(Y),sd=sd(Y),sem=sd/sqrt(n),.groups='drop') %>% filter(n>=3) %>%
  left_join(nm,by=c('COL','DIET')) %>% mutate(lab=paste0(DIET,' ',COL,' (n=',n_mice,')'),band=if(RIBBON=='sem') sem else sd)
 write_out(sm,'weight_change_pct_D0_summary')
 grid <- distinct(sm,COL,DIET,lab) %>% mutate(COL=factor(COL,names(GROUP_END))) %>% arrange(COL,desc(DIET)) %>% mutate(COL=as.character(COL))
 clr <- setNames(DIET_COL[grid$DIET],grid$lab); shp <- setNames(c('14SM+MT'=21,'14SM'=24,'14SM+BC2'=22)[grid$COL],grid$lab)
 lt <- setNames(c('14SM+MT'='solid','14SM'='dotted','14SM+BC2'='22')[grid$COL],grid$lab)
 ylo <- floor(min(sm$mean-sm$band)/5)*5; yhi <- ceiling(max(sm$mean+sm$band)/5)*5
 p <- ggplot(sm,aes(DAY,mean,color=lab,fill=lab,linetype=lab,shape=lab,group=lab))+
  geom_ribbon(aes(ymin=mean-band,ymax=mean+band),alpha=.2,color=NA,show.legend=FALSE)+geom_line(linewidth=.7)+geom_point(size=2.4)+
  scale_color_manual(values=clr,breaks=grid$lab)+scale_fill_manual(values=clr,breaks=grid$lab)+scale_shape_manual(values=shp,breaks=grid$lab)+scale_linetype_manual(values=lt,breaks=grid$lab)+
  scale_x_continuous(breaks=c(0,7,14,21,28,35,42,49),limits=c(0,50),expand=expansion(mult=c(0,.02)))+
  coord_cartesian(ylim=c(ylo,yhi+8),clip='off')+
  labs(x='Days after diet switch',y='Weight change (%)',caption=paste0('Mean ± ',toupper(RIBBON),'; days with <3 mice not shown; each curve stops at its HEP/end day'))+
  guides(color=guide_legend(title=NULL),fill=guide_legend(title=NULL),shape=guide_legend(title=NULL),linetype=guide_legend(title=NULL))+
  theme_classic(base_size=13)+theme(legend.key.width=grid::unit(1.2,'cm'),plot.margin=margin(30,10,5,5))
 for(i in seq_len(nrow(VLINES))) p <- p+annotate('segment',x=VLINES$x[i],xend=VLINES$x[i],y=ylo,yend=yhi+4,linetype=VLINES$lt[i],linewidth=.4)+
   annotate('text',x=VLINES$x[i],y=yhi+4.5,label=VLINES$lab[i],vjust=0,size=3,lineheight=.9)
 ggsave(file.path(output_dir,'weight_change_14SM_groups.pdf'),p,width=8.5,height=5.5)
})
# (b) Weight loss (% of BWmax) at D18-21: per mouse, D21 weight (else the last weight on D18-20) vs the mouse's maximum weight
# from D0 up to that day. Rank-sum tests (many zeros/ties), BH over all comparisons; brackets drawn only when BH p < 0.05.
safe('weight_loss_BWmax',{
 sel <- apply(Wall,1,function(w) if(!is.na(w[as.character(21)])) 21L else {k<-which(wdays>=18&wdays<=20&!is.na(w)); if(length(k)) max(wdays[k]) else NA_integer_})
 ld <- data.frame(ID=df_all$ID,COL=as.character(df_all$COL),DIET=as.character(df_all$DIET),dsel=sel,loss=NA_real_)
 for(i in seq_len(nrow(ld))) if(!is.na(sel[i])) {w <- Wall[i,]; mx <- max(w[wdays>=0&wdays<=sel[i]],na.rm=TRUE); ld$loss[i] <- 100*(1-w[as.character(sel[i])]/mx)}
 ld <- ld %>% filter(!is.na(loss)); write_out(ld,'weight_loss_pct_BWmax_D18_21')
 ord <- intersect(c('14SM+MT','14SM','14SM+BC2','MT','BC2'),unique(ld$COL))
 gl <- function(cn,dt) ld$loss[ld$COL==cn&ld$DIET==dt]
 tst <- function(label,x1,x2,a,b) if(length(a)>=2&&length(b)>=2) data.frame(label=label,x1=x1,x2=x2,p=suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value),col=NA_character_) else NULL
 xp <- function(cn,dt) (match(cn,ord)-1)*3+ifelse(dt=='FR',0,1)
 st <- bind_rows(
  # planned family (8), as in the box plots: FR vs FF in MT, BC2, 14SM+MT, 14SM+BC2 + 4 FF colonization pairs; 14SM is shown but not tested
  lapply(intersect(ord,c('14SM+MT','MT','14SM+BC2','BC2')),function(cn) {t <- tst(paste0(cn,': FR vs FF'),xp(cn,'FR'),xp(cn,'FF'),gl(cn,'FR'),gl(cn,'FF')); if(!is.null(t)) t$col <- 'black'; t}),
  lapply('FF',function(dt) bind_rows(lapply(list(c('MT','BC2'),c('14SM+MT','14SM+BC2'),c('14SM+MT','MT'),c('14SM+BC2','BC2')),function(pr) {if(!all(pr%in%ord)) return(NULL);t <- tst(paste0(dt,': ',pr[1],' vs ',pr[2]),xp(pr[1],dt),xp(pr[2],dt),gl(pr[1],dt),gl(pr[2],dt)); if(!is.null(t)) t$col <- dt; t}))))
 st$p_BH <- p.adjust(st$p,'BH'); write_out(st %>% select(label,p,p_BH),'weight_loss_pct_BWmax_comparisons')
 # greedy stacking of the significant brackets (narrowest first) so none overlap
 br <- st %>% filter(!is.na(p_BH),SHOW_ALL_P|p_BH<.05) %>% mutate(w=x2-x1) %>% arrange(w) %>% mutate(lev=NA_integer_)
 for(i in seq_len(nrow(br))) {l <- 1L; repeat {clash <- any(br$lev[seq_len(i-1)]==l & br$x1[seq_len(i-1)]<=br$x2[i]+.3 & br$x2[seq_len(i-1)]>=br$x1[i]-.3,na.rm=TRUE); if(!clash) break; l <- l+1L}; br$lev[i] <- l}
 ymax <- max(ld$loss); step <- max(ymax,5)*.11; y0 <- ymax+step*.6
 br <- br %>% mutate(y=y0+(lev-1)*step,txt=ifelse(p_BH<1e-4,'<0.0001',sprintf('%.4f',p_BH)))
 top <- if(nrow(br)) max(br$y)+step*1.2 else ymax*1.2
 seg <- bind_rows(br %>% transmute(x=x1,xend=x2,y,yend=y,col),br %>% transmute(x=x1,xend=x1,y=y-step*.25,yend=y,col),br %>% transmute(x=x2,xend=x2,y=y-step*.25,yend=y,col))
 hdr <- ld %>% group_by(COL) %>% summarise(lo=min(dsel),hi=max(dsel),.groups='drop') %>% mutate(x=(match(COL,ord)-1)*3+.5,txt=ifelse(lo==hi,as.character(lo),paste0(lo,'–',hi)))
 pd <- ld %>% mutate(xp=xp(COL,DIET)) %>% as.data.frame(); pd$xj <- dodge_x(pd$xp,pd$loss,.06*max(ld$loss)); cols <- c(DIET_COL,black='black')
 p <- ggplot(pd,aes(xp,loss,group=xp))+geom_boxplot(aes(color=DIET),outlier.shape=NA,fill=NA,width=.75,linewidth=.4)+
  point_layers(pd,y='loss',size=2.4)+
  geom_segment(data=seg,aes(x=x,xend=xend,y=y,yend=yend,color=col),inherit.aes=FALSE,linewidth=.35)+
  geom_text(data=br,aes(x=(x1+x2)/2,y=y,label=txt,color=col),inherit.aes=FALSE,vjust=-.4,size=2.6,show.legend=FALSE)+
  geom_text(data=hdr,aes(x=x,y=top*1.02,label=txt),inherit.aes=FALSE,vjust=0,size=3.5)+
  annotate('text',x=mean(hdr$x),y=top*1.02+step*1.1,label='Days after diet switch',vjust=0,size=3.8)+
  scale_color_manual(values=cols,breaks=c('FR','FF'))+
  scale_x_continuous(breaks=(seq_along(ord)-1)*3+.5,labels=ord)+
  scale_y_continuous(breaks=function(l) pretty(c(0,ymax)),expand=expansion(mult=c(.02,0)))+
  coord_cartesian(ylim=c(-.06*top,top),clip='off')+
  theme_classic(base_size=13)+theme(plot.margin=margin(35,10,5,5),axis.text.x=element_text(angle=20,hjust=1))+
  labs(x=NULL,y='Weight loss (% BWmax)',color='Diet',fill='Diet',caption=paste(strwrap('Rank-sum tests; BH-adjusted p across the 8 planned comparisons (FR vs FF per colonization; colonization pairs within FF); 14SM shown, not tested; BWmax = max weight from D0',90),collapse='\n'))
 PH <- if(SHOW_ALL_P) PANEL_H_WL else PANEL_H # all 15 brackets need more room than the standard 4 cm plot area
 p <- p+theme(panel.widths=grid::unit(PANEL_W5,'cm'),panel.heights=grid::unit(PH,'cm'),plot.caption=element_text(size=5,hjust=0),text=element_text(size=8))
 ggsave(file.path(output_dir,'weight_loss_pct_BWmax_D18_21.pdf'),p,width=PANEL_W5+3.5,height=PH+5.5,units='cm')
})
# 3c. Compact manuscript panels, 14SM+MT vs 14SM+BC2 only (FR/FF each). Fixed plot area: PANEL_W4 x PANEL_H cm.
# Planned comparisons (3): FR vs FF within each colonization; 14SM+MT vs 14SM+BC2 among FF. BH over these 3 (CSV);
# brackets drawn if the plotted p (PLOT_P) < 0.05. Tests: Wilcoxon rank-sum, or lm (log scale if logy; ~COL*DIET+SEX) contrasts.
panel_fig <- function(d,ylab,tag,test,logy=FALSE,show='box',days=NULL,cols=c('14SM+MT','14SM+BC2'),zlab='0',logtest=NULL,blank=NULL) safe(paste0('panel_',tag),{
 lt <- if(is.null(logtest)) logy else logtest # lt: lm on log scale (independent of whether the axis is logarithmic)
 # blank: optional data.frame(Y=...) of assay blanks, drawn as a third group of open grey circles and compared with each FF group
 hasb <- !is.null(blank)&&nrow(blank)>=2; if(hasb) blank <- blank %>% filter(!is.na(Y))
 ord2 <- cols; nc <- length(ord2); xcen <- ((nc-1)*3+1)/2; xb <- (nc-1)*3+3; xmaxp <- if(hasb) xb else (nc-1)*3+1; pw <- PANEL_W2*((xmaxp+1.4)/5.4) # panel width scales with the number of groups
 d <- d %>% filter(COL%in%ord2,!is.na(Y)) %>% mutate(COL=factor(as.character(COL),ord2),DIET=factor(as.character(DIET),c('FR','FF')))
 if(lt&&test=='lm'&&any(d$Y<=0)) {record(paste0('panel_',tag),'Zero/nonpositive values: lm on log scale not possible, Wilcoxon rank-sum used instead'); test <- 'wilcox'}
 if(logy&&any(d$Y<=0)&&all(d$Y<=0)) stop('No positive values for a log axis')
 # log display with zeros: they sit at a floor one decade below the smallest positive value, labelled 0
 zf <- if(logy&&any(d$Y<=0)) 10^(floor(log10(min(d$Y[d$Y>0])))-1) else NULL
 g <- function(cn,dt) d$Y[d$COL==cn&d$DIET==dt]
 cm <- tibble(label=paste0(ord2,': FR vs FF'),c1=ord2,d1='FR',c2=ord2,d2='FF')
 if(nc==2) cm <- bind_rows(cm,tibble(label=paste0('FF: ',ord2[1],' vs ',ord2[2]),c1=ord2[1],d1='FF',c2=ord2[2],d2='FF'))
 if(test=='wilcox') {
  cm$p <- mapply(function(c1,d1,c2,d2){a<-g(c1,d1);b<-g(c2,d2); if(length(a)>=2&&length(b)>=2) suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value) else NA_real_},cm$c1,cm$d1,cm$c2,cm$d2)
 } else {
  dd <- d %>% mutate(Z=if(lt) log(Y) else Y)
  fit <- if('SEX'%in%names(dd)&&nlevels(factor(dd$SEX))>1) lm(Z~COL*DIET+SEX,data=dd) else lm(Z~COL*DIET,data=dd)
  emm <- emmeans(fit,~COL*DIET); gr <- as.data.frame(emm)
  L <- setNames(lapply(seq_len(nrow(cm)),function(i){v<-rep(0,nrow(gr));v[gr$COL==cm$c1[i]&gr$DIET==cm$d1[i]]<-1;v[gr$COL==cm$c2[i]&gr$DIET==cm$d2[i]]<- -1;v}),cm$label)
  cm$p <- as.data.frame(summary(contrast(emm,method=L),adjust='none'))$p.value
 }
 cm$test <- if(test=='wilcox') 'Wilcoxon rank-sum' else if(lt) 'lm contrast, log scale, sex-adjusted' else 'lm contrast, sex-adjusted'
 if(hasb) { # each FF group vs the blanks (blanks have no sex/colonization, so a two-sample test on the same scale)
  bm <- tibble(label=paste0('FF ',ord2,' vs Blank'),c1=ord2,d1='FF',c2='Blank',d2='Blank')
  bm$p <- sapply(ord2,function(cn){a<-g(cn,'FF'); b<-blank$Y; if(length(a)<2||length(b)<2) return(NA_real_)
   if(test=='lm'&&lt&&all(c(a,b)>0)) t.test(log(a),log(b))$p.value else if(test=='lm'&&!lt) t.test(a,b)$p.value else suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value)})
  bm$test <- if(test=='lm') 'Welch t-test vs blank' else 'Wilcoxon rank-sum vs blank'
  cm <- bind_rows(cm,bm)
 }
 cm$p_BH <- p.adjust(cm$p,'BH'); cm$p_show <- if(PLOT_P=='raw') cm$p else cm$p_BH
 write_out(cm,paste0(tag,'_panel_comparisons'))
 tf <- function(y) if(logy) log10(if(is.null(zf)) y else pmax(y,zf)) else y
 xp <- function(cn,dt) ifelse(as.character(cn)=='Blank',xb,(match(as.character(cn),ord2)-1)*3+ifelse(as.character(dt)=='FF',1,0))
 pd <- d %>% mutate(xp=xp(COL,DIET),yp=tf(Y)) %>% as.data.frame()
 bp <- if(hasb) data.frame(xp=xb,Y=blank$Y,yp=tf(blank$Y)) else NULL
 ymax <- max(c(pd$yp,bp$yp)); ymin <- if(logy) floor(min(c(pd$yp,bp$yp))) else 0; Rd <- ymax-ymin; if(Rd<=0) Rd <- 1
 pd$xj <- dodge_x(pd$xp,pd$yp,.07*Rd); if(hasb) bp$xj <- dodge_x(bp$xp,bp$yp,.07*Rd)
 br <- cm %>% mutate(x1=xp(c1,d1),x2=xp(c2,d2),w=x2-x1) %>% filter(!is.na(p_show),SHOW_ALL_P|p_show<.05) %>% arrange(w) %>% mutate(lev=NA_integer_)
 for(i in seq_len(nrow(br))) {l <- 1L; repeat {clash <- any(br$lev[seq_len(i-1)]==l & br$x1[seq_len(i-1)]<=br$x2[i]+.3 & br$x2[seq_len(i-1)]>=br$x1[i]-.3,na.rm=TRUE); if(!clash) break; l <- l+1L}; br$lev[i] <- l}
 step <- .13*Rd; br <- br %>% mutate(y=ymax+.08*Rd+(lev-1)*step,txt=ifelse(p_show<1e-4,'<0.0001',sprintf('%.4f',p_show)))
 ytop <- if(nrow(br)) max(br$y)+step*.9 else ymax+.1*Rd; Ra <- ytop-ymin
 seg <- bind_rows(br %>% transmute(x=x1,xend=x2,y,yend=y),br %>% transmute(x=x1,xend=x1,y=y-step*.2,yend=y),br %>% transmute(x=x2,xend=x2,y=y-step*.2,yend=y))
 bk <- if(logy) ymin:ceiling(ymax) else pretty(c(ymin,ymax))
 p <- ggplot(pd,aes(xp,yp))
 if(show=='box') p <- p+geom_boxplot(aes(group=xp),outlier.shape=NA,fill=NA,width=.7,linewidth=.35,color='black')
 else {
  sm <- bind_rows(pd[,c('xp','Y')],bp[,c('xp','Y')]) %>% group_by(xp) %>% summarise(m=mean(Y),s=sd(Y),.groups='drop') %>% mutate(c=tf(m),hi=tf(m+s),lo=if(logy) ifelse(m-s>0,log10(pmax(m-s,1e-300)),ymin) else m-s)
  p <- p+geom_segment(data=sm,aes(x=xp-.32,xend=xp+.32,y=c,yend=c),linewidth=.5)+geom_errorbar(data=sm,aes(x=xp,ymin=lo,ymax=hi),width=.25,linewidth=.4,inherit.aes=FALSE)
 }
 p <- p+point_layers(pd,y='yp',size=2.2)
 if(hasb) p <- p+geom_point(data=bp,aes(x=xj,y=yp),shape=21,fill=NA,color='grey55',size=2.2,stroke=.7,inherit.aes=FALSE) # blanks: open grey circles
 p <- p+
  geom_segment(data=seg,aes(x=x,xend=xend,y=y,yend=yend),inherit.aes=FALSE,linewidth=.3)+
  geom_text(data=br,aes(x=(x1+x2)/2,y=y,label=txt),inherit.aes=FALSE,vjust=-.35,size=2.5)+
  scale_x_continuous(breaks=c(as.vector(rbind((0:(nc-1))*3,(0:(nc-1))*3+1)),if(hasb) xb),labels=c(rep(c('FR','FF'),nc),if(hasb) 'Blank'),limits=c(-.7,xmaxp+.7),expand=expansion(0))+
  scale_y_continuous(breaks=bk,labels=if(logy) function(b) sapply(b,function(z) if(is.na(z)) '' else if(!is.null(zf)&&isTRUE(all.equal(z,ymin))) zlab else paste0("10^",round(z))) else waiver(),expand=expansion(0))+
  coord_cartesian(ylim=c(ymin-.07*Ra,ytop),clip='off',expand=FALSE)+labs(x=NULL,y=ylab)+
  theme_classic(base_size=8)+theme(legend.position='none',panel.widths=grid::unit(pw,'cm'),panel.heights=grid::unit(PANEL_H2,'cm'),plot.margin=margin(35,8,40,5))
 for(i in seq_along(ord2)) {xs <- (i-1)*3
  p <- p+annotate('segment',x=xs-.35,xend=xs+1.35,y=ymin-.2*Ra,yend=ymin-.2*Ra,linewidth=1.1)+annotate('text',x=xs+.5,y=ymin-.25*Ra,label=ord2[i],vjust=1,size=2.8)
  if(!is.null(days)&&!is.na(days[ord2[i]])) p <- p+annotate('text',x=xs+.5,y=ytop+.03*Ra,label=days[ord2[i]],vjust=0,size=2.8)}
 p <- p+annotate('text',x=xcen,y=ytop+.14*Ra,label='Days after diet switch',vjust=0,size=2.8)
 ggsave(file.path(output_dir,paste0('panel_',tag,'.pdf')),p,width=pw+3.5,height=PANEL_H2+4.5,units='cm')
})
term_data <- function(col,bsl=NULL) df %>% mutate(Y=numb(.data[[col]],col,bsl)) %>% select(ID,COL,DIET,SEX,Y,LAST_WT_DAY)
term_days <- function(d) {x <- d %>% filter(!is.na(Y),!is.na(LAST_WT_DAY)) %>% group_by(COL) %>% summarise(lo=min(LAST_WT_DAY),hi=max(LAST_WT_DAY),.groups='drop'); setNames(ifelse(x$lo==x$hi,as.character(x$lo),paste0(x$lo,'–',x$hi)),as.character(x$COL))}
if(exists('ld')) {w <- ld %>% mutate(Y=loss); wd <- w %>% group_by(COL) %>% summarise(lo=min(dsel),hi=max(dsel),.groups='drop')
 panel_fig(w,'Weight loss (% BWmax)','wtloss','wilcox',show='box',days=setNames(ifelse(wd$lo==wd$hi,as.character(wd$lo),paste0(wd$lo,'–',wd$hi)),wd$COL))}
for(sp in list(list('Cecal_LCN2_pg.g','Cecal LCN-2 (pg/g cecal contents)','LCN2','wilcox',TRUE,'meansd',LCN2_LOD), # BSL -> detection limit; rank test (log axis for display)
               list('Cecal histology score','Cecal histology score','histology','wilcox',FALSE,'meansd'),
               NULL)) if(!is.null(sp)) {
 td <- term_data(sp[[1]],bsl=if(length(sp)>=7) sp[[7]] else NULL); panel_fig(td,sp[[2]],sp[[3]],sp[[4]],logy=sp[[5]],show=sp[[6]],days=term_days(td))
}
# GH101 activity: linear axis (as in the reference figure), lm on the log scale, plus the assay blanks as open grey circles
bl <- if(nrow(blanks)&&'GGN_nKat_per_mg'%in%names(blanks)) data.frame(Y=num(blanks[['GGN_nKat_per_mg']],'GGN_nKat_per_mg blanks')) else NULL
td <- term_data('GGN_nKat_per_mg'); panel_fig(td,'GH101 activity (nKat/mg protein)','GH101_activity','lm',logy=FALSE,logtest=TRUE,show='meansd',days=term_days(td),blank=bl)
# Same 2-colonization panels for the remaining measures (mucus, histology sub-scores, other enzyme activities).
for(m in list(list('Mucus thickness_um','Mucus layer thickness (µm)','mucus','lm',FALSE,'box',FALSE),
              list('Inflammation Assessment Score','Inflammation score','inflammation','wilcox',FALSE,'meansd',FALSE),
              list('Epithelial Damage Assessment Score','Epithelial damage score','epithelial_damage','wilcox',FALSE,'meansd',FALSE),
              list('Hyperplasia-Dysplasia Assessment Score','Hyperplasia-dysplasia score','hyperplasia_dysplasia','wilcox',FALSE,'meansd',FALSE),
              list('Submucosal edema Assessment Score','Submucosal edema score','submucosal_edema','wilcox',FALSE,'meansd',FALSE),
              list('FUC_nKat_per_mg','FUC activity (nKat/mg protein)','FUC','lm',TRUE,'meansd',TRUE),
              list('GAL_nKat_per_mg','GAL activity (nKat/mg protein)','GAL','lm',TRUE,'meansd',TRUE),
              list('GLUC_nKat_per_mg','GLUC activity (nKat/mg protein)','GLUC','lm',TRUE,'meansd',TRUE),
              list('NAG_nKat_per_mg','NAG activity (nKat/mg protein)','NAG','lm',TRUE,'meansd',TRUE),
              list('SULF_nKat_per_g','SULF activity (nKat/g)','SULF','lm',TRUE,'meansd',TRUE))) {
 td <- term_data(m[[1]]); panel_fig(td,m[[2]],m[[3]],m[[4]],logy=m[[5]],show=m[[6]],days=term_days(td),logtest=m[[7]])
}
# GH101 transcripts of Ruminococcus torques (cecal metatranscriptome, CoPM) from Table S22: 14SM+MT only (FR vs FF).
# Layout: rows 3/4 = colonization/diet per sample (cols C onward), row 5 = sample ID; gene in col A, contributor in col B.
safe('GH101_transcript',{
 s22 <- read_excel(workbook_file,sheet='Table S22',range=cell_limits(c(1,1),c(3000,60)),col_names=FALSE,col_types='text',.name_repair='minimal')
 rr <- which(trimws(s22[[1]])=='GH101'&trimws(s22[[2]])=='g__Blautia.s__Ruminococcus_torques'); if(length(rr)!=1) stop('Expected exactly one GH101 / R. torques row in Table S22; found ',length(rr))
 cc <- 3:ncol(s22); cc <- cc[!is.na(unlist(s22[5,cc]))]
 tr <- data.frame(ID=as.character(unlist(s22[5,cc])),COL=gsub('\\s+','',toupper(unlist(s22[3,cc]))),DIET=toupper(trimws(unlist(s22[4,cc]))),Y=suppressWarnings(as.numeric(unlist(s22[rr,cc]))),stringsAsFactors=FALSE)
 write_out(tr,'GH101_transcript_R_torques_input'); message('S22 GH101 / R. torques: ',paste(names(table(paste(tr$COL,tr$DIET))),table(paste(tr$COL,tr$DIET)),collapse='; '))
 dd <- term_days(term_data('Cecal_LCN2_pg.g'))[c('14SM+MT')] # same cohort/sampling window as the other 14SM+MT cecal readouts (assumed)
 panel_fig(tr,'GH101 transcripts, R. torques (CoPM)','GH101_transcript','wilcox',show='meansd',days=dd,cols='14SM+MT')
})
# 3d. Microbiota panels (relative abundance, %). Column D21 = the "18-21" sampling (14SM+MT mice reached HEP at D18-21).
# (1) M. torques in 14SM+MT over time, FR vs FF. Cecal M. torques = RT_CEC (R. torques; the sheet has no MT_CEC) - confirm.
#     Wilcoxon rank-sum per timepoint, BH over the tested timepoints (baseline D0 reported but excluded from the family
#     and not drawn). Brackets drawn for every tested timepoint, as in the reference figure.
# Same panel for A. muciniphila (AM), B. intestinihominis (BI), B. thetaiotaomicron (BT), B. caccae (BC); file panel_<code>_abundance_14SM_MT.pdf
for(sp in list(list('MT','M. torques','RT_CEC','MT'),list('AM','A. muciniphila','AM_CEC','AM'),list('BI','B. intestinihominis','BI_CEC','BI'),
               list('BT','B. thetaiotaomicron','BT_CEC','BT'),list('BC','B. caccae','BC_CEC','BC'))) local({
 code <- sp[[1]]; sp_lab <- sp[[2]]
 safe(paste0(code,'_abundance_panel'),{
 d <- df %>% filter(COL=='14SM+MT'); tp <- setNames(c(paste0(code,'_D0'),paste0(code,'_D7'),paste0(code,'_D14'),paste0(code,'_D21'),sp[[3]]),c('0','7','14','18–21','Cec'))
 if(!all(tp%in%names(d))) stop('Missing columns: ',paste(setdiff(tp,names(d)),collapse=', '))
 lg <- bind_rows(lapply(seq_along(tp),function(i) data.frame(ID=d$ID,DIET=as.character(d$DIET),TP=names(tp)[i],i=i,Y=num(d[[tp[i]]],tp[i])))) %>% filter(!is.na(Y))
 st <- bind_rows(lapply(seq_along(tp),function(i){a<-lg$Y[lg$i==i&lg$DIET=='FR'];b<-lg$Y[lg$i==i&lg$DIET=='FF']
  data.frame(TP=names(tp)[i],i=i,n_FR=length(a),n_FF=length(b),mean_FR=mean(a),sd_FR=sd(a),mean_FF=mean(b),sd_FF=sd(b),
   p=if(length(a)>=2&&length(b)>=2) suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value) else NA_real_)}))
 k <- st$TP!='0'&!is.na(st$p); st$p_BH <- NA_real_; st$p_BH[k] <- p.adjust(st$p[k],'BH'); st$p_show <- if(PLOT_P=='raw') ifelse(k,st$p,NA_real_) else st$p_BH
 write_out(st,paste0(code,'_abundance_14SM_MT_stats'))
 R <- max(lg$Y); pd <- lg %>% mutate(xp=(i-1)*3+(DIET=='FF'),COL='14SM+MT') %>% as.data.frame(); pd$xj <- dodge_x(pd$xp,pd$Y,.05*R)
 br <- st %>% filter(!is.na(p_show)) %>% mutate(x1=(i-1)*3,x2=(i-1)*3+1,y=R*1.06,txt=ifelse(p_show<1e-4,'<0.0001',sprintf('%.4f',p_show)))
 top <- R*1.2; seg <- bind_rows(br %>% transmute(x=x1,xend=x2,y,yend=y),br %>% transmute(x=x1,xend=x1,y=y-R*.05,yend=y),br %>% transmute(x=x2,xend=x2,y=y-R*.05,yend=y))
 p <- ggplot(pd,aes(xp,Y,group=xp))+geom_boxplot(outlier.shape=NA,fill='grey92',color='black',width=.7,linewidth=.35)+point_layers(pd,y='Y',size=2.4)+
  geom_segment(data=seg,aes(x=x,xend=xend,y=y,yend=yend),inherit.aes=FALSE,linewidth=.3)+geom_text(data=br,aes(x=(x1+x2)/2,y=y,label=txt),inherit.aes=FALSE,vjust=-.35,size=2.5)+
  scale_fill_manual(values=DIET_COL,breaks=c('FR','FF'),labels=c(FR='Fiber-rich (FR)',FF='Fiber-free (FF)'),guide=guide_legend(override.aes=list(shape=21,size=3)))+
  scale_x_continuous(breaks=(seq_along(tp)-1)*3+.5,labels=names(tp),limits=c(-.8,(length(tp)-1)*3+1.8),expand=expansion(0))+
  scale_y_continuous(breaks=pretty(c(0,R)),limits=c(-.06*top,top),expand=expansion(0))+coord_cartesian(clip='off')+
  labs(x='Days after diet switch',y=bquote(italic(.(sp_lab))~'(%)'),fill=NULL)+theme_classic(base_size=8)+
  theme(legend.position='bottom',panel.widths=grid::unit(PANEL_W5,'cm'),panel.heights=grid::unit(PANEL_H,'cm'))
 ggsave(file.path(output_dir,paste0('panel_',code,'_abundance_14SM_MT.pdf')),p,width=PANEL_W5+3,height=PANEL_H+3.5,units='cm')
 })
})
# (2) log2 fold change of relative abundance (%) from D7 to D21 (18-21) in FF mice: MT (14SM+MT, circles) vs BC2 (14SM+BC2,
#     squares). Biomarker = the introduced species itself (MT in 14SM+MT, BC2 in 14SM+BC2); mucin degraders BT, BC, BI, AM.
#     log2FC needs both values > 0 (zeros are excluded, no pseudocount). Per taxon: Welch t-test on log2FC between the two
#     colonizations, BH over the 5 taxa (Wilcoxon also in the CSV); brackets only if the plotted p < 0.05.
safe('mucin_degrader_log2FC',{
 g <- df %>% filter(COL%in%c('14SM+MT','14SM+BC2'),DIET=='FF'); cats <- c('MT/BC2','BT','BC','BI','AM')
 nm <- function(cn) if(cn%in%names(g)) suppressWarnings(as.numeric(g[[cn]])) else rep(NA_real_,nrow(g))
 lf <- bind_rows(lapply(seq_along(cats),function(i){tax <- if(cats[i]=='MT/BC2') ifelse(g$COL=='14SM+MT','MT','BC2') else cats[i]
  v7 <- mapply(function(t,j) nm(paste0(t,'_D7'))[j],tax,seq_len(nrow(g))); v21 <- mapply(function(t,j) nm(paste0(t,'_D21'))[j],tax,seq_len(nrow(g)))
  data.frame(ID=g$ID,COL=as.character(g$COL),cat=cats[i],i=i,taxon=tax,d7=v7,d21=v21,fc=ifelse(!is.na(v7)&!is.na(v21)&v7>0&v21>0,log2(v21/v7),NA_real_))}))
 write_out(lf,'log2FC_D21_vs_D7_FF_input'); if(any(is.na(lf$fc))) record('log2FC','Mice with a zero/missing D7 or D21 abundance are excluded from log2FC: n=',sum(is.na(lf$fc)))
 lf <- lf %>% filter(!is.na(fc))
 st <- bind_rows(lapply(seq_along(cats),function(i){a<-lf$fc[lf$i==i&lf$COL=='14SM+MT'];b<-lf$fc[lf$i==i&lf$COL=='14SM+BC2']
  ok <- length(a)>=2&&length(b)>=2
  data.frame(cat=cats[i],i=i,n_MT=length(a),n_BC2=length(b),mean_MT=mean(a),sd_MT=sd(a),mean_BC2=mean(b),sd_BC2=sd(b),
   p_welch=if(ok) t.test(a,b)$p.value else NA_real_,p_wilcox=if(ok) suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value) else NA_real_)}))
 st$p_BH <- p.adjust(st$p_welch,'BH'); st$p_show <- if(PLOT_P=='raw') st$p_welch else st$p_BH; write_out(st,'log2FC_D21_vs_D7_FF_stats')
 pd <- lf %>% mutate(xp=(i-1)*3+(COL=='14SM+BC2'),DIET='FF') %>% as.data.frame()
 sm <- pd %>% group_by(i,COL,xp) %>% summarise(m=mean(fc),s=sd(fc),.groups='drop')
 ylo <- floor(min(c(pd$fc,sm$m-sm$s),na.rm=TRUE)); yhi <- ceiling(max(c(pd$fc,sm$m+sm$s),na.rm=TRUE)); Rr <- yhi-ylo
 pd$xj <- dodge_x(pd$xp,pd$fc,.05*Rr)
 br <- st %>% filter(!is.na(p_show),p_show<.05) %>% rowwise() %>% mutate(x1=(i-1)*3,x2=(i-1)*3+1,y=max(pd$fc[pd$i==i],sm$m[sm$i==i]+sm$s[sm$i==i],na.rm=TRUE)+.07*Rr,txt=ifelse(p_show<1e-4,'<0.0001',sprintf('%.4f',p_show))) %>% ungroup()
 ytop <- if(nrow(br)) max(br$y)+.15*Rr else yhi+.1*Rr; Ra <- ytop-ylo
 seg <- bind_rows(br %>% transmute(x=x1,xend=x2,y,yend=y),br %>% transmute(x=x1,xend=x1,y=y-.05*Rr,yend=y),br %>% transmute(x=x2,xend=x2,y=y-.05*Rr,yend=y))
 p <- ggplot(pd,aes(xp,fc))+geom_col(data=sm,aes(xp,m),fill='grey85',width=.85,inherit.aes=FALSE)+
  geom_errorbar(data=sm,aes(x=xp,ymin=m-s,ymax=m+s),width=.3,linewidth=.4,inherit.aes=FALSE)+geom_hline(yintercept=0,linewidth=.4)+
  point_layers(transform(pd,Y=fc),y='fc',size=2.4)+
  geom_segment(data=seg,aes(x=x,xend=xend,y=y,yend=yend),inherit.aes=FALSE,linewidth=.3)+geom_text(data=br,aes(x=(x1+x2)/2,y=y,label=txt),inherit.aes=FALSE,vjust=-.35,size=2.5)+
  scale_x_continuous(breaks=(seq_along(cats)-1)*3+.5,labels=cats,limits=c(-.8,(length(cats)-1)*3+1.8),expand=expansion(0))+
  scale_y_continuous(breaks=seq(ylo,yhi,by=if(Rr>8) 4 else 2),expand=expansion(0))+coord_cartesian(ylim=c(ylo-.07*Ra,ytop),clip='off',expand=FALSE)+
  labs(x=NULL,y='Log2FC (% d18–21 / d7)')+theme_classic(base_size=8)+
  theme(legend.position='none',panel.widths=grid::unit(PANEL_W5,'cm'),panel.heights=grid::unit(PANEL_H,'cm'),plot.margin=margin(8,8,60,5))
 xe <- (length(cats)-1)*3+1
 p <- p+annotate('segment',x=-.35,xend=1.35,y=ylo-.30*Ra,yend=ylo-.30*Ra,linewidth=1.1)+annotate('text',x=.5,y=ylo-.35*Ra,label='Biomarker',vjust=1,size=2.8)+
  annotate('segment',x=2.65,xend=xe+.35,y=ylo-.30*Ra,yend=ylo-.30*Ra,linewidth=1.1)+annotate('text',x=(2.65+xe+.35)/2,y=ylo-.35*Ra,label='Mucin degrader',vjust=1,size=2.8)+
  annotate('point',x=2.2,y=ylo-.58*Ra,shape=21,fill=DIET_COL['FF'],size=2.4)+annotate('text',x=2.5,y=ylo-.58*Ra,label='MT FF',hjust=0,size=2.8)+
  annotate('point',x=5.2,y=ylo-.58*Ra,shape=22,fill=DIET_COL['FF'],size=2.4)+annotate('text',x=5.5,y=ylo-.58*Ra,label='BC2 FF',hjust=0,size=2.8)
 ggsave(file.path(output_dir,'panel_log2FC_mucin_degraders_FF.pdf'),p,width=PANEL_W5+3,height=PANEL_H+4.5,units='cm')
})
# Contributor/taxon colours (hex codes supplied by the author); names follow the species labels in the S22 contributor column.
# 'BC2' (the species added in the 14SM+BC2 community) has no assigned colour yet: dark grey as in the stream plots - edit here.
CONTRIB_PAL <- c('unclassified'='#606161','Mediterraneibacter torques'='#722d8d','Akkermansia muciniphila'='#8e1227','Collinsella aerofaciens'='#F7A213','Desulfovibrio piger'='#644998',
 'Escherichia coli'='#6DB52B','Faecalibacterium prausnitzii'='#BEB9DD','Roseburia intestinalis'='#3CBBED','Marvinbryantia formatexigens'='#946314','Clostridium symbiosum'='#E51E1D',
 'Eubacterium rectale'='#306CB4','Barnesiella intestinihominis'='#010103','Bacteroides caccae'='#C44291','Bacteroides uniformis'='#9DA3A6','Bacteroides ovatus'='#FED700','Bacteroides thetaiotaomicron'='#00652C',
 'BC2'='#606161')
# 3e. Cecal metatranscriptome CAZy families (Table S22, 14SM+MT, FF vs FR): MaAsLin3 on the TOTAL rows only
# (TSS normalisation, LOG transform, ~DIET with FR as reference, so a positive coefficient = higher in FF), then a bar plot of
# the log2 FF/FR of each family split by predicted bacterial contributor.
# Layout: rows 3/4/5 = colonization/diet/sample ID (cols C onward); col A = CAZy id, col B = "TOTAL" or the contributor.
# Install once: remotes::install_github('biobakery/maaslin3')
MAASLIN_Q <- 0.1 # families with MaAsLin3 abundance q < MAASLIN_Q are plotted (set 1 to plot every family with an abundance coefficient)
safe('cazy_maaslin3',{
 if(!requireNamespace('maaslin3',quietly=TRUE)) stop("Package 'maaslin3' not installed: remotes::install_github('biobakery/maaslin3')")
 colA <- read_excel(workbook_file,sheet='Table S22',range=cell_limits(c(1,1),c(30000,1)),col_names=FALSE,col_types='text',.name_repair='minimal')[[1]]
 last <- max(which(!is.na(colA)))
 s22 <- read_excel(workbook_file,sheet='Table S22',range=cell_limits(c(1,1),c(last,60)),col_names=FALSE,col_types='text',.name_repair='minimal')
 sc <- 3:ncol(s22); sc <- sc[!is.na(unlist(s22[5,sc]))]
 meta <- data.frame(row.names=paste0('S',trimws(unlist(s22[5,sc]))),COL=gsub('\\s+','',toupper(unlist(s22[3,sc]))),DIET=factor(toupper(trimws(unlist(s22[4,sc]))),levels=c('FR','FF')))
 if(anyNA(meta$DIET)||nlevels(droplevels(meta$DIET))<2) stop('Could not read FR/FF from row 4 of Table S22')
 body <- s22[6:last,]; fam <- trimws(body[[1]]); who <- trimws(body[[2]])
 for(i in seq_along(fam)) if((is.na(fam[i])||!nzchar(fam[i]))&&i>1) fam[i] <- fam[i-1] # fill down if the CAZy id is blank on contributor rows
 vals <- suppressWarnings(matrix(as.numeric(unlist(body[,sc])),nrow=nrow(body),dimnames=list(NULL,rownames(meta))))
 keep <- !is.na(fam)&!is.na(who); fam <- fam[keep]; who <- who[keep]; vals <- vals[keep,,drop=FALSE]; vals[is.na(vals)] <- 0
 isT <- toupper(who)=='TOTAL'; if(sum(isT)<5) stop('Found only ',sum(isT),' TOTAL rows in Table S22')
 tot <- vals[isT,,drop=FALSE]; rownames(tot) <- fam[isT]; if(anyDuplicated(rownames(tot))) stop('Duplicate TOTAL rows for: ',paste(rownames(tot)[duplicated(rownames(tot))],collapse=', '))
 tot_all <- tot # unfiltered: every TOTAL row is used for the log2FC plot
 tot <- tot[rowSums(tot)>0,,drop=FALSE] # all-zero features removed for the MaAsLin3 fit only
 write_out(data.frame(CAZy=rownames(tot),tot,check.names=FALSE),'S22_CAZy_total_CoPM_input')
 # MaAsLin3: samples x features, TSS over the supplied TOTAL features, LOG transform, FR = reference
 fmap <- data.frame(CAZy=rownames(tot),feature=make.names(rownames(tot),unique=TRUE),stringsAsFactors=FALSE)
 feat <- as.data.frame(t(tot)); colnames(feat) <- fmap$feature
 outm <- file.path(output_dir,'maaslin3_S22_CAZy')
 # MaAsLin3 results are saved for reporting; a failure here does not stop the plot below
 # No abundance/prevalence filtering (min_abundance = min_prevalence = 0, all TOTAL rows supplied); families are selected by q < MAASLIN_Q only.
 feat <- as.data.frame(t(tot_all)); fmap <- data.frame(CAZy=rownames(tot_all),feature=make.names(rownames(tot_all),unique=TRUE),stringsAsFactors=FALSE); colnames(feat) <- fmap$feature
 maaslin3::maaslin3(input_data=feat,input_metadata=meta,output=outm,formula='~ DIET',normalization='TSS',transform='LOG',reference='DIET,FR',
  min_abundance=0,min_prevalence=0,evaluate_only='abundance',plot_summary_plot=FALSE,plot_associations=FALSE,cores=1)
 res <- read.delim(file.path(outm,'all_results.tsv'),stringsAsFactors=FALSE); write_out(res,'S22_CAZy_maaslin3_all_results')
 need <- c('feature','metadata','value','model'); if(!all(need%in%names(res))) stop('Unexpected MaAsLin3 output columns: ',paste(names(res),collapse=', '))
 qcol <- intersect(c('qval_individual','qval'),names(res))[1]
 qtab <- res %>% filter(metadata=='DIET',value=='FF',model=='abundance') %>% left_join(fmap,by='feature') %>% transmute(CAZy,q=.data[[qcol]])
 # Plot: no filtering - every CAZy family (TOTAL row). log2FC = log2((mean CoPM FF + 1)/(mean CoPM FR + 1)) (pseudocount +1 on the group means);
 # the bar is split by contributor share of the FF-FR difference in mean CoPM.
 ff <- meta$DIET=='FF'; mf <- function(m) rowMeans(m[,ff,drop=FALSE]); mr <- function(m) rowMeans(m[,!ff,drop=FALSE])
 ab <- data.frame(CAZy=rownames(tot_all),mean_FR=mr(tot_all),mean_FF=mf(tot_all),stringsAsFactors=FALSE) %>% mutate(coef=log2((mean_FF+1)/(mean_FR+1)))
 ab <- left_join(ab,qtab,by='CAZy'); write_out(ab,'S22_CAZy_log2FC_pseudocount1')
 contrib <- bind_rows(lapply(unique(fam),function(f){k <- which(fam==f&!isT); if(!length(k)) return(NULL)
  data.frame(CAZy=f,who=who[k],delta=mf(vals[k,,drop=FALSE])-mr(vals[k,,drop=FALSE]),stringsAsFactors=FALSE)}))
 pl <- ab %>% filter(!is.na(q),q<MAASLIN_Q) %>% arrange(coef)
 if(!nrow(pl)) stop('No CAZy family with MaAsLin3 abundance q < ',MAASLIN_Q,' (see S22_CAZy_log2FC_pseudocount1.csv)')
 lab <- function(x) {l <- ifelse(grepl('^unclassified$',x,ignore.case=TRUE),'unclassified',gsub('_',' ',sub('^g__','',sub('^.*s__','',x))))
  l <- sub('^(Ruminococcus|Blautia) torques$','Mediterraneibacter torques',l); l <- sub('^(Agathobacter|Roseburia) rectal[ie]s$','Eubacterium rectale',l); l} # renamed taxa -> names used in the figures
 seg <- contrib %>% filter(CAZy%in%pl$CAZy) %>% group_by(CAZy) %>% mutate(sumd=sum(delta)) %>% ungroup() %>% left_join(pl %>% select(CAZy,coef),by='CAZy') %>%
  mutate(contributor=lab(who),h=ifelse(abs(sumd)>0,coef*delta/sumd,NA_real_)) %>% filter(!is.na(h))
 write_out(seg %>% select(CAZy,contributor=who,delta_relative_abundance=delta,segment_log2=h,total_coef=coef),'S22_CAZy_contributor_decomposition')
 seg$CAZy <- factor(seg$CAZy,levels=pl$CAZy)
 pal <- CONTRIB_PAL
 lv <- unique(seg$contributor); extra <- setdiff(lv,names(pal)); if(length(extra)) pal[extra] <- grDevices::hcl.colors(length(extra),'Dark 3')
 seg$contributor <- factor(seg$contributor,levels=intersect(names(pal),lv))
 p <- ggplot(seg,aes(CAZy,h,fill=contributor))+geom_col(width=.9,colour=NA)+geom_hline(yintercept=0,linewidth=.3)+
  scale_fill_manual(values=pal,name='Predicted bacterial contributor',breaks=levels(seg$contributor),
   labels=function(b) lapply(b,function(z) if(z%in%c('unclassified','BC2')) z else bquote(italic(.(z)))),guide=guide_legend(reverse=FALSE))+labs(x=NULL,y='Log2(FF/FR)',title='14SM+MT cecal metatranscriptome',
   caption=paste0('MaAsLin3 (TSS, LOG; FR reference; no abundance/prevalence filtering), families with abundance q < ',MAASLIN_Q,'; log2((mean CoPM FF + 1)/(mean CoPM FR + 1)), split by contributor share of the FF–FR difference in mean CoPM'))+
  theme_classic(base_size=8)+theme(axis.text.x=element_text(angle=90,vjust=.5,hjust=1,size=6),plot.title=element_text(hjust=.5),legend.key.size=grid::unit(.35,'cm'),plot.caption=element_text(size=5,hjust=0))
 ggsave(file.path(output_dir,'S22_CAZy_log2FC_by_contributor.pdf'),p,width=max(14,.45*nrow(pl)+7),height=9,units='cm')
})
# 3g. Fecal LCN-2 (pg/g feces) in 14SM+BC2 over time, FR vs FF: per-mouse lines (dashed), squares, log10 axis, LOD line.
# BDL/BSL -> LOD 78.1 pg/g. Wilcoxon rank-sum FR vs FF per timepoint; BH over post-baseline timepoints (D0 reported, not in family).
safe('fecal_LCN2_14SM_BC2',{
 d <- df %>% filter(COL=='14SM+BC2'); cn <- grep('^D[0-9]+_LCN2_pg\\.(mg|g)$',names(d),value=TRUE); dys <- as.integer(sub('^D([0-9]+)_.*','\\1',cn)); keep <- dys%in%c(0,18,24,49)
 cn <- cn[keep]; dys <- dys[keep]; if(!length(cn)) stop('No D0/D18/D24/D49 LCN2 columns found')
 lg <- bind_rows(lapply(seq_along(cn),function(i) data.frame(ID=d$ID,DIET=as.character(d$DIET),day=dys[i],Y=numb(d[[cn[i]]],cn[i],bsl=LCN2_LOD)))) %>% filter(!is.na(Y),Y>0)
 xs <- sort(unique(lg$day)); lg$xi <- match(lg$day,xs)
 st <- bind_rows(lapply(xs,function(x){a<-lg$Y[lg$day==x&lg$DIET=='FR'];b<-lg$Y[lg$day==x&lg$DIET=='FF']
  data.frame(day=x,n_FR=length(a),n_FF=length(b),median_FR=median(a),median_FF=median(b),p=if(length(a)>=2&&length(b)>=2) suppressWarnings(wilcox.test(a,b,exact=FALSE)$p.value) else NA_real_)}))
 k <- st$day>0&!is.na(st$p); st$p_BH <- NA_real_; st$p_BH[k] <- p.adjust(st$p[k],'BH'); st$p_show <- if(PLOT_P=='raw') ifelse(k,st$p,NA_real_) else st$p_BH
 write_out(st,'fecal_LCN2_14SM_BC2_stats'); write_out(lg,'fecal_LCN2_14SM_BC2_data')
 lg <- lg %>% mutate(ly=log10(Y)); ymax <- max(3,ceiling(max(lg$ly))+.2); ymin <- floor(min(c(lg$ly,log10(LCN2_LOD))))
 lg$xj <- lg$day+ifelse(lg$DIET=='FF',1,-1)*0.01*max(xs)
 br <- st %>% filter(!is.na(p_show)) %>% mutate(txt=ifelse(p_show<1e-4,'<0.0001',sprintf('%.3f',p_show)),y=ymax-.15)
 p <- ggplot(lg,aes(xj,ly,group=interaction(ID,DIET),colour=DIET,fill=DIET))+geom_line(linetype='dashed',linewidth=.4)+geom_point(shape=22,size=1.8,colour='black',stroke=.3)+
  geom_hline(yintercept=log10(LCN2_LOD),linetype='dotted')+annotate('text',x=-Inf,y=log10(LCN2_LOD),label='LOD',hjust=-.1,vjust=-.5,size=2.5)+
  {if(nrow(br)) geom_text(data=br,aes(x=day,y=y,label=paste0('p=',txt)),inherit.aes=FALSE,size=2.3)}+
  scale_colour_manual(values=DIET_COL,guide='none')+scale_fill_manual(values=DIET_COL,breaks=c('FR','FF'),labels=c(FR=paste0('FR (n = ',n_distinct(lg$ID[lg$DIET=='FR']),')'),FF=paste0('FF (n = ',n_distinct(lg$ID[lg$DIET=='FF']),')')),guide=guide_legend(override.aes=list(shape=22,size=2.5,colour='black')))+
  scale_x_continuous(breaks=xs,limits=c(min(xs)-3,max(xs)+3),expand=expansion(0))+
  scale_y_continuous(breaks=ymin:ceiling(ymax),labels=function(b) sapply(b,function(z) if(is.na(z)) '' else paste0("10^",round(z))),limits=c(ymin,ymax),expand=expansion(0))+coord_cartesian(clip='off')+
  labs(x='Days after diet switch',y='Fecal LCN-2\n(pg/g feces)',title='14SM+BC2',fill=NULL)+theme_classic(base_size=8)+
  theme(plot.title=element_text(hjust=.5),legend.position='bottom',panel.widths=grid::unit(PANEL_W5,'cm'),panel.heights=grid::unit(PANEL_H,'cm'))
 ggsave(file.path(output_dir,'panel_fecal_LCN2_14SM_BC2.pdf'),p,width=PANEL_W5+3,height=PANEL_H+3.5,units='cm')
})
# 3h. Correlation plots (Pearson r, two-sided p; per colonization, regression line per group; circles = 14SM+MT, squares = 14SM+BC2;
# fill = diet). (1) C. aerofaciens vs M. torques in the cecum of 14SM+MT mice (CORR_CA_MT_COLS: change to c('CA_D21','MT_D21') for
# the 18-21 fecal sample); (2) weight loss (% BWmax, at the last visit as in the D18-21 plot) vs cecal histology score;
# (3) log10 cecal LCN-2 (BDL -> LOD) vs cecal histology score.
CORR_CA_MT_COLS <- c('CA_CEC','RT_CEC') # c(y = C. aerofaciens, x = M. torques)
corr_plot <- function(dat,xlab,ylab,tag,w=5.5,h=4.5,xbreaks=waiver(),ybreaks=waiver()) {
 dat <- dat %>% filter(is.finite(x),is.finite(y)); cols <- intersect(c('14SM+MT','14SM+BC2'),unique(dat$COL)); dat$COL <- factor(dat$COL,levels=cols)
 st <- bind_rows(lapply(cols,function(cn){z <- dat %>% filter(COL==cn); if(nrow(z)<3) return(NULL); ct <- cor.test(z$x,z$y)
  data.frame(COL=cn,n=nrow(z),r=unname(ct$estimate),p=ct$p.value)})); write_out(st,paste0('corr_',tag,'_stats')); write_out(dat,paste0('corr_',tag,'_data'))
 st <- st %>% mutate(lab=sprintf('%s\nPearson r = %.4f\np = %.4f',if(length(cols)>1) as.character(COL) else '',r,p),lab=sub('^\n','',lab),yy=Inf,xx=-Inf,vj=1+(seq_len(n())-1)*3.4) # vjust > 1 moves each further group's text block down inside the panel
 p <- ggplot(dat,aes(x,y,shape=COL,fill=DIET,linetype=COL))+geom_smooth(aes(group=COL),method='lm',formula=y~x,se=FALSE,colour='grey30',linewidth=.4)+
  geom_point(size=2.2,colour='black',stroke=.3)+
  scale_shape_manual(values=c('14SM+MT'=21,'14SM+BC2'=22),drop=TRUE)+scale_linetype_manual(values=c('14SM+MT'='solid','14SM+BC2'='dashed'),guide='none')+
  scale_fill_manual(values=DIET_COL,breaks=c('FR','FF'),labels=c('Fiber-rich','Fiber-free'),guide=guide_legend(override.aes=list(shape=21,size=2.5)))+
  scale_x_continuous(breaks=xbreaks)+scale_y_continuous(breaks=ybreaks)+
  geom_text(data=st,aes(x=xx,y=yy,label=lab,vjust=vj),hjust=-.05,inherit.aes=FALSE,size=2.3,lineheight=.9)+
  labs(x=xlab,y=ylab,shape=NULL,fill=NULL)+theme_classic(base_size=8)+theme(legend.position='right',panel.widths=grid::unit(w,'cm'),panel.heights=grid::unit(h,'cm'))
 # keep the stat text of each colonization from overlapping: stack by group via nudge in y
 ggsave(file.path(output_dir,paste0('corr_',tag,'.pdf')),p,width=w+4,height=h+1.8,units='cm')
}
safe('corr_CA_vs_MT',{
 d <- df %>% filter(COL=='14SM+MT'); if(!all(CORR_CA_MT_COLS%in%names(d))) stop('Missing columns: ',paste(setdiff(CORR_CA_MT_COLS,names(d)),collapse=', '))
 corr_plot(data.frame(ID=d$ID,COL=as.character(d$COL),DIET=as.character(d$DIET),x=num(d[[CORR_CA_MT_COLS[2]]],CORR_CA_MT_COLS[2]),y=num(d[[CORR_CA_MT_COLS[1]]],CORR_CA_MT_COLS[1])),
  expression('Cecal'~italic('M. torques')~'(%)'),expression('Cecal'~italic('C. aerofaciens')~'(%)'),'CA_vs_MT',w=5)
})
# Same plot for fecal samples (14SM+MT): D7, D14 and D21 (= the 18-21 sampling); files corr_CA_vs_MT_fecal_D<day>.pdf
for(fd in c(7,14,21)) local({
 cc <- c(paste0('CA_D',fd),paste0('MT_D',fd)); tg <- paste0('CA_vs_MT_fecal_D',fd); dl <- if(fd==21) '18–21' else as.character(fd)
 safe(paste0('corr_',tg),{
  d <- df %>% filter(COL=='14SM+MT'); if(!all(cc%in%names(d))) stop('Missing columns: ',paste(setdiff(cc,names(d)),collapse=', '))
  corr_plot(data.frame(ID=d$ID,COL=as.character(d$COL),DIET=as.character(d$DIET),x=num(d[[cc[2]]],cc[2]),y=num(d[[cc[1]]],cc[1])),
   bquote('Fecal'~italic('M. torques')~'(%), D'*.(dl)),bquote('Fecal'~italic('C. aerofaciens')~'(%), D'*.(dl)),tg,w=5)
 })
})
safe('corr_wtloss_vs_histology',{
 hs <- df %>% transmute(ID,COL=as.character(COL),H=num(`Cecal histology score`,'Cecal histology score'))
 # EE weight loss: 14SM+MT = D18-21 value (as in the D18-21 plot); 14SM+BC2 = experimental end, i.e. the last weight visit (D49;
 # earlier only for mice lost to HEP) relative to the running maximum from D0 up to that day.
 ee <- data.frame(ID=df_all$ID,COL=as.character(df_all$COL),DIET=as.character(df_all$DIET),eday=NA_integer_,loss=NA_real_)
 for(i in seq_len(nrow(ee))) {w <- Wall[i,]; ok <- which(!is.na(w)&wdays>=0); if(!length(ok)) next; ed <- max(wdays[ok]); ee$eday[i] <- ed; ee$loss[i] <- 100*(1-w[as.character(ed)]/max(w[wdays>=0&wdays<=ed],na.rm=TRUE))}
 ee <- ee %>% left_join(ld %>% select(ID,loss_1821=loss),by='ID') %>% mutate(loss=ifelse(COL=='14SM+MT',loss_1821,loss)) %>% filter(COL%in%c('14SM+MT','14SM+BC2'),!is.na(loss))
 write_out(ee,'weight_loss_EE_for_correlation'); message('EE weight-loss day (14SM+BC2): ',paste(names(table(ee$eday[ee$COL=='14SM+BC2'])),table(ee$eday[ee$COL=='14SM+BC2']),sep=' x',collapse='; '))
 z <- ee %>% left_join(hs %>% select(ID,H),by='ID') %>% transmute(ID,COL,DIET,x=H,y=loss)
 corr_plot(z,'Cecal colitis score','% Weight loss at EE','wtloss_vs_histology',xbreaks=0:8)
})
safe('corr_LCN2_vs_histology',{
 z <- df %>% filter(COL%in%c('14SM+MT','14SM+BC2')) %>% transmute(ID,COL=as.character(COL),DIET=as.character(DIET),x=num(`Cecal histology score`,'Cecal histology score'),
  y=log10(numb(Cecal_LCN2_pg.g,'Cecal_LCN2_pg.g',LCN2_LOD)))
 corr_plot(z,'Cecal colitis score',expression(Log[10]~'LCN2 [pg/g cecal contents]'),'LCN2_vs_histology',xbreaks=0:8)
})
# 3f. Stream plots: mean community composition (relative abundance, %) of 14SM+MT and 14SM+BC2 mice over time (fecal) and in
# the cecum, FR and FF. Means per taxon per day (>=3 mice with data) are rescaled to sum to 100. Codes -> species: confirm
# (AR = Agathobacter/Eubacterium rectale, ER_CEC; MT = M. torques, RT_CEC at the cecum; BC2 = species added in 14SM+BC2).
SP_CODE <- c(CS='Clostridium symbiosum',FP='Faecalibacterium prausnitzii',RI='Roseburia intestinalis',BU='Bacteroides uniformis',MF='Marvinbryantia formatexigens',EC='Escherichia coli',
 AR='Eubacterium rectale',BO='Bacteroides ovatus',CA='Collinsella aerofaciens',DP='Desulfovibrio piger',AM='Akkermansia muciniphila',BC='Bacteroides caccae',BT='Bacteroides thetaiotaomicron',
 BI='Barnesiella intestinihominis',MT='Mediterraneibacter torques',BC2='BC2')
STACK_ORDER <- c('BT','BO','BU','BC','BI','AR','CS','FP','RI','EC','MF','CA','DP','MT','BC2','AM') # bottom -> top
safe('streamplots',{
 cec_col <- function(code) if(code=='AR') 'ER_CEC' else if(code=='MT') 'RT_CEC' else paste0(code,'_CEC')
 getm <- function(d,col) if(col%in%names(d)) suppressWarnings(as.numeric(d[[col]])) else rep(NA_real_,nrow(d))
 days_by <- list('14SM+MT'=c(-7,0,7,14,21),'14SM+BC2'=c(-7,0,7,14,21,28,35,42,49))
 mk <- function(cn,dt) {
  d <- df %>% filter(COL==cn,DIET==dt); n <- nrow(d); rows <- list()
  # Day -7 = the gavage mix (inoculum) of that community (rows 'GAVAGE MIX_MT' / 'GAVAGE MIX_BC2'), identical for both diets
  gpat <- paste0('GAVAGE\\s*MIX\\s*_?\\s*',if(cn=='14SM+MT') 'MT' else 'BC2','\\s*$')
  gv <- gavage[grepl(gpat,toupper(trimws(as.character(gavage$ID))))|grepl(gpat,toupper(trimws(as.character(gavage$Colonization)))),,drop=FALSE]
  if(!nrow(gv)) record('streamplots',paste0('No gavage-mix row matching ',gpat,' found for ',cn,'; day -7 falls back to mouse data'))
  for(dy in days_by[[cn]]) {src <- if(dy==-7&&nrow(gv)) gv else d
   m <- sapply(names(SP_CODE),function(k) getm(src,paste0(k,'_D',dy))); if(is.null(dim(m))) m <- matrix(m,nrow=1)
   if(sum(rowSums(!is.na(m))>0)<(if(identical(src,gv)) 1 else 3)) next; mu <- colMeans(m,na.rm=TRUE); mu[is.nan(mu)] <- 0
   rows[[length(rows)+1]] <- data.frame(x=dy,code=names(SP_CODE),val=100*mu/sum(mu),type='fecal')}
  m <- sapply(names(SP_CODE),function(k) getm(d,cec_col(k))); if(is.null(dim(m))) m <- matrix(m,nrow=1)
  if(sum(rowSums(!is.na(m))>0)>=3) {mu <- colMeans(m,na.rm=TRUE); mu[is.nan(mu)] <- 0; rows[[length(rows)+1]] <- data.frame(x=max(days_by[[cn]])+8,code=names(SP_CODE),val=100*mu/sum(mu),type='cecal')}
  if(!length(rows)) return(NULL); bind_rows(rows) %>% mutate(COL=cn,DIET=dt,n=n)
 }
 dat <- bind_rows(lapply(list(c('14SM+MT','FR'),c('14SM+MT','FF'),c('14SM+BC2','FR'),c('14SM+BC2','FF')),function(z) mk(z[1],z[2])))
 write_out(dat %>% mutate(species=SP_CODE[code]),'streamplot_mean_composition')
 sp_lv <- rev(SP_CODE[STACK_ORDER]); dat$taxon <- factor(SP_CODE[dat$code],levels=sp_lv)
 one <- function(cn,dt) {
  z <- dat %>% filter(COL==cn,DIET==dt); if(!nrow(z)) return(NULL); fz <- z %>% filter(type=='fecal'); cz <- z %>% filter(type=='cecal'); n <- z$n[1]
  xc <- max(days_by[[cn]])+8; dayz <- sort(unique(fz$x))
  p <- ggplot()+geom_area(data=fz,aes(x,val,fill=taxon),colour=NA)+
   geom_vline(xintercept=dayz,linetype='dotted',linewidth=.4)+
   {if(nrow(cz)) geom_col(data=cz,aes(xc,val,fill=taxon),width=6,colour=NA)}+
   scale_fill_manual(values=CONTRIB_PAL[names(CONTRIB_PAL)%in%sp_lv|TRUE][SP_CODE[STACK_ORDER]]%>%setNames(SP_CODE[STACK_ORDER]),breaks=SP_CODE[rev(STACK_ORDER)],name=NULL,drop=FALSE)+
   scale_x_continuous(breaks=days_by[[cn]],limits=c(min(days_by[[cn]]),xc+3.5),expand=expansion(0))+
   scale_y_continuous(limits=c(0,100),expand=expansion(0),breaks=seq(0,100,20))+coord_cartesian(clip='off')+
   annotate('text',x=mean(range(dayz)),y=101,label='Fecal',vjust=0,size=2.8)+{if(nrow(cz)) annotate('text',x=xc,y=101,label='Cecal',vjust=0,size=2.8)}+
   labs(x='Days after diet switch',y='Relative abundance (%)',title=paste0(if(dt=='FR') 'Fiber-rich ' else 'Fiber-free ',cn,' (n=',n,')'))+
   theme_classic(base_size=8)+theme(plot.title=element_text(hjust=.5,colour=DIET_COL[dt],face='bold'),legend.key.size=grid::unit(.3,'cm'),plot.margin=margin(12,6,4,4))
  p
 }
 pl <- list(one('14SM+MT','FR'),one('14SM+MT','FF'),one('14SM+BC2','FR'),one('14SM+BC2','FF')); pl <- Filter(Negate(is.null),pl)
 for(i in seq_along(pl)) ggsave(file.path(output_dir,paste0('streamplot_',c('MT_FR','MT_FF','BC2_FR','BC2_FF')[i],'.pdf')),pl[[i]]+theme(legend.position='none'),width=9,height=6,units='cm')
 if(requireNamespace('patchwork',quietly=TRUE)) ggsave(file.path(output_dir,'streamplot_14SM_groups.pdf'),patchwork::wrap_plots(pl,ncol=2,guides='collect')&theme(legend.position='right'),width=22,height=14,units='cm')
 else record('streamplots',"Package 'patchwork' not installed: only the four separate stream plots were saved")
})
# 4. Microbiota: preserve structural absences vs missing. Do not replace NA by zero.
# AR vs ER and MT vs RT cecal names need confirmation, not silent renaming.
taxa_cols<-grep('^[A-Z][A-Z0-9]+_(D-?[0-9]+|CEC)$',names(df),value=TRUE)
micro<-df %>% select(ID,COL,DIET,SEX,all_of(taxa_cols)) %>% pivot_longer(all_of(taxa_cols),names_to=c('TAXON','VISIT'),names_pattern='^(.+)_(D-?[0-9]+|CEC)$',values_to='raw') %>% mutate(Y=num(raw,'microbiota'),DAY=as.integer(sub('^D','',ifelse(VISIT=='CEC',NA,VISIT))))
write_out(micro,'microbiota_long')
write_out(micro %>% group_by(TAXON,VISIT,COL,DIET) %>% summarise(n_rows=n(),n_measured=sum(!is.na(Y)),n_positive=sum(Y>0,na.rm=TRUE),.groups='drop'),'microbiota_coverage')
record('microbiota','Verify AR/ER and MT/RT terminal labels; MT columns D28-D49 absent in supplied schema; no imputation')
format_micro <- function(a) {
 lo<-intersect(c('lower.CL','asymp.LCL'),names(a))[1];hi<-intersect(c('upper.CL','asymp.UCL'),names(a))[1]
 a$effect<-a$estimate;a$CI_low<-a[[lo]];a$CI_high<-a[[hi]]
 a$scale<-if(MICROBIOTA_SCALE=='absolute')'ratio' else 'percentage_point_difference'
 if(MICROBIOTA_SCALE=='absolute'){a$effect<-exp(a$effect);a$CI_low<-exp(a$CI_low);a$CI_high<-exp(a$CI_high)}
 if('DAY'%in%names(a))a$day<-as.numeric(as.character(a$DAY))
 a
}
if(MICROBIOTA_SCALE!='unknown') {
 if(!MICROBIOTA_SCALE%in%c('relative','percent','absolute'))stop('Invalid MICROBIOTA_SCALE')

 for(tax in unique(micro$TAXON)) {
  # Compare species within groups where it was intentionally introduced, not structural zeros.
  d<-micro %>% filter(TAXON==tax,VISIT!='CEC',DAY%in%c(0,7,14,21,28,35,42,49))
  # Full four-colonization model is only sensible for taxa measured in all arms.
  # For focal taxa, fit a separate community-by-diet model within the matching species.
  if(tax%in%c('MT','BC2')) safe(tax,{
   z<-d %>% filter(grepl(paste0(tax,'$'),COL),!is.na(Y),DAY>0) %>% mutate(COMMUNITY=factor(ifelse(grepl('14SM',COL),'14SM','Mono')),DAY=factor(DAY))
   if(MICROBIOTA_SCALE=='absolute'){if(any(z$Y<=0)) stop('Zero/BDL needs explicit model');z$Y<-log(z$Y)}
   if(MICROBIOTA_SCALE=='relative') z$Y<-100*z$Y
   f<-lmer(Y~COMMUNITY*DIET*DAY+SEX+(1|ID),data=z)
   e<-emmeans(f,~COMMUNITY*DIET|DAY);a<-as.data.frame(summary(pairs(e,adjust='none'),infer=TRUE));a$endpoint<-tax;a$family<-'microbiota_focal';collect(format_micro(a))
  })
  else if(tax%in%c('CS','FP','RI','BU','MF','EC','AR','BO','CA','DP','AM','BC','BT','BI')) safe(tax,{
   z<-d %>% filter(grepl('14SM',COL),!is.na(Y),DAY>0) %>% mutate(SPECIES=factor(ifelse(grepl('MT$',COL),'MT','BC2')),DAY=factor(DAY))
   if(MICROBIOTA_SCALE=='absolute'){if(any(z$Y<=0)) stop('Zero/BDL needs explicit model');z$Y<-log(z$Y)}
   if(MICROBIOTA_SCALE=='relative') z$Y<-100*z$Y
   f<-lmer(Y~SPECIES*DIET*DAY+SEX+(1|ID),data=z)
   e<-emmeans(f,~SPECIES*DIET|DAY);a<-as.data.frame(summary(pairs(e,adjust='none'),infer=TRUE));a$endpoint<-tax;a$family<-'microbiota_background';collect(format_micro(a))
  })
 }
 # Cross-sectional Bray-Curtis only: one row/mouse/day; 14SM groups, shared 14 taxa.
 shared<-c('CS','FP','RI','BU','MF','EC','AR','BO','CA','DP','AM','BC','BT','BI')
 for(day in c(0,7,14,21,28,35,42,49)) safe(paste0('PERMANOVA_D',day),{
  z<-micro %>% filter(DAY==day,TAXON%in%shared,grepl('14SM',COL)) %>% select(ID,COL,DIET,SEX,TAXON,Y) %>% pivot_wider(names_from=TAXON,values_from=Y) %>% drop_na(all_of(shared),SEX)
  m<-as.matrix(z[,shared]);keep<-rowSums(m)>0;z<-z[keep,];m<-m[keep,,drop=FALSE];m<-m/rowSums(m)
  dst<-vegdist(m,method='bray');a<-adonis2(dst~COL*DIET+SEX,data=z,permutations=999,by='margin');write_out(as.data.frame(a)%>%tibble::rownames_to_column('term'),paste0('PERMANOVA_D',day))
  bd<-betadisper(dst,interaction(z$COL,z$DIET,drop=TRUE));write_out(as.data.frame(permutest(bd,permutations=999)$tab)%>%tibble::rownames_to_column('term'),paste0('dispersion_D',day))
  pc<-cmdscale(dst,k=2,add=TRUE);pdat<-cbind(z[,c('ID','COL','DIET')],as.data.frame(pc$points));names(pdat)[4:5]<-c('PCo1','PCo2');write_out(pdat,paste0('PCoA_D',day))
 })
} else record('microbiota','Inferential analysis skipped until MICROBIOTA_SCALE is specified')
# Terminal microbiota: compare only colonizations carrying the respective taxon.
if(MICROBIOTA_SCALE!='unknown') for(tax in unique(micro$TAXON[micro$VISIT=='CEC'])) safe(paste0('CEC_',tax),{
 if(tax%in%c('ER','RT')) stop('Unverified terminal taxon label; resolve before modelling')
 z<-micro %>% filter(VISIT=='CEC',TAXON==tax,!is.na(Y))
 if(tax%in%c('MT','BC2')) {
  z<-z %>% filter(grepl(paste0(tax,'$'),COL)) %>% mutate(BG=factor(ifelse(grepl('14SM',COL),'14SM','Mono')))
 } else {
  z<-z %>% filter(grepl('14SM',COL)) %>% mutate(BG=factor(ifelse(grepl('MT$',COL),'MT','BC2')))
 }
 if(MICROBIOTA_SCALE=='absolute'){if(any(z$Y<=0))stop('Zero/BDL requires explicit handling');z$Y<-log(z$Y)}
 if(MICROBIOTA_SCALE=='relative') z$Y<-100*z$Y
 f<-lm(Y~BG*DIET+SEX,data=z)
 a<-as.data.frame(summary(pairs(emmeans(f,~BG*DIET),adjust='none'),infer=TRUE));a$endpoint<-paste0(tax,'_CEC');a$family<-'microbiota_terminal';collect(format_micro(a))
})
# 5. Export contrasts and BH within explicitly defined families. CIs pointwise.
if(length(results)) {
 # p_BH: all 12 prespecified contrasts per family (original). p_BH_planned: only FR-vs-FF within colonization and
# colonization pairs among FF (FR-FR pairs are exploratory; NA here).
 a<-bind_rows(results) %>% mutate(planned=grepl('FR - FF',contrast,fixed=TRUE)|grepl('^FF: ',contrast)) %>% group_by(family) %>%
  mutate(p_BH=p.adjust(p.value,'BH'),p_BH_planned=ifelse(planned,NA_real_,NA_real_)) %>% ungroup()
 a$p_BH_planned[a$planned] <- ave(a$p.value[a$planned],a$family[a$planned],FUN=function(p) p.adjust(p,'BH'))
 write_out(a,'all_contrasts_BH')
}
if(length(omnibus)) write_out(bind_rows(omnibus),'omnibus_tests_unadjusted')
if(length(descriptives)) write_out(bind_rows(descriptives),'terminal_descriptives')
if(length(issues)) write_out(bind_rows(issues),'analysis_warnings')
writeLines(capture.output(sessionInfo()),file.path(output_dir,'sessionInfo.txt'))
