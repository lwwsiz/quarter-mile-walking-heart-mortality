# YAN-DM-WALK-HEART-20261204-01: authorised stages 2 and 3.
# No respondent-level predictions or input rows are written by this script.
options(warn=1, survey.lonely.psu="adjust")
# The host inherits Linux-style C.UTF-8, unsupported by Windows R. Set the UCRT
# UTF-8 locale before handling project paths and pass it on to PSOCK workers.
if(.Platform$OS.type=="windows") {
  Sys.setenv(LC_ALL=".UTF-8",LC_CTYPE=".UTF-8")
  if(is.na(suppressWarnings(Sys.setlocale("LC_ALL",".UTF-8"))))stop("Windows UTF-8 locale unavailable")
}
suppressPackageStartupMessages({library(survey); library(jsonlite); library(digest)})
Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

specification <- function() list(
  work_id="YAN-DM-WALK-HEART-20261204-01", version="2026-12-04-pre-effect-1",
  fixed_before_effects=TRUE, outcome="Five-year heart-disease death; known competing death=0; known alive at five years=0; unknown cause excluded",
  common_population="Age >=60; physician-diagnosed diabetes; valid both questions, all M0 covariates, eligible and determinable 5-year outcome",
  age=list(topcode="min(public age,80)", type="natural cubic spline", knots=c(65,75), boundary=c(60,80)),
  bmi=list(source="interview-reported", type="natural cubic spline", knots=c(25,30), boundary=c(18.5,40)),
  factors=list(sex=list(levels=c(1,2),reference=1),smoke=list(levels=c(0,1,2),reference=0),
               health=list(levels=1:5,reference=1)),
  binary_fields=c("disease","stroke","hypertension","insulin","stairs","walk"),
  duration="excluded: high-age public topcoding prevents comparable duration from age at diagnosis in both surveys; high ages not excluded for this reason",
  m0="age spline + sex + smoke + CHD/MI + stroke + health factor + hypertension + current insulin + interview BMI spline",
  models=list(M0="M0",M1="M0+stairs",M2="M0+walk",M3="M0+stairs+walk"),
  primary="OOF weighted Brier M3 minus M1", supporting=c("M2 minus M1","M2 minus M0"),
  weight_mapping=list(NHIS="SA_WGT_NEW / 14",NHANES="WTINT2YR / 7",inputs_already_scaled=TRUE),
  folds=list(count=5,seed=20261204,unit="design period x public stratum x PSU",balance="outcome-blind domain count by design period; each fold includes both periods"),
  bootstrap=list(replicates=1000,nhis_seed=20261205,nhanes_seed=20261206,
    implementation="survey::bootweights applied to all original design PSUs before domain; each stratum resamples its original PSU count with replacement",
    nhis="refit all training folds and regenerate paired OOF predictions in each replicate; retain original PSU folds",
    nhanes="evaluate frozen NHIS full-sample M1/M3 without refitting, conditionally on their coefficients",
    variance="survey bootstrap scale, rscales and MSE centering; t critical value using original domain design degrees of freedom",
    missing="withhold the individual metric interval when any of its 1000 replicates fails; report failures"),
  calibration="intercept: offset(logit p); slope: joint intercept and logit(p); evaluation only", 
  auc="weighted pairwise rank, 0.5 credit for equal predicted probabilities; competing deaths are controls")

hash_file <- function(path) digest::digest(file=path, algo="sha256", serialize=FALSE)
save_json_atomic <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,".tmp")
  jsonlite::write_json(x,tmp,auto_unbox=TRUE,pretty=TRUE,na="null",digits=16)
  if(file.exists(path)) stop("Refusing to overwrite existing output: ",path)
  if(!file.rename(tmp,path)) stop("Atomic rename failed: ",path)
}
save_rds_atomic <- function(x,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(path,".tmp")
  saveRDS(x,tmp,compress=TRUE)
  if(file.exists(path)) stop("Refusing to overwrite existing output: ",path)
  if(!file.rename(tmp,path)) stop("Atomic rename failed: ",path)
}
freeze_spec <- function(base) {
  path<-file.path(base,"prediction_spec_frozen.json")
  text<-jsonlite::toJSON(specification(),auto_unbox=TRUE,pretty=TRUE,na="null",digits=16)
  if(file.exists(path)) {
    old<-paste(readLines(path,warn=FALSE,encoding="UTF-8"),collapse="\n")
    if(!identical(old,as.character(text))) stop("Frozen specification differs from this script")
  } else {
    dir.create(base,recursive=TRUE,showWarnings=FALSE)
    writeLines(as.character(text),path,useBytes=TRUE)
  }
  list(path=path,sha256=hash_file(path))
}

# Explicit bases and contrast levels make the identical NHIS coefficients usable in NHANES.
matrix_set <- function(d) {
  stopifnot(all(is.finite(d$age)),all(d$age>=60 & d$age<=80),all(is.finite(d$bmi)),
    all(d$sex %in% c(1,2)),all(d$smoke %in% 0:2),all(d$health %in% 1:5),
    all(d$disease %in% 0:1),all(d$stroke %in% 0:1),all(d$hypertension %in% 0:1),
    all(d$insulin %in% 0:1),all(d$stairs %in% 0:1),all(d$walk %in% 0:1))
  a<-splines::ns(d$age,knots=c(65,75),Boundary.knots=c(60,80))
  b<-splines::ns(d$bmi,knots=c(25,30),Boundary.knots=c(18.5,40))
  colnames(a)<-paste0("age_ns",1:3); colnames(b)<-paste0("bmi_ns",1:3)
  z<-data.frame(a,sex=factor(d$sex,levels=c(1,2)),smoke=factor(d$smoke,levels=0:2),
    disease=d$disease,stroke=d$stroke,health=factor(d$health,levels=1:5),
    hypertension=d$hypertension,insulin=d$insulin,b,check.names=FALSE)
  x<-model.matrix(~.,data=z,contrasts.arg=list(sex="contr.treatment",smoke="contr.treatment",health="contr.treatment"))
  colnames(x)[1]<-"intercept"
  list(M0=x,M1=cbind(x,stairs=d$stairs),M2=cbind(x,walk=d$walk),
       M3=cbind(x,stairs=d$stairs,walk=d$walk))
}

# AUC compares weighted case-control pairs, ties receiving half credit.
weighted_auc <- function(y,p,w) {
  k<-is.finite(p)&is.finite(w)&w>0 & y %in% 0:1
  y<-y[k];p<-p[k];w<-w[k]
  if(!length(y)||sum(w[y==1])<=0||sum(w[y==0])<=0)return(NA_real_)
  ix<-order(p);p<-p[ix];y<-y[ix];w<-w[ix];n<-length(y)
  c0<-cumsum(w*(y==0));c1<-cumsum(w*(y==1))
  ends<-c(which(diff(p)!=0),n)
  a0<-c0[ends]-c(0,head(c0[ends],-1));a1<-c1[ends]-c(0,head(c1[ends],-1))
  sum(a1*(c0[ends]-a0+0.5*a0))/(tail(c0,1)*tail(c1,1))
}

fit_logistic <- function(x,y,w,offset=NULL) {
  good<-is.finite(w)&w>0
  if(!any(good) || length(unique(y[good]))<2) return(list(ok=FALSE,reason="no positive-weight observations or outcome class",warnings=character()))
  warn<-character();x<-x[good,,drop=FALSE];y<-y[good];w<-w[good];w<-w/mean(w)
  if(!is.null(offset))offset<-offset[good]
  f<-tryCatch(withCallingHandlers(
    glm.fit(x=x,y=y,weights=w,offset=offset,family=quasibinomial(),control=glm.control(maxit=100)),
    warning=function(e){warn<<-c(warn,conditionMessage(e));invokeRestart("muffleWarning")}),
    error=function(e)e)
  if(inherits(f,"error"))return(list(ok=FALSE,reason=conditionMessage(f),warnings=unique(warn)))
  if(!isTRUE(f$converged)||any(!is.finite(f$coefficients))||f$rank<ncol(x))
    return(list(ok=FALSE,reason="nonconverged, nonfinite or rank-deficient fit",warnings=unique(warn)))
  list(ok=TRUE,coef=unname(f$coefficients),warnings=unique(warn),max_abs=max(abs(f$coefficients)))
}

performance <- function(y,eta,w) {
  k<-is.finite(w)&w>0 & is.finite(eta)&y %in% 0:1
  if(!any(k)||any(!is.finite(eta[w>0]))) return(list(values=setNames(rep(NA_real_,7),c("Brier","OE","cal_intercept","cal_slope","AUC","observed_risk","mean_predicted_risk")),warnings="invalid predictions"))
  y<-y[k];eta<-eta[k];w<-w[k];p<-plogis(eta)
  brier<-sum(w*(y-p)^2)/sum(w);oe<-if(sum(w*p)>0) sum(w*y)/sum(w*p) else NA_real_
  i<-fit_logistic(matrix(1,nrow=length(y),ncol=1),y,w,offset=eta)
  s<-fit_logistic(cbind(1,eta),y,w)
  list(values=c(Brier=brier,OE=oe,cal_intercept=if(i$ok)i$coef[1] else NA_real_,
    cal_slope=if(s$ok)s$coef[2] else NA_real_,AUC=weighted_auc(y,p,w),
    observed_risk=sum(w*y)/sum(w),mean_predicted_risk=sum(w*p)/sum(w)),
    warnings=unique(c(i$warnings,s$warnings,if(!i$ok)paste0("calibration_intercept: ",i$reason),
      if(!s$ok)paste0("calibration_slope: ",s$reason))))
}

metrics_all <- function(y,eta,w,models=c("M0","M1","M2","M3")) {
  out<-numeric();warn<-character()
  for(n in models) {
    p<-performance(y,eta[,n],w); v<-p$values;names(v)<-paste(n,names(v),sep=".")
    out<-c(out,v);if(length(p$warnings))warn<-c(warn,paste0(n,": ",p$warnings))
  }
  pairs<-if(identical(models,c("M1","M3")))list(c("M3","M1")) else list(c("M3","M1"),c("M2","M1"),c("M2","M0"))
  for(pair in pairs)for(m in c("Brier","AUC")) {
    nm<-paste0("delta_",m,"_",pair[1],"_minus_",pair[2])
    out[nm]<-out[paste(pair[1],m,sep=".")]-out[paste(pair[2],m,sep=".")]
  }
  out["relative_Brier_M3_vs_M1_pct"]<-100*out["delta_Brier_M3_minus_M1"]/out["M1.Brier"]
  list(values=out,warnings=unique(warn))
}

calibration_groups <- function(y,eta,w,models) {
  ans<-list()
  for(nm in models) {
    p<-plogis(eta[,nm]);ix<-order(p);pp<-p[ix];ww<-w[ix];yy<-y[ix]
    ends<-c(which(diff(pp)!=0),length(pp));cw<-cumsum(ww)
    gw<-cw[ends]-c(0,head(cw[ends],-1));group<-pmin(5L,pmax(1L,floor(5*(cw[ends]-gw/2)/sum(ww))+1L))
    g<-rep(group,diff(c(0,ends)))
    tab<-aggregate(cbind(n=rep(1,length(g)),events=yy,weight=ww,weighted_observed=ww*yy,weighted_predicted=ww*pp),list(group=g),sum)
    tab$observed_risk<-tab$weighted_observed/tab$weight;tab$mean_predicted_risk<-tab$weighted_predicted/tab$weight
    ans[[nm]]<-tab
  }
  ans
}

oof_predict <- function(xs,y,w,fold) {
  models<-names(xs);n<-length(y); eta<-matrix(NA_real_,n,length(xs),dimnames=list(NULL,models))
  seen<-integer(n);warn<-character();fail<-character();maxcoef<-0
  for(f in 1:5) {
    train<-fold!=f;test<-fold==f
    if(!any(test)||any(fold[train]==f))stop("PSU-fold training/test assertion failed")
    seen[test]<-seen[test]+1L
    for(nm in models) {
      fit<-fit_logistic(xs[[nm]][train,,drop=FALSE],y[train],w[train])
      if(length(fit$warnings))warn<-c(warn,paste0(nm," fold ",f,": ",fit$warnings))
      if(!fit$ok){fail<-c(fail,paste0(nm," fold ",f,": ",fit$reason));next}
      eta[test,nm]<-as.vector(xs[[nm]][test,,drop=FALSE]%*%fit$coef)
      maxcoef<-max(maxcoef,fit$max_abs)
    }
  }
  stopifnot(all(seen==1L))
  list(eta=eta,warnings=unique(warn),failures=unique(fail),max_abs_coefficient=maxcoef,seen=seen)
}

evaluate_nhis <- function(xs,y,w,fold,curves=FALSE) {
  fit<-oof_predict(xs,y,w,fold);vals<-metrics_all(y,fit$eta,w)
  list(values=vals$values,warnings=unique(c(fit$warnings,vals$warnings)),failures=fit$failures,
       max_abs_coefficient=fit$max_abs_coefficient,curves=if(curves&&all(is.finite(fit$eta)))calibration_groups(y,fit$eta,w,names(xs)) else NULL)
}
evaluate_nhanes <- function(xs,y,w,coefs,curves=FALSE) {
  eta<-cbind(M1=as.vector(xs$M1%*%coefs$M1),M3=as.vector(xs$M3%*%coefs$M3))
  vals<-metrics_all(y,eta,w,c("M1","M3"))
  list(values=vals$values,warnings=vals$warnings,failures=character(),max_abs_coefficient=max(abs(unlist(coefs))),
    curves=if(curves)calibration_groups(y,eta,w,c("M1","M3")) else NULL)
}

# Stable fold assignment depends on design period and domain counts only, never Y or model effects.
make_folds <- function(period,domain_count,seed=20261204) {
  set.seed(seed);ans<-integer(length(period));period<-as.character(period)
  for(p in sort(unique(period))) {
    ix<-which(period==p);if(sum(domain_count[ix]>0)<5)stop("Fewer than five domain PSUs in a design period")
    ix<-ix[order(-domain_count[ix],runif(length(ix)))];size<-rep(0,5);num<-rep(0L,5)
    for(j in ix) {
      candidates<-which(size==min(size));candidates<-candidates[num[candidates]==min(num[candidates])]
      f<-if(length(candidates)==1)candidates else sample(candidates,1)
      ans[j]<-f;size[f]<-size[f]+domain_count[j];num[f]<-num[f]+1L
    }
  }
  ans
}

design_data <- function(d,survey_label) {
  required<-c("id","year","survey","weight","stratum","psu","design_period","age","sex","smoke",
    "disease","stroke","health","hypertension","insulin","bmi","walk","stairs","y5","domain","event5","outcome_eligible")
  stopifnot(all(required %in% names(d)),!anyDuplicated(d$id),all(!is.na(d$id)&nzchar(d$id)),
    all(is.finite(d$weight)&d$weight>0),all(!is.na(d$stratum)&nzchar(d$stratum)),all(!is.na(d$psu)&nzchar(d$psu)),
    all(d$year %in% 2001:2014),all(toupper(d$survey)==survey_label),all(d$domain %in% 0:1))
  if(survey_label=="NHIS") {
    d$design_stratum<-paste(d$design_period,d$stratum,sep="|")
    per<-unique(data.frame(period=d$design_period,expected=ifelse(d$year<=2005,"early","late")))
    if(nrow(per)!=2 || length(unique(per$period))!=2 || length(unique(per$expected))!=2)stop("NHIS design period mismatch")
  } else {
    if(!all(d$year %in% seq(2001,2013,2)))stop("NHANES year must identify the 2-year cycle start")
    d$design_stratum<-paste(d$year,d$stratum,sep="|")
  }
  dm<-d$domain==1
  stopifnot(any(dm),all(d$age[dm]>=60 & d$age[dm]<=80),all(d$y5[dm] %in% 0:1),
    all(d$event5[dm] %in% 0:2),all(d$y5[dm]==as.integer(d$event5[dm]==1)),
    all(d$outcome_eligible[dm] %in% c(TRUE,1)))
  design<-svydesign(id=~psu,strata=~design_stratum,weights=~weight,data=d,nest=TRUE)
  id<-as.character(design$cluster[,1]);st<-as.character(design$strata[,1]);first<-!duplicated(id)
  psu<-data.frame(id=id[first],stratum=st[first],period=as.character(d$design_period[first]),
    raw_stratum=as.character(d$stratum[first]),raw_psu=as.character(d$psu[first]),stringsAsFactors=FALSE)
  index<-match(id,psu$id);stopifnot(!anyNA(index),length(unique(id))==nrow(psu))
  psu$domain_n<-tabulate(index[dm],nbins=nrow(psu))
  dd<-d[dm,,drop=FALSE];subset_design<-subset(design,dm)
  list(psu=psu,domain_index=index[dm],domain=dd,df=degf(subset_design),
    full_n=nrow(d),full_strata=length(unique(st)),full_psu=nrow(psu),
    singleton_strata=sum(table(psu$stratum)==1),domain_strata=length(unique(st[dm])),
    domain_psu=length(unique(id[dm])))
}

read_input <- function(path) {
  x<-read.csv(path,stringsAsFactors=FALSE,na.strings=c("","NA"),
    colClasses=c(id="character",stratum="character",psu="character",design_period="character"))
  for(nm in c("domain","outcome_eligible")) {
    s<-toupper(trimws(as.character(x[[nm]])))
    x[[nm]]<-ifelse(s %in% c("1","TRUE","T"),1L,ifelse(s %in% c("0","FALSE","F"),0L,NA_integer_))
  }
  x
}
rep_weights <- function(info,seed,B) {
  set.seed(seed)
  r<-survey::bootweights(info$psu$stratum,info$psu$id,replicates=B,compress=TRUE)
  stopifnot(nrow(r$repweights$weights)==nrow(info$psu),ncol(r$repweights$weights)==B,
    identical(as.integer(r$repweights$index),seq_len(nrow(info$psu))),is.finite(r$scale),r$scale>0)
  list(weights=r$repweights$weights,scale=r$scale,rscales=r$rscales)
}
domain_summary <- function(info,fold=NULL) {
  d<-info$domain
  four<-aggregate(cbind(n=rep(1,nrow(d)),heart=d$y5,other=as.integer(d$event5==2),weight=d$weight),
    list(stairs=d$stairs,walk=d$walk),sum)
  four$weighted_pct<-100*four$weight/sum(four$weight)
  ans<-list(full_design_n=info$full_n,full_strata=info$full_strata,full_psu=info$full_psu,
    full_singleton_strata=info$singleton_strata,domain_n=nrow(d),domain_strata=info$domain_strata,
    domain_psu=info$domain_psu,domain_df=info$df,heart_events=sum(d$y5),
    other_deaths=sum(d$event5==2),weight_sum=sum(d$weight),four_groups=four)
  if(!is.null(fold))ans$folds<-aggregate(cbind(n=rep(1,nrow(d)),heart=d$y5,weight=d$weight),
    list(design_period=d$design_period,fold=fold),sum)
  ans
}

fit_full <- function(xs,y,w) {
  out<-list()
  for(nm in c("M1","M3")) {
    f<-fit_logistic(xs[[nm]],y,w)
    if(!f$ok)stop("Full NHIS ",nm," fit failed: ",f$reason)
    names(f$coef)<-colnames(xs[[nm]]);out[[nm]]<-f
  }
  out
}

run_nhis_rep <- function(i) {
  a<-worker_payload;w<-a$w*a$repweights[a$index,i]
  ans<-tryCatch(evaluate_nhis(a$xs,a$y,w,a$fold),error=function(e)list(values=NULL,warnings=character(),failures=conditionMessage(e),max_abs_coefficient=NA_real_))
  list(replicate=i,values=ans$values,warnings=ans$warnings,failures=ans$failures,max_abs_coefficient=ans$max_abs_coefficient)
}
run_nhanes_rep <- function(i) {
  a<-worker_payload;w<-a$w*a$repweights[a$index,i]
  ans<-tryCatch(evaluate_nhanes(a$xs,a$y,w,a$coefs),error=function(e)list(values=NULL,warnings=character(),failures=conditionMessage(e),max_abs_coefficient=NA_real_))
  list(replicate=i,values=ans$values,warnings=ans$warnings,failures=ans$failures,max_abs_coefficient=ans$max_abs_coefficient)
}

run_replicates <- function(stage,payload,signature,dir,B=1000L,workers=4L,chunk=20L) {
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  # An empty outfile keeps non-ASCII project paths out of Windows PSOCK command lines.
  cl<-parallel::makePSOCKcluster(workers,outfile="")
  on.exit(parallel::stopCluster(cl),add=TRUE)
  fnames<-c("fit_logistic","weighted_auc","performance","metrics_all","calibration_groups","oof_predict","evaluate_nhis","evaluate_nhanes","run_nhis_rep","run_nhanes_rep")
  parallel::clusterExport(cl,fnames,envir=.GlobalEnv)
  worker_payload<-payload
  parallel::clusterExport(cl,"worker_payload",envir=environment())
  f<-if(stage=="nhis")run_nhis_rep else run_nhanes_rep
  all<-vector("list",B)
  for(start in seq.int(1L,B,by=chunk)) {
    ids<-seq.int(start,min(B,start+chunk-1L));path<-file.path(dir,sprintf("%s_%04d_%04d.rds",stage,min(ids),max(ids)))
    if(file.exists(path)) {
      x<-readRDS(path)
      if(!identical(x$signature,signature)||!identical(x$ids,ids))stop("Checkpoint does not match inputs, code or replicate indices")
    } else {
      now<-Sys.time();res<-parallel::parLapplyLB(cl,ids,f)
      x<-list(signature=signature,ids=ids,results=res,elapsed_seconds=as.numeric(difftime(Sys.time(),now,units="secs")))
      save_rds_atomic(x,path)
      cat(stage,format(Sys.time(),"%F %T"),"completed",max(ids),"/",B,"batch_s",round(x$elapsed_seconds,1),"\n");flush.console()
    }
    all[ids]<-x$results
  }
  all
}

summarise_replicates <- function(point,reps,scale,rscales,df) {
  metrics<-names(point);m<-matrix(NA_real_,length(reps),length(metrics),dimnames=list(NULL,metrics))
  for(i in seq_along(reps)) {
    v<-reps[[i]]$values
    if(!is.null(v))m[i,match(names(v),metrics)]<-unname(v)
  }
  out<-data.frame(metric=metrics,estimate=unname(point),se=NA_real_,lower=NA_real_,upper=NA_real_,
    valid=colSums(is.finite(m)),failed=colSums(!is.finite(m)),df=df,stringsAsFactors=FALSE)
  for(j in seq_along(metrics))if(is.finite(point[j])&&all(is.finite(m[,j]))&&is.finite(df)&&df>0) {
    out$se[j]<-sqrt(scale*sum(rscales*(m[,j]-point[j])^2))
    out$lower[j]<-point[j]-qt(.975,df)*out$se[j];out$upper[j]<-point[j]+qt(.975,df)*out$se[j]
  }
  warning_text<-unlist(lapply(reps,`[[`,"warnings"),use.names=FALSE)
  failure_text<-unlist(lapply(reps,`[[`,"failures"),use.names=FALSE)
  list(table=out,warning_frequency=as.list(sort(table(warning_text),decreasing=TRUE)),
    fit_failure_frequency=as.list(sort(table(failure_text),decreasing=TRUE)),
    replicate_with_fit_failure=sum(vapply(reps,function(z)length(z$failures)>0,logical(1))),
    replicate_with_warning=sum(vapply(reps,function(z)length(z$warnings)>0,logical(1))),
    max_abs_coefficient=max(c(0,vapply(reps,function(z)z$max_abs_coefficient,numeric(1))),na.rm=TRUE))
}

check_ready <- function(path,label) {
  if(!file.exists(path))stop("Missing phase-1 ready manifest: ",path)
  ready<-jsonlite::fromJSON(path,simplifyVector=TRUE)
  if(!isTRUE(ready$prediction_ready)||!identical(ready$duration_in_m0,FALSE))
    stop("Phase-1 manifest does not confirm prediction readiness and duration exclusion")
  input<-ready[[paste0(label,"_path")]];expected<-ready[[paste0(label,"_sha256")]]
  if(is.null(input)||is.null(expected)||!file.exists(input)||!nzchar(expected))stop("Manifest path or hash absent for ",label)
  actual<-hash_file(input)
  if(!identical(tolower(actual),tolower(expected)))stop("Input SHA-256 mismatch")
  list(path=input,sha256=actual,manifest_sha256=hash_file(path))
}
run_stage2 <- function(base,ready_path,workers=4L,B=1000L,synthetic_test=FALSE) {
  stopifnot((B==1000L||isTRUE(synthetic_test)),workers>=1L,workers<=8L)
  fs<-freeze_spec(base);inp<-check_ready(ready_path,"NHIS")
  script<-Sys.getenv("PRED_SCRIPT_PATH");if(!file.exists(script))stop("PRED_SCRIPT_PATH must point to this script")
  sig<-digest::digest(list(input=inp$sha256,spec=fs$sha256,manifest=inp$manifest_sha256,script=hash_file(script),
    R=R.version.string,survey=as.character(packageVersion("survey")),B=B),algo="sha256")
  rundir<-file.path(base,"prediction_run");dir.create(rundir,recursive=TRUE,showWarnings=FALSE)
  ident<-list(signature=sig,input_sha256=inp$sha256,phase1_manifest_sha256=inp$manifest_sha256,
    specification_sha256=fs$sha256,script_sha256=hash_file(script),R=R.version.string,
    survey_version=as.character(packageVersion("survey")),seed_folds=20261204,seed_nhis=20261205,
    replicates=B,workers=workers)
  identity_path<-file.path(rundir,"nhis_run_identity.json")
  if(file.exists(identity_path)) {
    old<-jsonlite::fromJSON(identity_path)
    if(!identical(old$signature,sig))stop("Existing NHIS run identity differs; do not mix checkpoints")
  } else save_json_atomic(ident,identity_path)
  ni<-design_data(read_input(inp$path),"NHIS")
  if(ni$df<=0)stop("Nonpositive NHIS domain design degrees of freedom")
  xni<-matrix_set(ni$domain)
  psufold<-make_folds(ni$psu$period,ni$psu$domain_n);fold<-psufold[ni$domain_index]
  if(any(table(ni$domain$design_period,fold)==0))stop("At least one period is absent from a validation fold")
  foldmap<-data.frame(design_period=ni$psu$period,stratum=ni$psu$raw_stratum,psu=ni$psu$raw_psu,fold=psufold,domain_n=ni$psu$domain_n)
  stopifnot(!anyDuplicated(foldmap[c("design_period","stratum","psu")]))
  foldfile<-file.path(rundir,"nhis_psu_fold_mapping.csv")
  if(!file.exists(foldfile)) {
    foldtmp<-paste0(foldfile,".tmp");write.csv(foldmap,foldtmp,row.names=FALSE,na="")
    if(!file.rename(foldtmp,foldfile))stop("Could not commit PSU-fold map")
  } else {
    oldfold<-read.csv(foldfile,colClasses=c(design_period="character",stratum="character",psu="character"))
    if(!isTRUE(all.equal(oldfold,foldmap,check.attributes=FALSE)))stop("Stored PSU-fold map differs")
  }
  designfile<-file.path(rundir,"nhis_design_and_fold_summary.json")
  if(!file.exists(designfile))save_json_atomic(list(NHIS=domain_summary(ni,fold),columns=lapply(xni,colnames)),designfile)
  point_nhis<-evaluate_nhis(xni,ni$domain$y5,ni$domain$weight,fold,curves=TRUE)
  if(length(point_nhis$failures)||any(!is.finite(point_nhis$values)))stop("NHIS point evaluation failed: ",paste(point_nhis$failures,collapse="; "))
  frozen<-fit_full(xni,ni$domain$y5,ni$domain$weight)
  pfile<-file.path(rundir,"nhis_oof_point_and_locked_models.json")
  if(!file.exists(pfile))save_json_atomic(list(metrics=as.list(point_nhis$values),warnings=point_nhis$warnings,
    calibration_groups=point_nhis$curves,calibration_group_rule="weighted quintiles using tied-score weight midpoints; groups report unweighted n and events",
    locked_models=lapply(frozen,function(z)list(coefficients=as.list(z$coef),warnings=z$warnings)),
    freeze="full NHIS common domain; fixed coefficients for unchanged external evaluation"),pfile)
  rn<-rep_weights(ni,20261205,B)
  payload<-list(xs=xni,y=ni$domain$y5,w=ni$domain$weight,fold=fold,repweights=rn$weights,index=ni$domain_index)
  reps<-run_replicates("nhis",payload,sig,file.path(rundir,"nhis_checkpoints"),B,workers)
  sn<-summarise_replicates(point_nhis$values,reps,rn$scale,rn$rscales,ni$df)
  stage2<-file.path(rundir,"stage2_nhis_complete.json")
  if(!file.exists(stage2))save_json_atomic(list(status="completed",point=as.list(point_nhis$values),
    intervals=sn$table,bootstrap_scale=rn$scale,replicates=B,warning_frequency=sn$warning_frequency,
    fit_failure_frequency=sn$fit_failure_frequency,replicate_with_fit_failure=sn$replicate_with_fit_failure,
    replicate_with_warning=sn$replicate_with_warning,max_abs_coefficient=sn$max_abs_coefficient,
    interval_rule="withheld separately for any metric with at least one failed replicate"),stage2)
  if(!identical(hash_file(inp$path),inp$sha256)||!identical(hash_file(ready_path),inp$manifest_sha256))stop("NHIS input changed during stage 2")
  cat("STAGE2_COMPLETE",stage2,"\n");flush.console()
}
run_stage3 <- function(base,ready_path,workers=4L,B=1000L,synthetic_test=FALSE) {
  stopifnot((B==1000L||isTRUE(synthetic_test)),workers>=1L,workers<=8L)
  fs<-freeze_spec(base);inp<-check_ready(ready_path,"NHANES")
  script<-Sys.getenv("PRED_SCRIPT_PATH");if(!file.exists(script))stop("PRED_SCRIPT_PATH must point to this script")
  rundir<-file.path(base,"prediction_run");stage2<-file.path(rundir,"stage2_nhis_complete.json")
  identity_path<-file.path(rundir,"nhis_run_identity.json");pfile<-file.path(rundir,"nhis_oof_point_and_locked_models.json")
  if(!all(file.exists(c(stage2,identity_path,pfile))))stop("NHIS stage 2 and locked models must be complete first")
  id2<-fromJSON(identity_path);s2<-fromJSON(stage2)
  if(!identical(id2$script_sha256,hash_file(script))||!identical(id2$specification_sha256,fs$sha256)||s2$status!="completed"||id2$replicates!=B)
    stop("NHIS stage 2 identity, specification or replicate count mismatch")
  locked<-fromJSON(pfile,simplifyVector=FALSE)$locked_models
  coefs<-lapply(locked,function(z)unlist(z$coefficients))
  sig<-digest::digest(list(nhis_signature=id2$signature,stage2=hash_file(stage2),locked=hash_file(pfile),
    input=inp$sha256,manifest=inp$manifest_sha256,spec=fs$sha256,script=hash_file(script),
    R=R.version.string,survey=as.character(packageVersion("survey")),B=B),algo="sha256")
  ident<-list(signature=sig,nhis_signature=id2$signature,nhis_locked_models_sha256=hash_file(pfile),
    input_sha256=inp$sha256,phase1_manifest_sha256=inp$manifest_sha256,specification_sha256=fs$sha256,
    script_sha256=hash_file(script),R=R.version.string,survey_version=as.character(packageVersion("survey")),
    seed_nhanes=20261206,replicates=B,workers=workers)
  nfile<-file.path(rundir,"nhanes_run_identity.json")
  if(file.exists(nfile)) {if(!identical(fromJSON(nfile)$signature,sig))stop("Existing NHANES identity differs")}
  else save_json_atomic(ident,nfile)
  na<-design_data(read_input(inp$path),"NHANES");if(na$df<=0)stop("Nonpositive NHANES design degrees of freedom")
  xna<-matrix_set(na$domain)
  if(!identical(names(coefs$M1),colnames(xna$M1))||!identical(names(coefs$M3),colnames(xna$M3)))stop("Cross-survey model matrix and coefficients differ")
  dfile<-file.path(rundir,"nhanes_design_and_matrix_summary.json")
  if(!file.exists(dfile))save_json_atomic(list(NHANES=domain_summary(na),columns=lapply(xna,colnames),
    locked_coefficient_names_match=TRUE),dfile)
  point_na<-evaluate_nhanes(xna,na$domain$y5,na$domain$weight,coefs,curves=TRUE)
  if(any(!is.finite(point_na$values)))stop("NHANES point metric failed")
  ra<-rep_weights(na,20261206,B)
  payload<-list(xs=xna[c("M1","M3")],y=na$domain$y5,w=na$domain$weight,coefs=coefs,
    repweights=ra$weights,index=na$domain_index)
  reps<-run_replicates("nhanes",payload,sig,file.path(rundir,"nhanes_checkpoints"),B,workers)
  sa<-summarise_replicates(point_na$values,reps,ra$scale,ra$rscales,na$df)
  stage3<-file.path(rundir,"stage3_nhanes_complete.json")
  if(!file.exists(stage3))save_json_atomic(list(status="completed",point=as.list(point_na$values),
    point_warnings=point_na$warnings,calibration_groups=point_na$curves,
    calibration_group_rule="weighted quintiles using tied-score weight midpoints; groups report unweighted n and events",intervals=sa$table,bootstrap_scale=ra$scale,replicates=B,
    warning_frequency=sa$warning_frequency,fit_failure_frequency=sa$fit_failure_frequency,
    replicate_with_fit_failure=sa$replicate_with_fit_failure,replicate_with_warning=sa$replicate_with_warning,
    uncertainty="conditional on NHIS locked models; excludes NHIS training uncertainty"),stage3)
  if(!identical(hash_file(inp$path),inp$sha256)||!identical(hash_file(ready_path),inp$manifest_sha256))stop("NHANES input changed during stage 3")
  cat("STAGE3_COMPLETE",stage3,"\n");flush.console()
}

run_self_tests <- function(base) {
  freeze_spec(base)
  assert_close<-function(a,b,tol=1e-8)stopifnot(isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=tol,check.attributes=FALSE)))
  assert_close(weighted_auc(c(1,1,0,0),c(.8,.4,.4,.1),c(2,1,3,1)),.875)
  y<-c(1,0);p<-c(.7,.2);w<-c(1,3);assert_close(sum(w*(y-p)^2)/sum(w),.0525)
  set.seed(119);n<-360L;x<-cbind(1,rnorm(n));y<-rbinom(n,1,plogis(-.6+.4*x[,2]));w<-runif(n,.2,3)
  f<-fit_logistic(x,y,w);g<-glm(y~x[,2],weights=w/mean(w),family=quasibinomial())
  stopifnot(f$ok);assert_close(f$coef,coef(g),1e-7)
  s<-rep(0:1,length.out=n);v<-sample(0:1,n,replace=TRUE);period<-rep(rep(c("early","late"),each=30),each=6)
  cluster<-rep(seq_len(60),each=6);folds<-make_folds(period[!duplicated(cluster)],rep(6,60))
  fold<-folds[cluster];stopifnot(all(table(period,fold)>0),!any(tapply(fold,cluster,function(z)length(unique(z))!=1)))
  xs<-list(M0=x,M1=cbind(x,stairs=s),M2=cbind(x,walk=v),M3=cbind(x,stairs=s,walk=v))
  oof<-oof_predict(xs,y,w,fold);stopifnot(!length(oof$failures),all(oof$seen==1L),all(is.finite(oof$eta)))
  for(k in 1:5)for(nm in names(xs)) {
    train<-fold!=k;manual<-glm.fit(xs[[nm]][train,,drop=FALSE],y[train],weights=w[train]/mean(w[train]),family=quasibinomial())
    assert_close(oof$eta[!train,nm],xs[[nm]][!train,,drop=FALSE]%*%manual$coefficients,1e-7)
  }
  # Compare compressed weights and MSE variance to the real survey implementation.
  dd<-data.frame(st=rep(rep(1:6,each=2),each=6),psu=rep(rep(1:2,6),each=6),ww=runif(72,.5,2),z=rnorm(72),domain=rep(c(TRUE,FALSE),36))
  des<-svydesign(id=~psu,strata=~st,weights=~ww,data=dd,nest=TRUE)
  set.seed(883);sr<-as.svrepdesign(des,type="bootstrap",replicates=50,mse=TRUE)
  uid<-as.character(des$cluster[,1]);st<-as.character(des$strata[,1]);first<-!duplicated(uid)
  set.seed(883);manual<-survey::bootweights(st[first],uid[first],replicates=50,compress=TRUE)
  assert_close(manual$repweights$weights,sr$repweights$weights);assert_close(manual$scale,sr$scale)
  sub<-subset(sr,domain);ref<-withReplicates(sub,function(w,data)weighted.mean(data$z,w),return.replicates=TRUE)
  id<-match(uid,uid[first]);point<-weighted.mean(dd$z[dd$domain],dd$ww[dd$domain])
  rr<-vapply(1:50,function(j)weighted.mean(dd$z[dd$domain],dd$ww[dd$domain]*manual$repweights$weights[id[dd$domain],j]),numeric(1))
  assert_close(point,ref$theta);assert_close(manual$scale*sum((rr-point)^2),attr(ref$theta,"var"))
  d<-data.frame(age=rep(c(60,65,75,80),each=5),bmi=rep(c(18,25,30,40,45),4),sex=rep(1:2,10),smoke=rep(0:2,length.out=20),
    disease=rep(0:1,10),stroke=rep(1:0,10),health=rep(1:5,4),hypertension=rep(0:1,10),insulin=rep(1:0,10),stairs=rep(0:1,10),walk=rep(1:0,10))
  xx<-matrix_set(d);zz<-matrix_set(d[20:1,]);stopifnot(all(vapply(names(xx),function(k)identical(colnames(xx[[k]]),colnames(zz[[k]])),logical(1))))
  for(k in names(xx))assert_close(xx[[k]],zz[[k]][20:1,])
  csv<-tempfile(fileext=".csv")
  writeLines(c("id,stratum,psu,design_period,domain,outcome_eligible","1,1,1,p,True,False","2,1,1,p,1,0","3,1,1,p,T,TRUE"),csv)
  flags<-read_input(csv);stopifnot(identical(flags$domain,c(1L,1L,1L)),identical(flags$outcome_eligible,c(0L,0L,1L)))
  unlink(csv)
  script<-Sys.getenv("PRED_SCRIPT_PATH");script_hash<-if(nzchar(script)&&file.exists(script))hash_file(script) else NA_character_
  report<-list(status="passed",script_sha256=script_hash,specification_sha256=hash_file(file.path(base,"prediction_spec_frozen.json")),tests=c("weighted Brier hand calculation","weighted AUC ties hand calculation",
    "glm.fit vs glm coefficients","PSU fold exclusivity and period coverage","OOF one-to-one and held-out predictions match direct fits",
    "compressed PSU weights and scale match as.svrepdesign","domain weighted replicate variance matches survey::withReplicates",
    "explicit spline and factor matrix agreement across reordered samples", "CSV boolean representations normalized"),timestamp=as.character(Sys.time()),R=R.version.string,survey=as.character(packageVersion("survey")))
  path<-file.path(base,paste0("prediction_self_tests_",substr(script_hash,1,12),".json"));if(!file.exists(path))save_json_atomic(report,path)
  cat(toJSON(report,auto_unbox=TRUE,pretty=TRUE),"\n")
}

run_integration_test <- function(base) {
  # Separate test folder and generated data: no real respondents or real inputs.
  set.seed(99141);script_hash<-hash_file(Sys.getenv("PRED_SCRIPT_PATH"))
  testbase<-file.path(base,paste0("prediction_integration_synthetic_",substr(script_hash,1,12)))
  dir.create(testbase,recursive=TRUE,showWarnings=FALSE)
  generate<-function(survey_label) {
    p<-rep(1:48,each=80);n<-length(p);nhis<-survey_label=="NHIS"
    year<-if(nhis)ifelse(p<=24,2001,2006) else rep(c(2001,2003),each=n/2)
    strata<-rep(rep(1:12,each=160),2);unit<-rep(rep(1:2,each=80),24)
    period<-if(nhis)ifelse(year<=2005,"2001_2005","2006_2014") else as.character(year)
    walk<-rbinom(n,1,.4);stairs<-rbinom(n,1,.4);y<-rbinom(n,1,plogis(-3+.4*walk+.2*stairs))
    ev<-ifelse(y==1,1,ifelse(rbinom(n,1,.08)==1,2,0))
    dm<-rbinom(n,1,.8);dm[p==1]<-0
    data.frame(id=paste0(survey_label,seq_len(n)),year=year,survey=survey_label,weight=runif(n,.5,3),
      stratum=as.character(strata),psu=as.character(unit),design_period=period,
      age=runif(n,60,80),sex=sample(1:2,n,TRUE),smoke=sample(0:2,n,TRUE),
      disease=rbinom(n,1,.2),stroke=rbinom(n,1,.1),health=sample(1:5,n,TRUE),
      hypertension=rbinom(n,1,.5),insulin=rbinom(n,1,.3),bmi=runif(n,18,42),
      walk=walk,stairs=stairs,y5=y,domain=dm,event5=ev,outcome_eligible=1)
  }
  nhis<-file.path(testbase,"SYNTHETIC_NHIS.csv");nhanes<-file.path(testbase,"SYNTHETIC_NHANES.csv")
  if(!file.exists(nhis))write.csv(generate("NHIS"),nhis,row.names=FALSE)
  if(!file.exists(nhanes))write.csv(generate("NHANES"),nhanes,row.names=FALSE)
  ready<-file.path(testbase,"SYNTHETIC_READY.json")
  if(!file.exists(ready))save_json_atomic(list(prediction_ready=TRUE,duration_in_m0=FALSE,
    NHIS_path=nhis,NHANES_path=nhanes,NHIS_sha256=hash_file(nhis),NHANES_sha256=hash_file(nhanes)),ready)
  invalid<-file.path(testbase,"SYNTHETIC_WRONG_HASH.json")
  if(!file.exists(invalid))save_json_atomic(list(prediction_ready=TRUE,duration_in_m0=FALSE,
    NHIS_path=nhis,NHANES_path=nhanes,NHIS_sha256=paste(rep("0",64),collapse=""),NHANES_sha256=hash_file(nhanes)),invalid)
  rejected<-tryCatch({run_stage2(testbase,invalid,workers=2L,B=6L,synthetic_test=TRUE);FALSE},
    error=function(e)grepl("Input SHA-256 mismatch",conditionMessage(e)))
  stopifnot(rejected)
  run_stage2(testbase,ready,workers=2L,B=6L,synthetic_test=TRUE)
  run_stage3(testbase,ready,workers=2L,B=6L,synthetic_test=TRUE)
  a<-fromJSON(file.path(testbase,"prediction_run","stage2_nhis_complete.json"))
  b<-fromJSON(file.path(testbase,"prediction_run","stage3_nhanes_complete.json"))
  sum<-fromJSON(file.path(testbase,"prediction_run","nhis_design_and_fold_summary.json"))
  stopifnot(a$status=="completed",b$status=="completed",a$replicates==6,b$replicates==6,
    sum$NHIS$full_psu>sum$NHIS$domain_psu,all(a$intervals$failed==0),all(b$intervals$failed==0))
  report<-list(status="passed",data="generated synthetic only",test_replicates=6,
    checks=c("phase1 manifest/hash gate", "full design includes a PSU outside the domain", "two-survey design matrix and named coefficients", "stage2 saves then stage3 auto-starts", "100% finite metrics and intervals"),
    script_sha256=hash_file(Sys.getenv("PRED_SCRIPT_PATH")),timestamp=as.character(Sys.time()))
  out<-file.path(base,paste0("prediction_integration_test_",substr(report$script_sha256,1,12),".json"))
  if(!file.exists(out))save_json_atomic(report,out)
  cat(toJSON(report,auto_unbox=TRUE,pretty=TRUE),"\n")
}

if(sys.nframe()==0L) {
  args<-commandArgs(trailingOnly=TRUE);mode<-if(length(args))args[[1]] else ""
  base<-Sys.getenv("PREDICTION_DIR");if(!nzchar(base))stop("Set PREDICTION_DIR")
  if(mode=="--freeze")cat(toJSON(freeze_spec(base),auto_unbox=TRUE,pretty=TRUE),"\n")
  else if(mode=="--self-test")run_self_tests(base)
  else if(mode=="--integration-test")run_integration_test(base)
  else if(mode %in% c("--run-nhis","--run-nhanes","--run")) {
    ready<-Sys.getenv("PRED_PHASE1_MANIFEST");if(!nzchar(ready))stop("Set PRED_PHASE1_MANIFEST")
    workers<-as.integer(Sys.getenv("PRED_WORKERS","4"))
    if(mode %in% c("--run-nhis","--run"))run_stage2(base,ready,workers=workers)
    if(mode=="--run-nhanes")run_stage3(base,ready,workers=workers)
    if(mode %in% c("--run-nhis","--run")) {
      ready3<-Sys.getenv("PRED_NHANES_MANIFEST");if(mode=="--run"&&!nzchar(ready3))ready3<-ready
      if(nzchar(ready3)&&file.exists(ready3))run_stage3(base,ready3,workers=workers)
      else cat("STAGE3_WAITING_FOR_NHANES_MANIFEST\n")
    }
  } else stop("Choose --freeze, --self-test, --integration-test, --run-nhis, --run-nhanes or --run")
}
