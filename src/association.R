# Prespecified 5-year heart-death risk in direct quarter-mile respondents.
# Individual inputs and results reside on the same computer in an ASCII staging path.
options(warn=1, survey.lonely.psu="adjust")
suppressPackageStartupMessages({library(survey); library(jsonlite)})
stage <- Sys.getenv("VERIFY_ROOT")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(nzchar(stage), length(args)==1, args[[1]] %in% c("NHANES","NHIS"))
label <- args[[1]]
d <- read.csv(file.path(stage,paste0(label,"_local.csv")), stringsAsFactors=FALSE,
              na.strings=c("","NA"), colClasses=c(id="character"))
d$outcome_eligible <- as.logical(toupper(d$outcome_eligible))
d$model_complete <- as.logical(toupper(d$model_complete))
stopifnot(!anyDuplicated(d$id), all(d$weight>0), all(!is.na(d$stratum)),
          all(!is.na(d$psu)), all(c("age","sex","year","diabetes","walk","disease",
          "stroke","smoke","event5","model_complete","outcome_eligible") %in% names(d)))
isnhanes <- label=="NHANES"
d$weight <- d$weight / if(isnhanes) 7 else 14
d$design_stratum <- if(isnhanes) paste(d$year,d$stratum,sep="_") else
  paste(ifelse(d$year<=2005,"1997_2005","2006_2015"),d$stratum,sep="_")
d$linked <- with(d, !is.na(age) & age>=60 & diabetes %in% 0:1 & walk %in% 0:1 &
  outcome_eligible & event5 %in% 0:2)
d$linked[is.na(d$linked)] <- FALSE
d$domain <- d$linked & d$model_complete
d$domain[is.na(d$domain)] <- FALSE
design <- svydesign(id=~psu,strata=~design_stratum,weights=~weight,data=d,nest=TRUE)

freshcounter <- function() {
  x<-new.env(); x$bad<-0L; x$warnings<-character(); x$errors<-character()
  x$warning_count<-0L; x$max_abs_coef<-0; x
}
make_theta <- function(counter) {
  force(counter)
  function(w,data) {
    use<-is.finite(w)&w>0
    if(!any(use) || length(unique(data$walk[use]))<2) {
      counter$bad<-counter$bad+1L; return(rep(NA_real_,6))
    }
    dat<-data[use,,drop=FALSE]; ww<-w[use]; dat$y<-as.integer(dat$event5==1)
    if(length(unique(dat$y))<2) {counter$bad<-counter$bad+1L; return(rep(NA_real_,6))}
    dat$sexF<-factor(dat$sex,levels=c(1,2))
    dat$smokeF<-factor(dat$smoke,levels=c(0,1,2))
    dat$diseaseF<-factor(dat$disease,levels=c(0,1))
    dat$strokeF<-factor(dat$stroke,levels=c(0,1))
    den0<-sum(ww[dat$walk==0]); den1<-sum(ww[dat$walk==1])
    if(den0<=0 || den1<=0){counter$bad<-counter$bad+1L;return(rep(NA_real_,6))}
    c0<-sum(ww[dat$walk==0]*dat$y[dat$walk==0])/den0
    c1<-sum(ww[dat$walk==1]*dat$y[dat$walk==1])/den1
    fit<-tryCatch(withCallingHandlers(
      glm(y~walk+age+sexF+smokeF+diseaseF+strokeF,data=dat,weights=ww/mean(ww),
          family=quasibinomial(),control=glm.control(maxit=100)),
      warning=function(warn){counter$warnings<-unique(c(counter$warnings,conditionMessage(warn)))
        counter$warning_count<-counter$warning_count+1L;invokeRestart("muffleWarning")}),
      error=function(err){counter$errors<-unique(c(counter$errors,conditionMessage(err)));NULL})
    if(is.null(fit) || !fit$converged || any(!is.finite(coef(fit)))) {
      counter$bad<-counter$bad+1L; return(c(c0,c1,c1-c0,NA_real_,NA_real_,NA_real_))
    }
    counter$max_abs_coef<-max(counter$max_abs_coef,max(abs(coef(fit))))
    n0<-dat; n1<-dat; n0$walk<-0; n1$walk<-1
    p0<-predict(fit,newdata=n0,type="response");p1<-predict(fit,newdata=n1,type="response")
    if(any(!is.finite(p0)) || any(!is.finite(p1))) {
      counter$bad<-counter$bad+1L;return(rep(NA_real_,6))
    }
    a0<-weighted.mean(p0,ww);a1<-weighted.mean(p1,ww)
    c(c0,c1,c1-c0,a0,a1,a1-a0)
  }
}
metricnames<-c("crude_no","crude_difficulty","crude_difference",
               "adjusted_no","adjusted_difficulty","adjusted_difference")
# Fixed masks avoid survey::subset's nonstandard evaluation of identical names.
point <- function(group) {
  mask<-d$domain & d$diabetes==group; mask[is.na(mask)]<-FALSE
  sel<-subset(design,mask); dat<-sel$variables; cnt<-freshcounter()
  linked0<-d$linked & d$diabetes==group & d$walk==0
  linked1<-d$linked & d$diabetes==group & d$walk==1
  linked0[is.na(linked0)]<-FALSE;linked1[is.na(linked1)]<-FALSE
  s0<-subset(design,linked0);s1<-subset(design,linked1)
  raw0<-100*weighted.mean(as.numeric(s0$variables$event5==1),weights(s0))
  raw1<-100*weighted.mean(as.numeric(s1$variables$event5==1),weights(s1))
  vals<-make_theta(cnt)(weights(sel),dat)*100; names(vals)<-metricnames
  list(survey=label,diabetes=group,n=nrow(dat),n_no=sum(dat$walk==0),
       n_difficulty=sum(dat$walk==1),events_no=sum(dat$walk==0 & dat$event5==1),
       events_difficulty=sum(dat$walk==1 & dat$event5==1),
       other_no=sum(dat$walk==0 & dat$event5==2),other_difficulty=sum(dat$walk==1 & dat$event5==2),
       design_df=degf(sel),linked_n_no=nrow(s0$variables),linked_n_difficulty=nrow(s1$variables),
       linked_weighted_crude_no=unname(raw0),linked_weighted_crude_difficulty=unname(raw1),
       point=as.list(vals),warnings=cnt$warnings,errors=cnt$errors,
       point_failures=cnt$bad,max_abs_coefficient=cnt$max_abs_coef)
}
points<-lapply(c(1,0),point)
write_json(points,file.path(stage,paste0(label,"_points.json")),pretty=TRUE,auto_unbox=TRUE,na="null",digits=10)
cat(toJSON(points,auto_unbox=TRUE,pretty=TRUE),"\n");flush.console()
if(identical(Sys.getenv("POINTS_ONLY"),"1")) quit(save="no",status=0)

set.seed(20261204)
repdesign<-as.svrepdesign(design,type="bootstrap",replicates=500,mse=TRUE)
results<-list()
for(group in c(1,0)) {
  mask<-d$domain & d$diabetes==group;mask[is.na(mask)]<-FALSE
  sel<-subset(design,mask); rsel<-subset(repdesign,mask); cnt<-freshcounter()
  ans<-tryCatch(withReplicates(rsel,make_theta(cnt),return.replicates=TRUE),error=function(e)e)
  x<-point(group);x$replicates_requested<-500;x$failed_fits<-cnt$bad
  x$warning_count<-cnt$warning_count;x$warnings<-cnt$warnings;x$errors<-cnt$errors
  x$max_abs_coefficient<-cnt$max_abs_coef
  if(inherits(ans,"error")) x$error<-conditionMessage(ans) else {
    val<-as.numeric(ans$theta)*100;v<-attr(ans$theta,"var")
    se<-if(is.null(v)) rep(NA_real_,6) else sqrt(diag(v))*100
    if(cnt$bad>0){se[]<-NA_real_;x$interval_status<-"withheld: at least one replicate fit failed"}
    else x$interval_status<-"all 500 replicate fits returned finite estimates"
    critical<-qt(.975,df=degf(sel))
    x$estimates<-lapply(seq_along(val),function(i)list(metric=metricnames[i],estimate=val[i],se=se[i],
      lower=val[i]-critical*se[i],upper=val[i]+critical*se[i]))
  }
  results[[length(results)+1L]]<-x
  write_json(results,file.path(stage,paste0(label,"_milestone.json")),pretty=TRUE,auto_unbox=TRUE,na="null",digits=10)
  cat("Finished",label,"diabetes",group,"failed",cnt$bad,"warnings",cnt$warning_count,"\n");flush.console()
}
write_json(results,file.path(stage,paste0(label,"_standardized.json")),pretty=TRUE,auto_unbox=TRUE,na="null",digits=10)
