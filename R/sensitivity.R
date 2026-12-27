# Follow-up intervals, interaction tests and sensitivity analyses.
subgroups <- function(d) {
  results <- NULL
  for (variable in c("sex","age","BMI")) {
    d$g <- switch(variable,sex=d$sex,age=as.numeric(d$age>=60),BMI=as.numeric(d$BMI>=24))
    vars <- if (variable=="sex") setdiff(m3,"sex") else m3
    form <- reformulate(c("strata(g)","METS_VF",vars,paste0("g:",vars)),
                        "Surv(followup_days,outcome)")
    common <- coxph(form,d)
    interaction <- update(common,.~.+g:METS_VF)
    p <- pchisq(2*(interaction$loglik[2]-common$loglik[2]),1,lower.tail=FALSE)
    loglik <- 0
    for (group in 0:1) {
      f <- coxph(reformulate(c("METS_VF",vars),"Surv(followup_days,outcome)"),d[d$g==group,])
      loglik <- loglik+f$loglik[2]
      x <- hr_table(coef(f),sqrt(diag(vcov(f))),"METS_VF",f$n,f$nevent)
      results <- rbind(results,data.frame(variable,group,x,interaction_p=p))
    }
    stopifnot(abs(loglik-interaction$loglik[2])<1e-6)
  }
  write_result(results,"S9")
}

time_varying <- function(d) {
  ds <- survSplit(Surv(followup_days,outcome)~.,d,cut=c(1,4,8)*365.25,episode="ep")
  terms <- paste0("period",1:4)
  separate <- NULL
  response <- "Surv(tstart,followup_days,outcome)"
  for (k in 1:4) {
    ds[[terms[k]]] <- ds$METS_VF*(ds$ep==k)
    fit <- coxph(reformulate(c("METS_VF",m3),response),ds[ds$ep==k,])
    separate <- rbind(separate,hr_table(coef(fit),sqrt(diag(vcov(fit))),"METS_VF",fit$n,fit$nevent))
  }
  fit <- coxph(reformulate(c(terms,m3,"strata(ep)"),response),ds)
  one <- hr_table(coef(fit),sqrt(diag(vcov(fit))),terms,fit$n,fit$nevent)
  one$n <- separate$n
  one$events <- separate$events
  separate$term <- terms
  write_result(rbind(data.frame(varying="METS_VF",one),data.frame(varying="all",separate)),
               "time_varying")
}

interval_models <- function(d) {
  stopifnot(all(d$lastneg >= 0),all(d$lastneg[d$outcome==1] < d$followup_days[d$outcome==1]),
            all(d$lastneg[d$outcome==0] == d$followup_days[d$outcome==0]))
  midpoint <- d
  midpoint$followup_days <- (d$lastneg+d$followup_days)/2
  result <- data.frame(method="midpoint",cox_models(midpoint))
  # A zero lower bound denotes left censoring in the Weibull model.
  d$lo <- ifelse(d$lastneg==0,NA_real_,d$lastneg/365.25)
  d$hi <- ifelse(d$outcome==1,d$followup_days/365.25,NA_real_)
  for (v in m3) d[[v]] <- as.numeric(scale(d[[v]]))
  order <- c("height_m","FPG","UA50","age","sex","BMI","ALT","AST","SBP",
             "DBP","TG","HDL_C","TC","HbA1c")
  for (m in names(models)) for (ex in exposures) {
    form <- reformulate(c(ex,intersect(order,models[[m]])),"Surv(lo,hi,type='interval2')")
    f <- survreg(form,d,dist="weibull",control=survreg.control(maxiter=100))
    stopifnot(is.null(f$fail),length(f$linear.predictors)==nrow(d))
    # Convert accelerated failure time coefficients to log hazards.
    b <- coef(f)
    grad <- cbind(-diag(length(b))/f$scale,b/f$scale)
    se <- setNames(sqrt(diag(grad %*% f$var %*% t(grad))),names(b))
    z <- hr_table(-b/f$scale,se,exposure_terms(ex),nrow(d),sum(d$outcome))
    result <- rbind(result,data.frame(method="weibull",model=m,exposure=ex,z))
  }
  write_result(result,"S6")
}

# Status at first positive ultrasound. No later examination contributes.
masld_status <- function(d) {
  cases <- d$outcome==1
  fields <- c("event_BMI","event_WC","event_FPG","event_HbA1c","event_SBP",
              "event_DBP","event_TG","event_HDL_C")
  stopifnot(all(fields %in% names(d)),all(is.finite(as.matrix(d[cases,fields]))))
  status <- integer(nrow(d))
  status[cases] <- with(d[cases,],as.integer(
    event_BMI>=23 | event_WC>=ifelse(sex==1,90,80) | event_FPG>=5.6 |
    event_HbA1c>=5.7 | event_SBP>=130 | event_DBP>=85 | event_TG>=1.7 |
    event_HDL_C<=ifelse(sex==1,1.0,1.3)))
  status
}

sensitivity <- function(d) {
  omit <- setdiff(m3,c("BMI","TG","HDL_C"))
  sets <- list(without_metabolic=omit,without_metabolic_age_sex=setdiff(omit,c("age","sex")))
  write_result(cox_models(d,sets),"reduced_models")
  interval_models(d)
  censoring_weights(d)
  stopifnot(all(d$anniversary_days %in% 365:366))
  early <- d$outcome==1 & d$followup_days<=d$anniversary_days
  write_result(cox_models(d[!early,]),"S11")
  d$outcome <- masld_status(d)
  write_result(cox_models(d),"S12")
}

# Stabilised weights evaluated immediately before each event time.
censoring_weights <- function(d) {
  stopifnot(all(is.finite(d$entry_days)))
  d$year0 <- d$entry_days/365.25
  d$t <- d$followup_days
  d$y <- d$outcome
  covs <- c("height_m","FPG","UA50","age","sex","BMI","ALT","AST",
            "SBP","DBP","TG","HDL_C","TC","HbA1c")
  d$cen<-1-d$y
  den<-coxph(reformulate(c("METS_VF",covs,"year0"),"Surv(t,cen)"),d,x=TRUE)
  num<-coxph(Surv(t,cen)~1,d)
  ph<-cox.zph(den)$table
  hd<-basehaz(den);hn<-basehaz(num);rr<-predict(den,type="risk",reference="sample")
  et<-sort(unique(d$t[d$y==1]))
  hh<-c(0,hd$hazard)[1+findInterval(et-1,hd$time)]
  h0<-c(0,hn$hazard)[1+findInterval(et-1,hn$time)]
  rs<-lapply(seq_along(et),function(k){
   i<-which(d$t>=et[k]);j<-which(d$t[i]==et[k]&d$y[i]==1)
   w<-exp(hh[k]*rr[i]-h0[k]);list(i=i,j=j,w=w)
  })
  diagw<-do.call(rbind,lapply(seq_along(rs),function(k){w<-rs[[k]]$w;data.frame(day=et[k],n=length(w),ess=sum(w)^2/sum(w^2),maxw=max(w),meanw=mean(w))}))
  # Efron weighted partial likelihood, sum over risk sets; sandwich by participant.
  # Match survival::coxph cluster-robust estimates under unit weights before using IPCW.
  runfit<-function(ex,weighted){
   fo<-reformulate(c(ex,covs),"Surv(t,y)")
   f<-coxph(fo,d,ties="efron",robust=T,x=T)
   X<-scale(f$x);sc<-attr(X,"scaled:scale");b<-coef(f)*sc
   nr<-nrow(X);p<-ncol(X)
   for(it in 1:15){
    info<-matrix(0,p,p);U<-matrix(0,nr,p);r<-exp(drop(X%*%b))
    for(z in rs){
     i<-z$i;j<-z$j;ne<-length(j);x<-X[i,,drop=FALSE]
     w<-if(weighted)z$w else rep(1,length(i));w0<-mean(w[j])
     a<-r[i]*w;aj<-a[j];xj<-x[j,,drop=FALSE]
     frac<-(seq_len(ne)-1)/ne
     inv<-1/(sum(a)-frac*sum(aj))
     mu<-(matrix(drop(crossprod(a,x)),ne,p,byrow=TRUE)-outer(frac,drop(crossprod(aj,xj))))*inv
     wa<-a*(w0*sum(inv));wa[j]<-wa[j]-aj*(w0*sum(inv*frac))
     info<-info+crossprod(x,wa*x)-w0*crossprod(mu)
     v<-outer(a,w0*drop(crossprod(inv,mu)))-wa*x
     v[j,]<-v[j,,drop=FALSE]-outer(aj,w0*drop(crossprod(inv*frac,mu)))+w[j]*sweep(xj,2,colMeans(mu))
     U[i,]<-U[i,,drop=FALSE]+v
    }
    g<-colSums(U);M<-solve(info);inc<-M%*%g
    if(max(abs(inc))<1e-8)break
    b<-b+drop(inc)
   }
   stopifnot(it<15)
   se<-sqrt(diag(M%*%crossprod(U)%*%M))/sc;b<-b/sc
   if(!weighted){

    stopifnot(max(abs(b-coef(f)))<1e-6,max(abs(se-sqrt(diag(vcov(f)))))<1e-6)
   }
   j<-if(ex=="Q")paste0("QQ",2:4) else ex
   data.frame(scenario="IPCW",term=j,HR=exp(b[j]),lower=exp(b[j]-qnorm(.975)*se[j]),upper=exp(b[j]+qnorm(.975)*se[j]),p=2*pnorm(-abs(b[j]/se[j])),logHR=b[j],se=se[j])
  }

  estimates <- lapply(exposures,function(ex) {
    invisible(runfit(ex,FALSE))
    runfit(ex,TRUE)
  })
  write_result(do.call(rbind,estimates),"S7")
  write_result(diagw,"weight_diagnostics")
}
