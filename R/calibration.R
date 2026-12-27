# Cox risk calibration by fixed decile with bootstrap optimism correction.
calibration <- function(d) {
  set.seed(42)
  years <- 1:12; horizons <- years*365.25
  # A fixed score-only Cox model supplies absolute event probabilities.
  # Ten fixed score strata are used for grouped Kaplan-Meier calibration.
  cuts <- quantile(d$METS_VF,seq(0,1,.1));cuts[c(1,11)]<-c(-Inf,Inf)
  d$group <- cut(d$METS_VF,cuts,labels=FALSE,include.lowest=TRUE)
  fitmodel <- function(dat) coxph(Surv(followup_days,outcome)~METS_VF,data=dat)
  predict_risk <- function(f,dat) {
   bh <- basehaz(f,centered=TRUE)
   H <- approx(c(0,bh$time),c(0,bh$hazard),xout=horizons,method='constant',rule=2)$y
   outer(exp(predict(f,newdata=dat,type='lp')),H,function(a,b) 1-exp(-a*b))
  }
  observed <- function(dat) {
   ans <- array(NA_real_,c(10,length(years),3))
   for(g in 1:10) {
    z<-dat[dat$group==g,]
    s<-summary(survfit(Surv(followup_days,outcome)~1,data=z),times=horizons,extend=TRUE)
    ans[g,,1]<-1-s$surv;ans[g,,2]<-1-s$upper;ans[g,,3]<-1-s$lower
    unsupported <- horizons > max(z$followup_days) & s$surv > 0
    ans[g,unsupported,] <- NA_real_
   }
   ans
  }
  f <- fitmodel(d);pred <- predict_risk(f,d);obs <- observed(d)
  x <- sapply(seq_along(years),function(j)tapply(pred[,j],d$group,mean))
  grid <- seq(.01,.99,length.out=99)
  interp <- function(xx,yy) approx(xx,yy,xout=grid,rule=1,ties=mean)$y
  apparent <- sapply(seq_along(years),function(j)interp(x[,j],obs[,j,1]))
  write.csv(data.frame(year=years,meanrisk=colMeans(pred),overall_KM=1-summary(survfit(Surv(followup_days,outcome)~1,d),times=horizons)$surv),file.path(out,"overall.csv"),row.names=FALSE)
  B <- 1000L; optimism<-array(NA_real_,c(99,length(years),B));valid<-0L
  for(b in seq_len(B)) {
   idx<-sample.int(nrow(d),replace=TRUE);db<-d[idx,]
   fb<-try(fitmodel(db),silent=TRUE)
   if(inherits(fb,'try-error') || any(!is.finite(coef(fb))))next
   pb<-predict_risk(fb,db);pt<-predict_risk(fb,d);ob<-observed(db)
   for(j in seq_along(years)) {
    xb<-tapply(pb[,j],db$group,mean);xt<-tapply(pt[,j],d$group,mean)
    optimism[,j,b]<-interp(xb,ob[,j,1])-interp(xt,obs[,j,1])
   }
   valid<-valid+1L
   if(b%%100==0)cat('Bootstrap',b,'/',B,'\n')
  }
  correction<-apply(optimism,c(1,2),mean,na.rm=TRUE)
  support<-apply(is.finite(optimism),c(1,2),sum)
  corrected<-apparent-correction
  corrected[support<500]<-NA_real_
  points<-do.call(rbind,lapply(seq_along(years),function(j)data.frame(year=years[j],group=1:10,predicted=x[,j],observed=obs[,j,1],lower=obs[,j,2],upper=obs[,j,3])))
  curves<-do.call(rbind,lapply(seq_along(years),function(j)data.frame(year=years[j],predicted=grid,apparent=apparent[,j],corrected=corrected[,j],valid_bootstrap=support[,j])))
  write.csv(points,file.path(out,'calibration12_points.csv'),row.names=FALSE)
  write.csv(curves,file.path(out,'calibration12_curves.csv'),row.names=FALSE)
}

# IPCW Brier score and complementary log-log calibration slope.
calibration_metrics <- function(d) {
  set.seed(42)
  years=1:12;h=years*365.25
  wfun=function(a){
   t=a$followup_days;e=a$outcome
   u=sort(unique(t));ix=match(t,u)
   g=cumprod(1-tabulate(ix[e==0],length(u))/rev(cumsum(rev(tabulate(ix)))))
   gc=c(1,g)[ix];gh=c(1,g)[1+findInterval(h,u)]
   stopifnot(all(gh>0))
   Y=outer(t,h,"<=")*e
   W=Y/gc+sweep(outer(t,h,">"),2,gh,"/")
   list(Y=Y,W=W)
  }
  model=function(a){
   m=coxph(Surv(followup_days,outcome)~METS_VF,data=a)
   b=basehaz(m)
   H=c(0,b$hazard)[1+findInterval(h,b$time)]
   list(beta=unname(coef(m)),x=unname(m$means),H=H)
  }
  evalfit=function(m,a,v){
   lp=(a$METS_VF-m$x)*m$beta
   P=1-exp(-outer(exp(lp),m$H))
   colMeans(v$W*(v$Y-P)^2)
  }
  base=model(d);v=wfun(d);score=evalfit(base,d,v)
  slope=function(a,v){
   sapply(c(1,4,8),function(j){
   ok=v$W[,j]>0
   unname(glm.fit(cbind(1,a$METS_VF[ok]-6),v$Y[ok,j],weights=v$W[ok,j],family=quasibinomial("cloglog"))$coefficients[2])
   })
  }
  s0=slope(d,v)
  res=replicate(1000,{
   a=d[sample.int(nrow(d),replace=TRUE),];m=model(a);w=wfun(a)
   train=evalfit(m,a,w);test=evalfit(m,d,v)
   s=slope(a,w)
   c(train,train-test,s/m$beta,(s-s0)/m$beta)
  })
  report=function(t,y,b,o) data.frame(year=t,apparent=y,lower=apply(b,1,quantile,.025),upper=apply(b,1,quantile,.975),corrected=y-rowMeans(o))
  write.csv(report(years,score,res[1:12,],res[13:24,]),file.path(out,"brier.csv"),row.names=F)
  write.csv(report(c(1,4,8),s0/base$beta,res[25:27,],res[28:30,]),file.path(out,"slope.csv"),row.names=F)
}
