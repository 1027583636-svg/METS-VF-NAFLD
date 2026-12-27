# Baseline summaries, association models and ordinary ROC analysis.
baseline <- function(d) {
  cont <- sex <- NULL
  for (v in setdiff(names(increments),c("WHtR","VAI","sex"))) {
    x <- if (v=="Height") d$height_m else d[[v]]
    p <- kruskal.test(x,d$Q)$p.value
    for (g in levels(d$Q)) {
      z <- x[d$Q == g]
      cont <- rbind(cont,data.frame(variable=v,group=g,n=length(z),median=median(z),
                    q25=quantile(z,.25),q75=quantile(z,.75),p=p,row.names=NULL))
    }
  }
  for (v in c("sex","outcome")) {
    p <- chisq.test(table(d[[v]],d$Q))$p.value
    for (g in levels(d$Q)) for (level in 0:1) {
      z <- d[[v]][d$Q == g]
      sex <- rbind(sex,data.frame(variable=v,group=g,level,n=sum(z==level),
                                 percent=100*mean(z==level),p=p))
    }
  }
  write_result(cont,"T1_continuous")
  write_result(sex,"T1_counts")
  write_result(data.frame(probability=1:3/4,cutoff=quantile(d$METS_VF,1:3/4)),"T1_cutoffs")
  km <- summary(survfit(Surv(followup_days,outcome)~Q,d),censored=TRUE)
  write_result(data.frame(group=km$strata,day=km$time,risk=km$n.risk,events=km$n.event,
                          censored=km$n.censor,cumulative_hazard=-log(km$surv)),"Fig2")
  lr <- survdiff(Surv(followup_days,outcome)~Q,d)
  write_result(data.frame(chisq=lr$chisq,p=pchisq(lr$chisq,3,lower.tail=FALSE)),"logrank")
}

associations <- function(d) {
  estimates <- lapply(names(increments),function(v) {
    f <- coxph(reformulate(v,"Surv(followup_days,outcome)"),d,ties="efron")
    u <- increments[[v]]
    data.frame(increment=u,hr_table(u*coef(f),u*sqrt(diag(vcov(f))),v,f$n,f$nevent))
  })
  write_result(do.call(rbind,estimates),"S1")
  write_result(cox_models(d,diagnostics=TRUE),"T2")

  # VIFs are for the individual variables, before spline expansion.
  initial <- setdiff(names(increments),c("VAI","WHtR"))
  final <- setdiff(initial,c("WEIGHT","WC","LDL_C"))
  vif <- function(vars) {
    v <- diag(solve(cor(d[vars])))
    unname(v[initial])
  }
  write_result(data.frame(variable=initial,initial=vif(initial),final=vif(final)),"S2")
  by_model <- lapply(models,function(m) vif(c("METS_VF",sub("UA50","UA",sub("height_m","Height",m)))))
  a <- data.frame(variable=initial,by_model)
  model_order <- c("METS_VF",sub("UA50","UA",sub("height_m","Height",m3)))
  write_result(a[match(model_order,initial),],"S8")
  write_result(data.frame(VAI=vif_value(d,c("VAI",setdiff(final,"METS_VF")))),"VAI_collinearity")
}

vif_value <- function(d, vars) unname(solve(cor(d[vars]))[1,1])

splines_cohort <- function(d) {
  wald <- function(b,V) pchisq(drop(crossprod(b,solve(V,b))),length(b),lower.tail=FALSE)
  curves <- tests <- NULL
  for (m in markers) {
    vars <- switch(m, VAI=setdiff(m3,"TG"), BMI=setdiff(m3,"BMI"), m3)
    x <- d[[m]]
    k <- quantile(x,c(.05,.25,.75,.95),names=FALSE)
    ref <- median(x)
    z <- data.frame(d,score=x,spline_terms(x,k))
    form <- reformulate(c("score","rcs1","rcs2",vars),"Surv(followup_days,outcome)")
    f <- coxph(form,z,ties="efron")
    b <- coef(f)[1:3]
    V <- vcov(f)[1:3,1:3]
    tests <- rbind(tests,data.frame(marker=m,reference=ref,k5=k[1],k25=k[2],k75=k[3],k95=k[4],
                    overall=wald(b,V),nonlinear=wald(b[2:3],V[2:3,2:3])))
    grid <- sort(unique(c(seq(quantile(x,.025),quantile(x,.975),length.out=240),ref,k,
                          if (m=="METS_VF") c(5,6,6.5,7))))
    L <- cbind(grid-ref,sweep(spline_terms(grid,k),2,as.numeric(spline_terms(ref,k))))
    eta <- drop(L %*% b)
    delta <- qnorm(.975)*sqrt(pmax(0,rowSums((L %*% V)*L)))
    curves <- rbind(curves,data.frame(marker=m,value=grid,HR=exp(eta),
                    lower=exp(eta-delta),upper=exp(eta+delta)))
  }
  write_result(tests,"Fig3_S1_tests")
  write_result(curves,"Fig3_S1")
}

# Paired DeLong contrasts, giving tied scores half credit.
ordinary_roc <- function(d) {
  y <- d$outcome == 1
  components <- function(s) {
    pos <- s[y]
    neg <- s[!y]
    v <- vapply(pos,function(x) mean((neg<x)+.5*(neg==x)),numeric(1))
    w <- vapply(neg,function(x) mean((pos>x)+.5*(pos==x)),numeric(1))
    list(auc=mean(v),v=v,w=w)
  }
  stderr <- function(v,w) sqrt(var(v)/length(v)+var(w)/length(w))
  ref <- components(d$METS_VF)
  rows <- curves <- NULL
  for (m in markers) {
    score <- d[[m]]
    a <- components(score)
    delta <- qnorm(.975)*stderr(a$v,a$w)
    thr <- sort(unique(score),decreasing=TRUE)
    tp <- vapply(thr,function(t) mean(score[y]>=t),numeric(1))
    fp <- vapply(thr,function(t) mean(score[!y]>=t),numeric(1))
    k <- which.max(tp-fp)
    pred <- score >= thr[k]
    p <- if (m=="METS_VF") NA_real_ else
      2*pnorm(-abs((ref$auc-a$auc)/stderr(ref$v-a$v,ref$w-a$w)))
    rows <- rbind(rows,data.frame(marker=m,AUC=a$auc,lower=a$auc-delta,upper=a$auc+delta,
                  sensitivity=tp[k],specificity=1-fp[k],PPV=mean(y[pred]),NPV=mean(!y[!pred]),
                  threshold=thr[k],p=p))
    curves <- rbind(curves,data.frame(marker=m,fpr=c(0,fp),tpr=c(0,tp)))
  }
  rows$p_BH <- p.adjust(rows$p,"BH")
  write_result(rows,"T3")
  write_result(curves,"Fig4")
}
