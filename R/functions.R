# Shared model specifications and output helpers.
write_result <- function(x, name) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names=FALSE, na="")
}

m1 <- c("age","sex","BMI","height_m","FPG")
m2 <- c(m1,"ALT","AST")
m3 <- c(m2,"SBP","DBP","TG","HDL_C","TC","HbA1c","UA50")
models <- list(M1=m1,M2=m2,M3=m3)
markers <- c("METS_VF","VAI","BMI","WC","WHtR")
increments <- c(METS_VF=1,age=10,sex=1,Height=10,WEIGHT=5,BMI=1,WC=5,FPG=1,
                HbA1c=1,ALT=10,AST=10,SBP=10,DBP=10,TG=1,HDL_C=.1,TC=1,
                LDL_C=1,UA=50,VAI=1,WHtR=.1)
exposures <- c("METS_VF","Q","Qmedian")
exposure_terms <- function(x) if (x == "Q") paste0("QQ",2:4) else x

prepare_cohort <- function(d) {
  required <- c(names(increments),"outcome","followup_days")
  stopifnot(all(required %in% names(d)),all(vapply(d[required],is.numeric,logical(1))),
            all(is.finite(as.matrix(d[required]))),all(d$sex %in% 0:1),
            all(d$outcome %in% 0:1), all(d$followup_days > 0))
  d$height_m <- d$Height/100
  d$UA50 <- d$UA/50
  d$Q <- cut(d$METS_VF,quantile(d$METS_VF,0:4/4),include.lowest=TRUE,labels=paste0("Q",1:4))
  d$Qmedian <- ave(d$METS_VF,d$Q,FUN=median)
  d
}

# Two nonlinear terms for a four-knot restricted cubic spline.
spline_terms <- function(x, k) {
  stopifnot(length(k)==4, all(diff(k)>0))
  basis <- function(j) {
    tail1 <- pmax(x-k[3],0)^3*(k[4]-k[j])/(k[4]-k[3])
    tail2 <- pmax(x-k[4],0)^3*(k[3]-k[j])/(k[4]-k[3])
    (pmax(x-k[j],0)^3-tail1+tail2)/(k[4]-k[1])^2
  }
  cbind(rcs1=basis(1),rcs2=basis(2))
}

hr_table <- function(beta,se,terms,n,events) {
  b <- beta[terms]
  s <- se[terms]
  stopifnot(all(is.finite(b)),all(is.finite(s)),all(s>0))
  data.frame(term=terms,n=n,events=events,HR=exp(b),lower=exp(b-qnorm(.975)*s),
             upper=exp(b+qnorm(.975)*s),p=2*pnorm(-abs(b/s)),row.names=NULL)
}

# Fit all three encodings of METS-VF to the same rows.
cox_models <- function(d, sets=models, diagnostics=FALSE) {
  rows <- tests <- NULL
  for (m in names(sets)) for (ex in exposures) {
    form <- reformulate(c(ex,sets[[m]]),"Surv(followup_days,outcome)")
    fit <- coxph(form,d,ties="efron",x=TRUE,na.action=na.fail)
    r <- hr_table(coef(fit),sqrt(diag(vcov(fit))),exposure_terms(ex),fit$n,fit$nevent)
    rows <- rbind(rows,data.frame(model=m,exposure=ex,r))
    if (diagnostics) {
      a <- cox.zph(fit)$table
      tests <- rbind(tests,data.frame(model=m,exposure=ex,term=rownames(a),a,row.names=NULL))
    }
  }
  if (diagnostics) write_result(tests,"PH_tests")
  rows
}


run_python <- function(task, input) {
  command <- Sys.getenv("PYTHON",unset="python")
  status <- system2(command,c("Python/discrimination.py",task,shQuote(input),shQuote(out)))
  if (status != 0L) stop("Python analysis failed: ",task)
}

# Transfer the survey design and five scores without participant identifiers.
survey_discrimination <- function(frame) {
  file <- tempfile(fileext=".csv")
  on.exit(unlink(file),add=TRUE)
  frame$nafld_eligible <- as.integer(frame$nafld_eligible)
  # Preserve floating-point ties in the rank comparisons.
  for (v in c("weight","METS_VF","waist","BMI","WHtR","VAI")) {
    frame[[v]] <- ifelse(is.na(frame[[v]]),NA_character_,sprintf("%.17g",frame[[v]]))
  }
  write.csv(frame,file,row.names=FALSE)
  run_python("nhanes",file)
}
