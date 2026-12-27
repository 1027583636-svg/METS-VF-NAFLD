# Two independent survey periods. Keep the fasting-subsample design intact.
read_cycle <- function(folder, period) {
  first <- period == "2017_2020"
  module <- function(key) {
    name <- if (first) paste0("P_", key) else paste0(key, "_L")
    file <- file.path(folder, period, paste0(name, ".xpt"))
    if (!file.exists(file)) stop("Missing NHANES module: ", name)
    x <- foreign::read.xport(file)
    names(x) <- toupper(names(x))
    x
  }
  demographics <- module("DEMO")
  linked <- function(key) {
    x <- module(key)
    stopifnot(!anyDuplicated(x$SEQN))
    x[match(demographics$SEQN, x$SEQN), ]
  }
  b <- linked("BMX")
  l <- linked("LUX")
  g <- linked("GLU")
  lip <- linked("TRIGLY")
  bio <- linked("BIOPRO")
  bp <- linked("BPXO")
  a <- linked("ALQ")
  med <- linked("MCQ")
  hcv <- linked("HEPC")
  rx <- module("RXQ_RX")
  use <- if ("RXDUSE" %in% names(rx)) rx$RXDUSE else rx$RXQ033
  keep <- !is.na(use)
  stopifnot(length(use) == nrow(rx),
            !anyDuplicated(unique(data.frame(id=rx$SEQN[keep], use=use[keep]))$id))
  rxuse <- use[keep][match(demographics$SEQN, rx$SEQN[keep])]
  blood_pressure <- function(prefix) rowMeans(bp[paste0(prefix, 1:3)], na.rm=TRUE)
  tg <- if (first) lip$LBXTR else -12.19 + 0.9785 * lip$LBXTLG
  hdl <- linked("HDL")$LBDHDD
  d <- data.frame(age=demographics$RIDAGEYR, male=as.integer(demographics$RIAGENDR == 1),
                  strata=demographics$SDMVSTRA, psu=demographics$SDMVPSU,
                  weight=if (first) g$WTSAFPRP else g$WTSAF2YR,
                  height=b$BMXHT, kg=b$BMXWT, BMI=b$BMXBMI, waist=b$BMXWAIST,
                  cap=l$LUXCAPM, glucose=g$LBXGLU/18, TG=tg/88.57, HDL=hdl/38.67,
                  ALT=bio$LBXSATSI, AST=bio$LBXSASSI, UA=bio$LBDSUASI,
                  TC=linked("TCHOL")$LBXTC, LDL_C=lip$LBDLDLSI,
                  GH=linked("GHB")$LBXGH, SBP=blood_pressure("BPXOSY"),
                  DBP=blood_pressure("BPXODI"))
  d$WHtR <- d$waist / d$height
  ir <- log(2 * g$LBXGLU + tg) * d$BMI / log(hdl)
  d$METS_VF <- 4.466 + 0.011 * log(ir)^3 + 3.239 * log(d$WHtR)^3 +
    0.319 * d$male + 0.594 * log(ifelse(d$age > 0, d$age, NA))
  d$VAI <- with(d, ifelse(male == 1,
    waist/(39.68 + 1.88 * BMI) * (TG/1.03) * (1.31/HDL),
    waist/(36.58 + 1.89 * BMI) * (TG/0.81) * (1.52/HDL)))
  d$y288 <- as.integer(d$cap >= 288)
  d$y302 <- as.integer(d$cap >= 302)

  # Convert ALQ121 categories 0 to 10 to drinking days per year.
  mid <- c(0,365,6*365/7,3.5*365/7,2*365/7,365/7,30,12,9,4.5,1.5)
  upper <- lower <- mid
  upper[c(3,4,7,9,10,11)] <- c(365,4*365/7,36,11,6,2)
  lower[c(3,4,7,9,10,11)] <- c(5*365/7,3*365/7,24,7,3,1)
  abstain <- a$ALQ111 %in% 2 | a$ALQ121 %in% 0
  conflict <- a$ALQ111 %in% 2 & (a$ALQ121 %in% 1:10 | a$ALQ130 %in% 1:15)
  weekly <- function(freq) {
    drinks <- ifelse(a$ALQ130 %in% 1:14, a$ALQ130, NA)
    grams <- freq[match(a$ALQ121, 0:10)] * drinks * 14 * 7/365
    grams[abstain] <- 0
    grams[conflict] <- NA
    grams
  }
  threshold <- ifelse(d$male == 1, 210, 140)
  hb <- linked("HEPBD")$LBDHBG
  positive <- hb %in% 1 | hcv$LBXHCR %in% 1 | hcv$LBDHCI %in% c(1,4)
  negative <- hb %in% 2 & hcv$LBDHCI %in% 2:3 & hcv$LBXHCR %in% 2:3
  hist <- ifelse(d$age >= 20, med$MCQ160L, med$MCQ500)
  other <- with(med, MCQ510D %in% 4 | MCQ510E %in% 5 | MCQ510F %in% 6)
  known <- with(med, MCQ510A %in% 1 | MCQ510B %in% 2 | MCQ510C %in% 3)
  history_ok <- (hist %in% 2 | (hist %in% 1 & known)) & !other
  rules <- list(all=rep(TRUE,nrow(d)), adult=d$age >= 18,
                elastography=l$LUAXSTAT %in% 1 & is.finite(d$cap),
                score=complete.cases(d[c("age","male","BMI","height","waist","glucose","TG","HDL")]),
                fasting=d$weight > 0, alcohol_known=is.finite(weekly(mid)),
                alcohol_limit=weekly(mid) < threshold, viral_screen=!positive,
                viral_status=negative, other_liver=!other, history=history_ok)
  flow <- Reduce("&", lapply(rules, function(z) z %in% TRUE), accumulate=TRUE)
  counts <- vapply(flow, sum, numeric(1))
  write_result(data.frame(step=names(rules), excluded=c(0,-diff(counts)), remaining=counts),
               paste0("S3_",period))
  d$nafld_eligible <- flow[[length(flow)]]
  population <- flow[[5]] & negative & history_ok
  d$strict_frequency_eligible <- population & ((weekly(upper) < threshold) %in% TRUE)
  d$low_frequency_eligible <- population & ((weekly(lower) < threshold) %in% TRUE)
  d$abstainer_eligible <- population & abstain & !conflict
  d$no_rx_eligible <- d$nafld_eligible & rxuse %in% 2
  d$no_heavy_history_eligible <- d$nafld_eligible & (a$ALQ111 %in% 2 | a$ALQ151 %in% 2)
  d
}

weighted_quantile <- function(x, w, p) {
  idx <- order(x)
  cw <- cumsum(w[idx])/sum(w[idx])
  vapply(p, function(q) x[idx][which(cw >= q)[1]], numeric(1))
}

analyse_survey <- function(d, period) {
  options(survey.lonely.psu="adjust", survey.adjust.domain.lonely=TRUE)
  d$male <- factor(d$male, levels=0:1)
  d$height_m <- d$height/100
  d$UA50 <- d$UA/50
  d <- subset(d, is.finite(weight) & weight > 0 & is.finite(strata) & is.finite(psu))
  full <- svydesign(ids=~psu, strata=~strata, weights=~weight, nest=TRUE, data=d)
  des <- subset(full, nafld_eligible)
  pop <- des$variables
  breaks <- weighted_quantile(pop$METS_VF,pop$weight,c(.25,.5,.75))
  des <- update(des, q4=cut(METS_VF,c(-Inf,breaks,Inf),labels=paste0("Q",1:4)))
  save_period <- function(x, label) write_result(x,paste0(label,"_",period))
  measures <- c("METS_VF","age","height_m","kg","BMI","waist","glucose","GH",
                "ALT","AST","SBP","DBP","TG","HDL","TC","LDL_C","UA","VAI","WHtR","cap")
  summary_rows <- sex_rows <- prevalence <- NULL
  for (status in 0:1) {
    z <- pop[pop$y288 == status, ]
    for (v in measures) {
      x <- z[[v]]
      valid <- is.finite(x)
      if (v == "TC") x <- x * .02586
      q <- weighted_quantile(x[valid],z$weight[valid],c(.25,.5,.75))
      summary_rows <- rbind(summary_rows,data.frame(status,v,n=sum(valid),q25=q[1],median=q[2],q75=q[3]))
    }
    for (sex in 0:1) {
      flag <- z$male == sex
      sex_rows <- rbind(sex_rows,data.frame(status,sex,n=sum(flag),percent=100*weighted.mean(flag,z$weight)))
    }
  }
  save_period(summary_rows,"T5")
  save_period(sex_rows,"T5_sex")
  for (lev in levels(des$variables$q4)) {
    domain <- des[des$variables$q4 == lev, ]
    est <- svymean(~y288,domain)
    prevalence <- rbind(prevalence,data.frame(group=lev,n=nrow(domain$variables),
      cases=sum(domain$variables$y288),percent=100*unname(coef(est)[1]),se=100*SE(est)[1],
      cut1=breaks[1],cut2=breaks[2],cut3=breaks[3]))
  }
  save_period(prevalence,"T6_prevalence")
  m1 <- c("age","male","BMI","height_m","glucose")
  m2 <- c(m1,"ALT","AST")
  models <- list(m1,m2,c(m2,"SBP","DBP","TG","HDL","TC","GH","UA50"))
  flags <- c("nafld_eligible","nafld_eligible","strict_frequency_eligible",
             "low_frequency_eligible","abstainer_eligible","no_rx_eligible","no_heavy_history_eligible")
  labels <- c("Main","CAP302","Upper_alcohol","Lower_alcohol","No_alcohol","No_prescriptions","No_heavy_history")
  results <- NULL
  for (i in 0:7) {
    domain <- if (i == 0) des else full[full$variables[[flags[i]]], ]
    y <- if (i == 2) "y302" else "y288"
    needed <- c(y,"METS_VF",models[[3]])
    s <- domain[complete.cases(domain$variables[needed]), ]
    z <- s$variables
    df <- degf(s)
    n <- nrow(z)
    cases <- sum(z[[y]])
    if (i == 0) {
      w <- weights(s,"sampling")
      k <- weighted_quantile(z$METS_VF,w,c(.05,.25,.75,.95))
      ref <- weighted_quantile(z$METS_VF,w,.5)
      b <- spline_terms(z$METS_VF,k)
      s <- update(s,rcs1=b[,1],rcs2=b[,2])
    }
    for (j in if (i == 0) 1:3 else 3) {
      exposures <- if (i > 0) "METS_VF" else c("q4","METS_VF",if (j == 3) "METS_VF+rcs1+rcs2")
      for (v in exposures) {
        form <- reformulate(c(v,models[[j]]),y)
        fit <- svyglm(form,design=s,family=quasibinomial())
        stopifnot(fit$converged, nobs(fit)==n, all(is.finite(coef(fit))))
        idx <- if (v == "METS_VF") 2 else 2:4
        V <- vcov(fit)[idx,idx,drop=FALSE]
        beta <- coef(fit)[idx]
        if (startsWith(v,"METS_VF+")) {
          overall <- regTermTest(fit,~METS_VF+rcs1+rcs2,df=df,method="Wald")$p
          nonlinear <- regTermTest(fit,~rcs1+rcs2,df=df,method="Wald")$p
          save_period(data.frame(n,cases,df,ref,k5=k[1],k25=k[2],k75=k[3],k95=k[4],overall,nonlinear),"Fig7_tests")
          ends <- weighted_quantile(z$METS_VF,w,c(.025,.975))
          x <- sort(unique(c(seq(ends[1],ends[2],length.out=301),ref)))
          L <- cbind(x-ref,sweep(spline_terms(x,k),2,as.numeric(spline_terms(ref,k))))
          eta <- drop(L %*% beta)
          err <- qt(.975,df)*sqrt(rowSums((L %*% V)*L))
          save_period(data.frame(x,OR=exp(eta),lower=exp(eta-err),upper=exp(eta+err)),"Fig7")
        } else {
          se <- sqrt(diag(V))
          delta <- qt(.975,df)*se
          term <- if (i > 0) labels[i] else names(beta)
          item <- if (i > 0) "S4" else if (v == "q4") "T6" else "T7"
          results <- rbind(results,data.frame(item,model=j,term,n,cases,df,
            OR=exp(beta),lower=exp(beta-delta),upper=exp(beta+delta),
            p=2*pt(-abs(beta/se),df),row.names=NULL))
        }
      }
    }
  }
  save_period(results,"T6_T7_S4")
  d[c("strata","psu","weight","nafld_eligible","y288","METS_VF","BMI","waist","WHtR","VAI")]
}
