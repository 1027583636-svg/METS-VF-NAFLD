# Run from the repository root: Rscript --vanilla R/analysis.R nhanes
suppressPackageStartupMessages(library(survival))
args <- commandArgs(trailingOnly=TRUE)
target <- if (length(args)) args[1] else "all"
if (!target %in% c("cohort","sensitivity","nhanes","all")) {
  stop("Choose cohort, sensitivity, nhanes or all.")
}
root <- Sys.getenv("METS_DATA",unset="data")
out <- Sys.getenv("METS_RESULTS",unset="results")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(stringsAsFactors=FALSE)
source("R/functions.R")
source("R/cohort.R")
source("R/sensitivity.R")
source("R/calibration.R")
source("R/nhanes.R")

if (target %in% c("cohort","sensitivity","all")) {
  input <- file.path(root,"cohort.csv")
  if (!file.exists(input)) stop("Cohort file required. See README.md for the variable list.")
  variables <- c(names(increments),"outcome","followup_days","lastneg","entry_days",
                 "anniversary_days","event_BMI","event_WC","event_FPG","event_HbA1c",
                 "event_SBP","event_DBP","event_TG","event_HDL_C")
  header <- names(read.csv(input,nrows=0))
  fields <- ifelse(header %in% variables,"numeric","NULL")
  d <- prepare_cohort(read.csv(input,colClasses=fields,na.strings=c("","NA")))
  if (target %in% c("cohort","all")) {
    message("Cohort: regression and discrimination")
    baseline(d)
    associations(d)
    subgroups(d)
    time_varying(d)
    splines_cohort(d)
    ordinary_roc(d)
    run_python("cohort",input)
    message("Cohort: calibration")
    calibration(d)
    calibration_metrics(d)
  }
  if (target %in% c("sensitivity","all")) {
    stopifnot(all(variables %in% names(d)))
    message("Cohort: sensitivity analyses")
    sensitivity(d)
  }
}
if (target %in% c("nhanes","all")) {
  suppressPackageStartupMessages(library(survey))
  frames <- lapply(c("2017_2020","2021_2023"),function(period) {
    message("NHANES: ",period)
    frame <- analyse_survey(read_cycle(file.path(root,"nhanes"),period),period)
    frame$period <- period
    frame
  })
  survey_discrimination(do.call(rbind,frames))
}
message("Analysis complete.")
