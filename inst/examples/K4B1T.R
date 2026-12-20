# K4B1T. A small software check with separate primary and null simulations.
suppressPackageStartupMessages(library(SparseStrataSim))
mkstrategy <- function(r,fs,three,first) {
  switch(r,
    R0=strategy_unstratified("R0"),
    R1=strategy_full("R1"),
    R2=if (three) strategy_collapse(tail(fs,1),list(L0="0",L12=c("1","2")),name="R2") else strategy_full("R2"),
    R3=strategy_pool_sparse(5L,"R3"),
    R4=strategy_remove_order(if(first) c("A","D","B","C") else rev(fs), cutoff=5L, name="R4"),
    R4F=strategy_remove_order(fs,cutoff=5L,name="R4F"),
    R5=strategy_partial_cross("D","2",combine_common=TRUE,name="R5"))
}
ns <- as.integer(Sys.getenv("N_SIM","5"))
fs <- LETTERS[1:5]
p <- list(c(.8,.2),c(.75,.25),c(.70,.30),c(.65,.35),c(.50,.30,.20))
fac <- setNames(lapply(seq_along(fs),function(i)
  make_factor(fs[i],prevalence=p[[i]],role="prognostic",prognostic_hr=1.5^(seq_along(p[[i]])-1))),fs)
st <- lapply(c("R0","R1","R2","R3","R4","R4F"),function(r) mkstrategy(r,fs,TRUE,FALSE))
sim <- run_sparse_strata_sim(factors=fac,strategies=st,n_total=600L,
     event_targets=c(IA=200L,FA=400L),treatment_hr=.70,
     accrual=make_accrual_model("custom",enrollment_times=rep(0,600)),
     event_model=make_event_model("weibull",median_months=5*log(2)^(1/1.5),shape=1.5),
     censoring=make_censoring_model(dropout_rate=.05,dropout_time_months=1),
     n_sim=ns,block_size=4L,seed=20261216L,one_sided_alpha=.025,
     small_event_cutoff=5L,cores=1L,patient_output="none",output="full",verbose=FALSE)
stopifnot(nrow(sim$summary_full) == 12L,
          all(sim$summary_full$n_reps == ns),
          all(sim$summary_full$n_null_reps == ns),
          all(sim$raw$total_events == ifelse(sim$raw$look == "IA", 200L, 400L)),
          all(sim$null_raw$total_events == ifelse(sim$null_raw$look == "IA", 200L, 400L)))
print(sim$summary_full[,c("look","strategy","power","type1_error","mean_hr",
                           "effective_information_ratio","failure_rate")])
