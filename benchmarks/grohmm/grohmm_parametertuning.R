#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(argparse))
suppressPackageStartupMessages(library(groHMM))

parser <- ArgumentParser(description = "Fit and evaluate one groHMM parameter pair")
parser$add_argument("--prepared", required = TRUE, help = "RDS from grohmm_prepare.R")
parser$add_argument("-l", "--ltprobb", type = "integer", default = -200)
parser$add_argument("-u", "--uts", type = "integer", default = 5)
parser$add_argument("-p", "--outprefix", default = "grohmm")
parser$add_argument("-o", "--outdir", default = "./")
parser$add_argument("-c", "--cores", type = "integer", default = 1)
args <- parser$parse_args()

options(mc.cores = getCores(args$cores))
inputs <- readRDS(args$prepared)
hmm <- detectTranscripts(
  Fp = inputs$fp,
  Fm = inputs$fm,
  reads = NULL,
  LtProbB = args$ltprobb,
  UTS = args$uts
)
e <- evaluateHMMInAnnotations(hmm$transcripts, inputs$consensus)
eval_metrics <- as.data.frame(e$eval)
if (is.list(eval_metrics[[1]])) {
  eval_metrics <- as.data.frame(t(sapply(e$eval, unlist)))
}

tune <- data.frame(LtProbB = args$ltprobb, UTS = args$uts)
write.csv(
  cbind(tune, eval_metrics),
  file = file.path(args$outdir, paste0(args$outprefix, ".tuning.csv")),
  row.names = FALSE
)
