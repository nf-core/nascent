# Redirect only Baum–Welch in a local copy. Leave the installed package alone.
arm <- Sys.getenv("GAMMA_ARM")
dll <- dyn.load(paste0(arm, ".so"))
detect <- groHMM::detectTranscripts
steps <- as.list(body(detect))
native <- which(vapply(steps, function(x) {
  is.call(x) && identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name("BWem"))
}, logical(1)))
stopifnot(length(native) == 1L, identical(steps[[native]][[3]][[1]], as.name(".Call")),
          identical(steps[[native]][[3]][[2]], "RBaumWelchEM"))
steps[[native]][[3]]$PACKAGE <- dll[["name"]]
body(detect) <- as.call(steps)

detectTranscripts <- function(...) {
  start <- proc.time()
  result <- detect(...)
  elapsed <- proc.time() - start
  rss <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
  writeLines(
    sprintf(
      "%s\t%.3f\t%.3f\t%s", arm, elapsed[3], sum(elapsed[1:2]),
      strsplit(rss, "[[:space:]]+")[[1]][2]
    ),
    paste0(arm, ".metrics")
  )
  saveRDS(result, paste0(arm, ".rds"), compress = FALSE)
  result
}
source(Sys.getenv("GROHMM_SCRIPT"))
