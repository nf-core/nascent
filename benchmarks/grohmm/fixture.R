arm <- commandArgs(TRUE)[1]
dll <- dyn.load(paste0(arm, '.so'))
em <- getNativeSymbolInfo('RBaumWelchEM', dll)
run <- function(uts, lt) {
  x <- list(rep(c(1,1,2,1,7,14,35,12,1,1,1), 25),
            c(rep(1, 17), 1.5, 4096, 4097, rep(c(4,3,1,1), 31)))
  .Call(em, 2L, x, 1L, c('dgamma','dgamma'),
        list(c(uts,1/uts,-1), c(0.5,10,-1)),
        list(c(log(1-exp(-5)),-5), c(lt,log(1-exp(lt)))),
        c(0,-Inf), 0.1, c(1L,0L), c(0L,1L), 1L, 1L)
}
fits <- list(run(30,-150), run(5,-100), run(30,-150))
stopifnot(identical(fits[[1]],fits[[3]]), all(is.finite(unlist(fits))))
saveRDS(fits, paste0(arm,'.rds'), compress=FALSE)
