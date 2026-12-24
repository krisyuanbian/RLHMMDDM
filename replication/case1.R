# One replicate per process. Run from the repository root after installation.
# Optional first command-line argument is the number of subject bootstraps.
# With no argument this is the 50-bootstrap paper workflow.
library(RLHMMDDM)
args <- commandArgs(trailingOnly = TRUE)
K <- if (length(args)) as.integer(args[1L]) else 50L
id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
engine <- match.arg(Sys.getenv("RLHMMDDM_ENGINE", "numeric"), c("numeric","analytic"))
maxit <- as.integer(Sys.getenv("RLHMMDDM_MAXIT","100"))
stopifnot(is.finite(maxit), maxit >= 1L)
save_gamma <- identical(Sys.getenv("RLHMMDDM_SAVE_GAMMA","0"),"1")
stopifnot(is.finite(id), id > 0L, is.finite(K), K >= 0L)
out <- Sys.getenv("RLHMMDDM_OUT","out")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dest <- file.path(out, sprintf("case1_%s_%03d.rds",engine,id))
if (file.exists(dest)) stop("Output already exists. Choose a new RLHMMDDM_OUT.")
set.seed(1234L + id)
dat <- simulate_rlhmmddm(n = 100L, trials = 100L)
fit <- function(d) fit_rlhmmddm(d, engine = engine, cores = 1L, maxit = maxit)
res <- fit(dat)
n <- nrow(dat$T_mat)
boot <- matrix(NA_real_, K, length(coef(res)), dimnames = list(NULL,names(coef(res))))
status <- flags <- character(K)
indices <- matrix(NA_integer_,K,n)
if (save_gamma) gamma <- vector("list", K)
for (b in seq_len(K)) {
  set.seed(626780 + 100000 * id + 111 * b)
  ix <- sample.int(n,n,replace = TRUE)
  indices[b,] <- ix
  sample_data <- lapply(dat,function(x) if (is.matrix(x)) x[ix,,drop=FALSE] else x[ix])
  fit_b <- tryCatch(fit(sample_data),error = identity)
  if (inherits(fit_b,"error")) {
    status[b] <- conditionMessage(fit_b)
  } else {
    status[b] <- if(fit_b$df==res$df) fit_b$status else "covariate variation lost"
    flags[b] <- paste(diagnostics(fit_b)$flags,collapse=", ")
    if (status[b]=="converged") {
      boot[b,] <- coef(fit_b)
      if (save_gamma) gamma[[b]] <- fit_b$engaged
    }
  }
  message(sprintf("Bootstrap %d of %d   %s",b,K,status[b]))
}
output <- list(replicate = id, seed = 1234L+id, engine = engine, maxit = maxit, fit = res,
               true_states=dat$U_mat, X=dat$X, indices=indices, flags=flags,
               successful=sum(status=="converged"), valid=status=="converged",
               boot = boot, status = status, gamma = if (save_gamma) gamma else NULL,
               versions = utils::sessionInfo())
tmp <- tempfile(tmpdir = out, fileext = ".rds")
saveRDS(output,tmp)
if (!file.rename(tmp,dest)) stop("Cannot move completed results from ",tmp)
message("Saved ",dest)
