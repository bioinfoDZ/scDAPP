# Parallel workers.

# A port for a new set of workers. parallel and BiocParallel take a random one from 11000 to 11999 and only
# test whether they can open it. That also works next to a program that listens on this computer only, such
# as Ollama on 11434. The workers then connect to that program, and both sides wait forever. So a port is
# only used if nothing answers on it. The random numbers of the session are left alone.
.free_port <- function() {
  first <- (Sys.getpid() + as.numeric(Sys.time()) * 1000) %% 1000
  for (port in 11000L + as.integer((first + 0:999) %% 1000)) {
    answers <- suppressWarnings(tryCatch({
      close(socketConnection("127.0.0.1", port, timeout = 1L))
      TRUE
    }, error = function(e) FALSE))
    if (!answers) return(port)
  }
  stop("No free port from 11000 to 11999 for parallel workers.", call. = FALSE)
}

# As parallel::makeCluster(). Another R session can take the port first, so it tries a few times.
.make_cluster <- function(workers, ...) {
  for (attempt in 1:4) {
    cl <- tryCatch(parallel::makeCluster(workers, port = .free_port(), ...), error = function(e) e)
    if (!inherits(cl, "error")) return(cl)
  }
  stop("The parallel workers did not start: ", conditionMessage(cl), call. = FALSE)
}

# Workers for Dream, which uses BiocParallel. Start them with bpstart() to use them for all clusters.
.dream_bpparam <- function(workernum) {
  workernum <- as.integer(workernum)[1]
  if (is.na(workernum) || workernum <= 1L) {
    return(BiocParallel::SerialParam())
  }
  # Without the options of this session. While a report is rendered, one of them (rlang_trace_top_env)
  # is the environment of the report, and every worker would get a copy of all its Seurat objects.
  BiocParallel::SnowParam(workers = workernum, exportglobals = FALSE, manager.port = .free_port())
}
