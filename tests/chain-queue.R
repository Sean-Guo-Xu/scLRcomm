library(scLRcomm)

# Exercise a 32-slot queue without starting any processes. Finish work out of
# order, always returning the highest-numbered occupied slot first.
simulate_queue <- function(n, chains, limit, workers, fail = "") {
  groups <- paste0("g", seq_len(n))
  running <- vector("list", workers)
  launches <- character()
  done <- integer()
  peak <- 0L
  send <- function(node, i, chain, files = NULL) {
    stopifnot(is.null(running[[node]]))
    if (chain == 0L) {
      stopifnot(identical(files, paste(i, seq_len(chains))), !i %in% done)
    } else {
      launches <<- c(launches, paste(i, chain))
    }
    running[[node]] <<- c(i, chain)
    live <- Filter(Negate(is.null), running)
    sampling <- Filter(function(x) x[2] > 0L, live)
    peak <<- max(peak, length(sampling))
    stopifnot(all(tabulate(vapply(sampling, function(x) x[1L], integer(1)), n) <= limit))
  }
  receive <- function() {
    node <- max(which(lengths(running) > 0L))
    tag <- running[[node]]
    running[node] <<- list(NULL)
    value <- paste(tag, collapse = " ")
    list(node = node, value = list(tag = tag, success = value != fail, value = value))
  }
  finish <- function(i, fit) {
    stopifnot(identical(fit, paste(i, 0L)), !i %in% done)
    done <<- c(done, i)
  }
  err <- tryCatch(scLRcomm:::dispatch_chain_queue(groups, chains, limit, workers,
                                                   send, receive, finish),
                  error = conditionMessage)
  stopifnot(!any(lengths(running)), !anyDuplicated(launches))
  list(launches = launches, done = done, peak = peak, error = err)
}

full <- simulate_queue(24L, 4L, 4L, 32L)
stopifnot(is.null(full$error), full$peak == 32L, identical(sort(full$done), 1:24),
          identical(full$launches, paste(rep(1:24, each = 4L), 1:4)))
capped <- simulate_queue(4L, 4L, 2L, 5L)
stopifnot(is.null(capped$error), capped$peak == 5L, length(capped$launches) == 16L,
          identical(capped$launches[1:5], c("1 1", "1 2", "2 1", "2 2", "3 1")))
# A failed chain or failed recovery cannot commit a partial group, and other
# groups still get their own complete chains and recovery.
for (stage in c("1 2", "1 0")) {
  bad <- simulate_queue(3L, 4L, 2L, 2L, stage)
  stopifnot(identical(sort(bad$done), 2:3), grepl("Group g1", bad$error, fixed = TRUE))
}

# CmdStanR labels a one-chain process "Chain 1" even when its actual ID is 3.
# Keep the sampler's output untouched and pass the correct ID and group seed.
config <- list(method = "mcmc", algorithm = "nuts", chains = 4L, parallel_chains = 4L,
               threads_per_chain = 2L, seed = 7L)
mock <- list(sample = function(data, chain_ids, chains, parallel_chains, seed,
                                threads_per_chain, output_dir, output_basename,
                                refresh, show_messages, ...) {
  stopifnot(identical(chains, 1L), identical(parallel_chains, 1L), identical(chain_ids, 3L),
            identical(seed, 19L), identical(threads_per_chain, 2L), identical(refresh, interval),
            identical(show_messages, interval > 0L), sink.number() == depth)
  if (show_messages) cat("Chain 1 Iteration: 100 / 1500\n")
  message("Chain 1 sampler message")
  csv <- file.path(output_dir, paste0(output_basename, "-", chain_ids, ".csv"))
  writeLines("lp__,energy__,treedepth__,divergent__", csv)
  list(output_files = function() csv, return_codes = function() 0L)
})
work <- tempfile("test-queue-")
stopifnot(dir.create(work))
task <- list(path = work, group = "g7", chain = 3L, seed = 19L)
for (interval in c(0L, 100L)) {
  config$refresh <- interval
  runner <- scLRcomm:::batch_chain_runner(config, NULL)
  environment(runner)$model <- mock
  messages <- capture.output({
    output <- capture.output({
      depth <- sink.number()
      csv <- runner(task)
    })
  }, type = "message")
  expected <- if (interval > 0L) "Chain 1 Iteration: 100 / 1500" else character()
  stopifnot(identical(output, expected), identical(messages, "Chain 1 sampler message"))
}
stopifnot(!scLRcomm:::complete_chain_file(csv))
cat("# 1.0 seconds (Total)\n", file = csv, append = TRUE)
stopifnot(scLRcomm:::complete_chain_file(csv))
unlink(work, recursive = TRUE)
