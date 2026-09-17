# Progress reporting.
#
# A library cannot call its consumer's narration helpers, and the consumers each
# have their own (BrAPI_pipeline_for_selection routes everything through
# code/progress.R). So the package reports by signalling classed *message*
# conditions:
#
#   t3geno_note      ordinary narration          -- only when cfg$progress
#   t3geno_cache     a cache hit                  -- only when cfg$progress
#   t3geno_rebuild   WHY an expensive step reruns -- ALWAYS
#
# All three inherit from "t3geno_progress" and "message", so a consumer can
# re-route them with withCallingHandlers() (and muffle them with
# invokeRestart("muffleMessage")), and suppressMessages() silences them. With no
# handler they print like any message.
#
# A rebuild reason is deliberately NOT gated by cfg$progress: it explains why a
# step that normally takes seconds is about to take an hour, and which setting
# caused it, so it has to survive a batch run. That is the behaviour of the
# pipeline's cache_read(), kept on purpose.

.signal_msg <- function(class, text, ...) {
  cond <- structure(
    class = c(class, "t3geno_progress", "message", "condition"),
    list(message = paste0(text, "\n"), call = NULL, ...))
  message(cond)
  invisible(NULL)
}

.note <- function(cfg, ...) {
  if (isTRUE(cfg$progress)) .signal_msg("t3geno_note", paste0(...))
  invisible(NULL)
}

.note_cache <- function(cfg, path, what = NULL) {
  if (isTRUE(cfg$progress)) {
    .signal_msg("t3geno_cache",
                paste0("  using cached ", what %||% basename(path)),
                path = path)
  }
  invisible(NULL)
}

.note_rebuild <- function(path, reasons) {
  .signal_msg("t3geno_rebuild",
              paste0(basename(path), " -- rebuilding\n",
                     paste0("    ", reasons, collapse = "\n")),
              path = path, reasons = reasons)
}

# Progress bars. cli ties a bar to the frame that created it, so the bar must be
# created with .envir = the caller's frame (the loop that ticks it), or it
# vanishes the moment this helper returns.
.pb_start <- function(cfg, total, label, .envir = parent.frame()) {
  if (!isTRUE(cfg$progress) || total < 1) return(NULL)
  cli::cli_progress_bar(label, total = total, .envir = .envir)
}

.pb_tick <- function(id, inc = 1, .envir = parent.frame()) {
  if (!is.null(id)) cli::cli_progress_update(id = id, inc = inc, .envir = .envir)
  invisible(NULL)
}

.pb_done <- function(id, .envir = parent.frame()) {
  if (!is.null(id)) cli::cli_progress_done(id = id, .envir = .envir)
  invisible(NULL)
}

.fmt_bytes <- function(n) {
  if (!is.finite(n)) return("? B")
  u <- c("B", "KB", "MB", "GB", "TB")
  i <- if (n > 0) min(length(u), floor(log(n, 1024)) + 1) else 1
  sprintf("%.1f %s", n / 1024^(i - 1), u[i])
}
