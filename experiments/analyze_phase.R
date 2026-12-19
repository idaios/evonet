#!/usr/bin/env Rscript
# Idea 1 by time since the last environmental shift (shifting conditions only).
# Stats at generation g reflect a population that has spent phase = (g - T) mod T
# generations under the current optimum, +1 (the shift precedes reproduction).
# Per run: mean of population-minus-null differences in each phase bin; then
# per condition x phase: mean and 95% t-interval across runs.
# Usage: Rscript experiments/analyze_phase.R [results/grid] [T]
args <- commandArgs(trailingOnly = TRUE)
grid <- if (length(args) >= 1) args[1] else "results/grid"
TSH  <- if (length(args) >= 2) as.numeric(args[2]) else 250
BURNIN <- 1000
cond <- read.delim(file.path(grid, "conditions.tsv"), stringsAsFactors = FALSE)
cond <- cond[cond$env == "shifting", ]
rows <- list()
for (i in seq_len(nrow(cond))) {
  for (f in Sys.glob(file.path(grid, cond$condition[i], "rep*.stats.tsv"))) {
    d <- read.delim(f, na.strings = "NA")
    d <- d[d$generation >= BURNIN, ]
    d$phase <- (d$generation %% TSH) + 1
    has2 <- "neigh2_better" %in% names(d) && any(is.finite(d$neigh2_better))
    for (ph in sort(unique(d$phase))) {
      s <- d[d$phase == ph, ]
      rows[[length(rows) + 1]] <- data.frame(
        condition = cond$condition[i], N = cond$N[i], mu = cond$mu[i], recomb = cond$recomb[i],
        phase = ph,
        fit = mean(s$mean_fitness),
        d_better = mean(s$neigh_better - s$null_better, na.rm = TRUE),
        d_worse = mean(s$neigh_worse - s$null_worse, na.rm = TRUE),
        d_mean_fit = mean(s$neigh_mean_fitness - s$null_mean_fitness, na.rm = TRUE),
        pop_better = mean(s$neigh_better, na.rm = TRUE),
        null_better = mean(s$null_better, na.rm = TRUE),
        d2_better = if (has2) mean(s$neigh2_better - s$null2_better, na.rm = TRUE) else NA,
        d2_staged = if (has2) mean(s$neigh2_staged - s$null2_staged, na.rm = TRUE) else NA,
        pop2_staged = if (has2) mean(s$neigh2_staged, na.rm = TRUE) else NA,
        null2_staged = if (has2) mean(s$null2_staged, na.rm = TRUE) else NA)
    }
  }
}
r <- do.call(rbind, rows)
pt1 <- function(x) { x <- x[is.finite(x)]; if (length(x) < 2 || sd(x) == 0) NA else t.test(x)$p.value }
ci <- function(x) { x <- x[is.finite(x)]; n <- length(x); m <- mean(x)
  h <- if (n > 1) qt(0.975, n - 1) * sd(x) / sqrt(n) else NA; c(m, m - h, m + h) }
key <- unique(r[, c("condition", "N", "mu", "recomb", "phase")])
out <- do.call(rbind, lapply(seq_len(nrow(key)), function(j) {
  s <- r[r$condition == key$condition[j] & r$phase == key$phase[j], ]
  b <- ci(s$d_better); w <- ci(s$d_worse); b2 <- ci(s$d2_better); s2 <- ci(s$d2_staged)
  data.frame(key[j, ], fit = mean(s$fit), pop_better = mean(s$pop_better),
             null_better = mean(s$null_better),
             d_better = b[1], d_better_lo = b[2], d_better_hi = b[3],
             d_worse = w[1], d_worse_lo = w[2], d_worse_hi = w[3],
             d2_better = b2[1], d2_better_lo = b2[2], d2_better_hi = b2[3],
             pop2_staged = mean(s$pop2_staged), null2_staged = mean(s$null2_staged),
             d2_staged = s2[1], d2_staged_lo = s2[2], d2_staged_hi = s2[3], runs = nrow(s),
             p_better = pt1(s$d_better), p2_staged = pt1(s$d2_staged))
}))
out <- out[order(out$recomb, out$N, out$mu, out$phase), ]
# Benjamini-Hochberg over every condition x phase interval reported (review, Dec 2026)
out$q_better <- p.adjust(out$p_better, "BH")
out$q2_staged <- p.adjust(out$p2_staged, "BH")
# One test per condition: per-run mean over phases, then a t-test across runs
runs <- split(r, r$condition)
cs <- do.call(rbind, lapply(names(runs), function(cn) {
  s <- runs[[cn]]; s$run <- cumsum(c(1, diff(s$phase) < 0))
  m <- aggregate(d_better ~ run, s, mean); x <- ci(m$d_better)
  data.frame(condition = cn, N = s$N[1], mu = s$mu[1], Nmu = s$N[1] * s$mu[1], recomb = s$recomb[1],
             d_better = x[1], lo = x[2], hi = x[3], p = pt1(m$d_better), runs = nrow(m))
}))
cs$q <- p.adjust(cs$p, "BH")
cs <- cs[order(cs$recomb, cs$Nmu, cs$N), ]
write.table(cs, file.path(grid, "summary_phase_conditions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Population minus null P(better), pooled over phases (one test per condition, BH q):\n")
print(data.frame(cs[, c("recomb", "N", "mu", "Nmu")], d_better = sprintf("%+.5f [%+.5f,%+.5f]", cs$d_better, cs$lo, cs$hi),
                 q = signif(cs$q, 2)), row.names = FALSE)
cat(sprintf("condition x phase intervals: %d; significant at BH q < 0.05: %d (d_better)\n\n",
            sum(is.finite(out$q_better)), sum(out$q_better < 0.05, na.rm = TRUE)))
write.table(out, file.path(grid, "summary_phase.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fmt <- out
for (k in c("fit", "pop_better", "null_better")) fmt[[k]] <- sprintf("%.4f", fmt[[k]])
fmt$d_better <- sprintf("%+.4f [%+.4f,%+.4f]", out$d_better, out$d_better_lo, out$d_better_hi)
fmt$d_worse <- sprintf("%+.4f", out$d_worse)
fmt$q_better <- signif(out$q_better, 2)
show <- c("recomb", "N", "mu", "phase", "fit", "pop_better", "null_better", "d_better", "q_better", "d_worse")
if (any(is.finite(out$d2_better))) {
  fmt$d2_better <- sprintf("%+.4f [%+.4f,%+.4f]", out$d2_better, out$d2_better_lo, out$d2_better_hi)
  fmt$d2_staged <- sprintf("%+.4f [%+.4f,%+.4f]", out$d2_staged, out$d2_staged_lo, out$d2_staged_hi)
  fmt$pop2_staged <- sprintf("%.4f", out$pop2_staged)
  fmt$null2_staged <- sprintf("%.4f", out$null2_staged)
  show <- c(show, "d2_better", "pop2_staged", "null2_staged", "d2_staged")
}
print(fmt[, show], row.names = FALSE)
