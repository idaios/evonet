#!/usr/bin/env Rscript
# Summarises results/grid (from experiments/run_grid.py) for ideas 1 and 2.
# Base R only. Usage: Rscript experiments/analyze_grid.R [results/grid]
#
# Per run, every column is averaged over generations >= BURNIN (stats lines
# within a run are autocorrelated, so the run is the unit of replication).
# Per condition: mean and 95% t-interval across replicate runs.
# Writes GRID/summary_runs.tsv, GRID/summary_conditions.tsv, GRID/figures.pdf

args <- commandArgs(trailingOnly = TRUE)
grid <- if (length(args)) args[1] else "results/grid"
BURNIN <- 1000

cond <- read.delim(file.path(grid, "conditions.tsv"), stringsAsFactors = FALSE)

cols <- c("mean_fitness", "neigh_mean_fitness", "null_mean_fitness", "neigh_better",
          "null_better", "neigh_worse", "null_worse", "neigh_neutral", "null_neutral",
          "po_slope", "po_slope_recombinant", "recomb_fitness_ratio", "lineage_cor",
          "lineage_slope", "lineage_frac", "adj_ratio", "n_genotypes", "po_slope_clonal",
          "sel_diff", "trans_loss", "frac_recombinant")
LAG <- 20   # must match -lineage in run_grid.py

# Result 2b (theory/theory.md): lineage_slope(K) = (1 - b^K) / (1 - b),
# b = (1 - r) beta_c + r beta_r / 2, computed line by line
pred_lineage <- function(d) {
  r <- ifelse(is.na(d$frac_recombinant), 0, d$frac_recombinant)
  bc <- d$po_slope_clonal
  br <- ifelse(r > 0, d$po_slope_recombinant, 0)
  b <- ifelse(r < 1, (1 - r) * bc, 0) + r * br / 2
  ifelse(abs(1 - b) < 1e-9, LAG, (1 - b^LAG) / (1 - b))
}

runs <- list()
for (i in seq_len(nrow(cond))) {
  files <- Sys.glob(file.path(grid, cond$condition[i], "rep*.stats.tsv"))
  for (f in files) {
    d <- read.delim(f, na.strings = "NA")
    d <- d[d$generation >= BURNIN, ]
    if (!nrow(d)) next
    m <- sapply(cols, function(k) mean(d[[k]], na.rm = TRUE))
    # paired within-line differences: population minus null on the same genotypes' fitness
    m["d_mean_fit"] <- mean(d$neigh_mean_fitness - d$null_mean_fitness, na.rm = TRUE)
    m["d_better"]   <- mean(d$neigh_better - d$null_better, na.rm = TRUE)
    m["d_worse"]    <- mean(d$neigh_worse - d$null_worse, na.rm = TRUE)
    m["frac_lines_pop_better"] <- mean(d$neigh_mean_fitness > d$null_mean_fitness, na.rm = TRUE)
    pl <- pred_lineage(d)
    ok <- is.finite(pl) & is.finite(d$lineage_slope)
    m["pred_lineage_slope"] <- if (any(ok)) mean(pl[ok]) else NA
    m["obs_lineage_slope"]  <- if (any(ok)) mean(d$lineage_slope[ok]) else NA
    runs[[length(runs) + 1]] <- data.frame(cond[i, ], rep = sub("\\.stats\\.tsv$", "", basename(f)),
                                           t(m), check.names = FALSE)
  }
}
runs <- do.call(rbind, runs)
write.table(runs, file.path(grid, "summary_runs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

ci <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 2) return(c(mean = if (n) x else NA, lo = NA, hi = NA, n = n))
  h <- qt(0.975, n - 1) * sd(x) / sqrt(n)
  c(mean = mean(x), lo = mean(x) - h, hi = mean(x) + h, n = n)
}
measures <- c("mean_fitness", "d_mean_fit", "d_better", "d_worse", "frac_lines_pop_better",
              "po_slope", "po_slope_recombinant", "recomb_fitness_ratio", "lineage_cor",
              "lineage_slope", "adj_ratio")
summ <- do.call(rbind, lapply(split(runs, runs$condition), function(r) {
  out <- r[1, c("condition", "N", "mu", "Nmu", "recomb", "env")]
  for (k in measures) {
    v <- ci(r[[k]])
    out[[k]] <- v["mean"]; out[[paste0(k, "_lo")]] <- v["lo"]; out[[paste0(k, "_hi")]] <- v["hi"]
  }
  out$reps <- nrow(r)
  out
}))
summ <- summ[order(summ$env, summ$recomb, summ$Nmu, summ$N), ]
write.table(summ, file.path(grid, "summary_conditions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- figures ----
rc_col <- c(none = "#1b6ca8", crossover = "#d1495b", free = "#3a7d44")
pdf(file.path(grid, "figures.pdf"), width = 9, height = 6.5)

panel <- function(k, ylab, main, envs = c("constant", "shifting"), hline = 0) {
  for (e in envs) {
    s <- summ[summ$env == e, ]
    yl <- suppressWarnings(range(c(s[[k]], s[[paste0(k, "_lo")]], s[[paste0(k, "_hi")]], hline),
                                 finite = TRUE))
    if (!all(is.finite(yl))) { plot.new(); title(paste0(main, " (", e, "): no data")); next }
    plot(NA, xlim = range(s$Nmu), ylim = yl, log = "x", xlab = "N x mu",
         ylab = ylab, main = paste0(main, " (", e, ")"))
    if (!is.null(hline)) abline(h = hline, lty = 3, col = "grey50")
    j <- 0
    for (rc in names(rc_col)) {
      for (Nv in sort(unique(s$N))) {
        t <- s[s$recomb == rc & s$N == Nv, ]
        t <- t[order(t$Nmu), ]
        if (!nrow(t)) next
        x <- t$Nmu * (1 + 0.04 * (j - 2))   # small dodge
        lines(x, t[[k]], col = rc_col[rc], lty = ifelse(Nv == min(s$N), 2, 1))
        points(x, t[[k]], col = rc_col[rc], pch = ifelse(Nv == min(s$N), 1, 19))
        arrows(x, t[[paste0(k, "_lo")]], x, t[[paste0(k, "_hi")]], angle = 90, code = 3,
               length = 0.02, col = rc_col[rc])
        j <- j + 1
      }
    }
  }
}
legend_all <- function() {
  legend("topleft", bty = "n", cex = 0.75,
         legend = c(names(rc_col), "N = 100 (open, dashed)", "N = 1000 (filled)"),
         col = c(rc_col, "black", "black"), lty = c(1, 1, 1, 2, 1), pch = c(NA, NA, NA, 1, 19))
}

par(mfrow = c(2, 2), mar = c(4, 4.5, 2.5, 1))
panel("d_mean_fit", "mutant mean fitness: population - null", "Idea 1: neighbourhood quality")
legend_all()
panel("frac_lines_pop_better", "fraction of samples pop > null", "Idea 1: consistency", hline = 0.5)

par(mfrow = c(2, 2))
panel("d_worse", "P(deleterious): population - null", "Idea 1: deleterious neighbours")
legend_all()
panel("d_better", "P(beneficial): population - null", "Idea 1: beneficial neighbours")

par(mfrow = c(2, 2))
panel("po_slope", "offspring on (mid-)parent fitness", "Idea 2: fitness transmission", hline = 1)
legend_all()
panel("lineage_cor", "cor(fitness, contribution after 20 gens)", "Idea 2: long-run success", hline = 0)

par(mfrow = c(2, 2))
panel("po_slope_recombinant", "slope, recombinant offspring", "Idea 2: through recombination", hline = 1)
legend_all()
panel("adj_ratio", "|W| neighbours / |W| all pairs", "Idea 2: interaction clustering", hline = 1)

par(mfrow = c(1, 2))
panel("mean_fitness", "mean fitness", "Context", hline = NULL)
legend_all()

# Result 2b: predicted vs observed long-run selection on fitness, one point per run
par(mfrow = c(1, 2))
for (e in c("constant", "shifting")) {
  r <- runs[runs$env == e & is.finite(runs$pred_lineage_slope) & is.finite(runs$obs_lineage_slope), ]
  if (!nrow(r)) { plot.new(); next }
  lim <- range(c(r$pred_lineage_slope, r$obs_lineage_slope))
  plot(r$pred_lineage_slope, r$obs_lineage_slope, col = rc_col[r$recomb], pch = ifelse(r$N == 100, 1, 19),
       xlim = lim, ylim = lim, xlab = "predicted (1 - b^K)/(1 - b)", ylab = "observed lineage_slope",
       main = paste0("Result 2b, K = ", LAG, " (", e, ")"))
  abline(0, 1, lty = 3)
  legend("topleft", bty = "n", cex = 0.75, legend = names(rc_col), col = rc_col, pch = 19)
}
dev.off()

cat("runs:", nrow(runs), " conditions:", nrow(summ), "\n")
print(summ[, c("condition", "reps", "mean_fitness", "d_mean_fit", "d_mean_fit_lo", "d_mean_fit_hi",
               "d_worse", "d_better", "po_slope", "lineage_cor", "adj_ratio")], digits = 3, row.names = FALSE)
ok <- is.finite(runs$pred_lineage_slope) & is.finite(runs$obs_lineage_slope)
for (e in c("constant", "shifting")) {
  k <- ok & runs$env == e
  if (sum(k) > 2)
    cat(sprintf("Result 2b (%s): cor(predicted, observed lineage slope) = %.3f over %d runs; median obs/pred = %.3f\n",
                e, cor(runs$pred_lineage_slope[k], runs$obs_lineage_slope[k]), sum(k),
                median(runs$obs_lineage_slope[k] / runs$pred_lineage_slope[k])))
}
