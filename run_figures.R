# Regenerate trial survival curves from IPDfromKM CSV exports.
# Run from the repository root with Rscript run_figures.R --demo
if (!requireNamespace("survival", quietly = TRUE)) {
  stop("Install the survival package before running this script.")
}

specs <- list(
  KEYNOTE177 = list(title = "KEYNOTE-177", months = 60, tick = 4,
    groups = c("Chemotherapy", "Pembrolizumab"), n = c(154, 153),
    hr = "Published HR 0.74 (95% CI 0.53-1.03)"),
  MAVERICC = list(title = "MAVERICC", months = 44, tick = 8,
    groups = c("mFOLFOX6 + bevacizumab", "FOLFIRI + bevacizumab"),
    n = c(188, 188), hr = "Published HR 0.76 (95% CI 0.56-1.04)")
)

read_export <- function(path, spec) {
  x <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  cols <- c("Survival time", "Status", "Treatment group")
  if (!identical(names(x), cols)) {
    stop("Expected IPDfromKM columns: ", paste(cols, collapse = ", "))
  }
  names(x) <- c("month", "event", "arm")
  if (!all(vapply(x, is.numeric, logical(1))) || any(!is.finite(as.matrix(x))) ||
      any(x$month < 0 | x$month > spec$months) ||
      !all(x$event %in% 0:1) || !all(x$arm %in% 1:2)) {
    stop("Check follow-up in months, binary event status and treatment groups 1 and 2.")
  }
  if (any(tabulate(x$arm, nbins = 2) != spec$n)) {
    stop("Unexpected arm sizes. Verify the trial, arm order and Shiny export.")
  }
  x
}

demo_data <- function(spec) {
  # Artificial observations with no connection to either trial.
  arm <- rep(1:2, each = 80)
  death <- rexp(length(arm), rate = c(0.030, 0.021)[arm])
  censor <- runif(length(arm), spec$months * 0.3, spec$months)
  data.frame(month = pmin(death, censor), event = as.integer(death <= censor), arm)
}

estimate <- function(ipd, spec) {
  ipd$arm <- factor(ipd$arm, levels = 1:2)
  fit <- survival::survfit(survival::Surv(month, event) ~ arm, data = ipd,
                           conf.int = 0.95, conf.type = "log")
  curve <- data.frame(arm = rep(1:2, as.integer(fit$strata)), time = fit$time,
                      survival = fit$surv, lower = fit$lower, upper = fit$upper)
  ticks <- seq(0, spec$months, spec$tick)
  times <- sort(unique(c(ticks, seq(0, spec$months, 6))))
  tab <- do.call(rbind, lapply(1:2, function(a) {
    observed <- ipd$month[ipd$arm == a]
    risk <- vapply(times, function(t) sum(observed >= t), integer(1))
    d <- curve[curve$arm == a, ]
    # Right-continuous KM estimates. Risk counts are just before events at t.
    index <- findInterval(times, d$time) + 1L
    percent <- function(z) {
      y <- c(1, z)[index]
      y[risk == 0] <- NA_real_
      round(y * 100, 4)
    }
    data.frame(treatment = spec$groups[a], months = times, number_at_risk = risk,
               OS_percent = percent(d$survival), lower_95_percent = percent(d$lower),
               upper_95_percent = percent(d$upper))
  }))
  list(curve = curve, table = tab, ticks = ticks)
}

step_xy <- function(x, y) {
  list(x = c(x[1], rep(x[-1], each = 2)),
       y = c(rep(head(y, -1), each = 2), tail(y, 1)))
}

plot_trial <- function(result, spec, path, demo) {
  png(path, width = 10, height = 6, units = "in", res = 320, bg = "white")
  on.exit(dev.off(), add = TRUE)
  colors <- c("#D62728", "#1F77B4")
  par(mar = c(8.6, 12, 6, 1.6), xaxs = "i", yaxs = "i", family = "sans")
  plot.new()
  plot.window(xlim = c(-0.02, 1.025) * spec$months, ylim = c(0, 1.02))
  title(main = if (demo) "Synthetic example - overall survival" else
          paste(spec$title, "- overall survival"), adj = 0, line = 3.5)
  legend("top", inset = c(0, -0.19), xpd = NA, legend = spec$groups,
         col = colors, lwd = 2.2, horiz = TRUE, bty = "n", cex = 0.92)
  arms <- lapply(1:2, function(a) result$curve[result$curve$arm == a, ])
  for (a in 1:2) {
    d <- arms[[a]]
    x <- c(0, d$time)
    lo <- step_xy(x, c(1, d$lower))
    hi <- step_xy(x, c(1, d$upper))
    polygon(c(lo$x, rev(hi$x)), c(lo$y, rev(hi$y)),
            col = adjustcolor(colors[a], alpha.f = 0.18), border = NA)
  }
  for (a in 1:2) {
    d <- arms[[a]]
    lines(c(0, d$time), c(1, d$survival), type = "s", col = colors[a], lwd = 2)
  }
  axis(1, at = result$ticks, cex.axis = 0.85)
  axis(2, at = (0:4)/4, labels = (0:4)*25, las = 1, cex.axis = 0.85)
  box(bty = "l")
  mtext("Months", 1, line = 2.3)
  mtext("Overall survival (%)", 2, line = 3)
  if (!demo) text(spec$months, 0.94, spec$hr, adj = 1, cex = 0.88)
  par(xpd = NA)
  text(0, -0.29, "Number at risk", adj = 0, font = 2, cex = 0.87)
  for (a in 1:2) {
    sel <- result$table$treatment == spec$groups[a] &
      result$table$months %in% result$ticks
    y <- -0.29 - 0.08*a
    text(-0.045*spec$months, y, spec$groups[a], adj = 1, col = colors[a], cex = 0.83)
    text(result$ticks, y, result$table$number_at_risk[sel], col = colors[a], cex = 0.82)
  }
}

main <- function(args) {
  demo <- identical(args, "--demo")
  if (!demo && (length(args) != 2L || !args[1] %in% names(specs))) {
    stop("Use --demo or provide KEYNOTE177 or MAVERICC followed by a Shiny CSV path.")
  }
  if (demo) {
    set.seed(177)
    spec <- specs$KEYNOTE177
    spec$groups <- c("Example A", "Example B")
    ipd <- demo_data(spec)
    stem <- "synthetic"
  } else {
    spec <- specs[[args[1]]]
    ipd <- read_export(args[2], spec)
    stem <- args[1]
  }
  result <- estimate(ipd, spec)
  dir.create("outputs", showWarnings = FALSE)
  base <- file.path("outputs", stem)
  version <- 1L
  while (any(file.exists(paste0(base, c(".png", ".csv"))))) {
    version <- version + 1L
    base <- file.path("outputs", paste0(stem, "_v", version))
  }
  plot_trial(result, spec, paste0(base, ".png"), demo)
  write.csv(result$table, paste0(base, ".csv"), row.names = FALSE, na = "")
  message("Wrote ", base, ".png and ", base, ".csv")
}

if (sys.nframe() == 0L) {
  main(commandArgs(trailingOnly = TRUE))
} else if (interactive()) {
  message("Run main('--demo') or main(c('KEYNOTE177', file.choose())) or main(c('MAVERICC', file.choose())).")
}

