# Survival analysis after infection: Cox models for co-housed groups
# One row per fly; the user chooses which columns hold time, event, the comparison,
# the day of injection (stratum) and the box (random effect).
# Runs as a normal Shiny app, or in the browser with shinylive (no server).

library(shiny)
library(bslib)
library(survival)
library(ggplot2)
library(patchwork)

if (FALSE) { library(coxme); library(svglite); library(jsonlite) }   # declares them to shinylive, which bundles the packages it finds in library() calls
has_coxme <- requireNamespace("coxme", quietly = TRUE)
has_svglite <- requireNamespace("svglite", quietly = TRUE)

# ---------------------------------------------- figures at the size of a journal page
# Cell Press column widths; the font is set in points, so it is the size it will be printed at.
FIG_WIDTHS <- c("Single column (85 mm)" = 85, "1.5 column (114 mm)" = 114,
                "Double column (174 mm)" = 174, "Screen (229 mm)" = 229)
# Rescale every piece of text so the figure is legible at the chosen width, and rewrap the caption
# to that width. The plots set their own sizes, so the existing theme is scaled rather than added to.
# In patchwork the top object IS the last panel, and the caption sits in the annotation theme.
pub_figure <- function(p, pt, mm = 174) {
  MIN_LW <- 0.25                                 # mm, about 0.5 pt: thinner does not print
  # margins and gaps are in points, so they must shrink with the text or the figure stays loose
  SPACES <- c("plot.margin", "panel.spacing", "panel.spacing.x", "panel.spacing.y",
              "legend.margin", "legend.spacing", "legend.spacing.x", "legend.spacing.y",
              "legend.box.spacing", "legend.key.size", "legend.key.height", "legend.key.width",
              "axis.ticks.length", "axis.ticks.length.x", "axis.ticks.length.y")
  sized <- function(th, k) {                     # the theme's text and lines, scaled together
    out <- list()
    for (nm in names(th)) {
      el <- th[[nm]]
      if (inherits(el, "element_text") && is.numeric(el$size) && !inherits(el$size, "rel"))
        out[[nm]] <- element_text(size = el$size * k)
      else if (inherits(el, "element_line") && is.numeric(el$linewidth) && !inherits(el$linewidth, "rel"))
        out[[nm]] <- element_line(linewidth = max(el$linewidth * k, MIN_LW))
      else if (inherits(el, "unit") && nm %in% SPACES) out[[nm]] <- el * k
    }
    if (length(out)) do.call(theme, out) else theme()
  }
  k_of   <- function(th) pt / (if (is.numeric(th$text$size)) th$text$size else 11)
  rewrap <- function(txt) {
    if (is.null(txt) || !nzchar(txt)) return(txt)
    n <- max(30, floor(mm / (0.1764 * pt)))        # characters that fit on one line at this size
    paste(strwrap(gsub("\n", " ", txt), width = n), collapse = "\n")
  }
  fix <- function(g) {
    if (inherits(g, "patchwork")) {
      g$patches$plots <- lapply(g$patches$plots, fix)
      ann <- g$patches$annotation
      if (!is.null(ann$theme))
        g$patches$annotation$theme <- ann$theme + sized(ann$theme, k_of(ann$theme)) +
                                      theme(text = element_text(size = pt))
      for (nm in c("title", "subtitle", "caption"))
        if (!is.null(ann[[nm]])) g$patches$annotation[[nm]] <- rewrap(ann[[nm]])
    }
    k <- k_of(g$theme)
    g$theme <- g$theme + sized(g$theme, k) + theme(text = element_text(size = pt))
    if (!is.null(g$labels$caption)) g$labels$caption <- rewrap(g$labels$caption)
    # Points, lines and marks scale with the text, or the drawing looks heavy beside it.
    # Layers are ggproto objects, so they must be copied; changing one in place would
    # shrink the figure on screen as well, and again at every download.
    if (length(g$layers)) g$layers <- lapply(g$layers, function(L) {
      ap <- L$aes_params; chg <- list()
      if (is.numeric(ap$size))      chg$size      <- ap$size * k
      if (is.numeric(ap$linewidth)) chg$linewidth <- max(ap$linewidth * k, MIN_LW)
      if (is.numeric(ap$stroke))    chg$stroke    <- ap$stroke * k
      if (!length(chg)) return(L)
      L2 <- ggproto(NULL, L); L2$aes_params <- modifyList(ap, chg); L2
    })
    g
  }
  fix(p)
}

# width and height in mm. The shape is kept as it is on screen: flattening a figure compresses the
# y axis and makes a real difference between curves look smaller than it is. To take up less of the
# page, narrow the figure rather than flatten it.
PUB_RATIO <- 1
pub_size <- function(mm, w_in, h_in, mm_h = NULL)
  list(width = mm, units = "mm",
       height = if (is.null(mm_h) || !is.finite(mm_h)) mm * PUB_RATIO * h_in / w_in else mm_h)

APP_VERSION <- "0.9"
`%||%` <- function(a, b) if (is.null(a)) b else a
EXAMPLES <- c(real = "survival_CS_Prett.csv",            # Canton-S males and females, real data
              sim  = "simulated_survival_3lines.csv")    # 3 lines, 6 boxes per day, simulated
PALETTE <- c("#1f5fbf", "#e8850c", "#2a9d6f", "#c0398a", "#7a5cc4", "#8c6d1f", "#3a3a3a", "#d1453b")
# Female orange and male blue in every app of the protocol, whatever the order; other groups take the palette in order
group_colours <- function(lv) {
  cols <- setNames(rep(NA_character_, length(lv)), lv)
  low <- tolower(lv)
  cols[low %in% c("female", "females", "f")] <- "#e8850c"
  cols[low %in% c("male", "males", "m")] <- "#1f5fbf"
  free <- setdiff(PALETTE, cols)
  cols[is.na(cols)] <- rep(free, length.out = sum(is.na(cols)))
  cols
}

# ------------------------------------------------------------------ reading
read_any <- function(path) {
  first <- readLines(path, n = 1, warn = FALSE)
  seps <- c(";" = ";", "," = ",", "\t" = "\t")
  counts <- sapply(seps, function(s) lengths(regmatches(first, gregexpr(s, first, fixed = TRUE))))
  sep <- seps[[which.max(counts)]]
  d <- read.table(path, header = TRUE, sep = sep, quote = "\"'", dec = ".",
                  stringsAsFactors = FALSE, check.names = FALSE, comment.char = "",
                  strip.white = TRUE, na.strings = c("NA", ""))
  attr(d, "sep") <- sep
  d
}

guess <- function(cols, candidates) {
  hit <- candidates[candidates %in% cols]
  if (length(hit)) hit[1] else ""
}

# ------------------------------------------------------------------ checks
check_data <- function(d, time, event, group, ref, stratum, box) {
  problems <- character(0); warnings <- character(0)
  if (!nzchar(time) || !nzchar(event) || !nzchar(group)) {
    return(list(problems = "Choose the columns for time, event and comparison.", warnings = warnings))
  }
  tt <- suppressWarnings(as.numeric(d[[time]]))
  ev <- suppressWarnings(as.numeric(d[[event]]))
  if (any(is.na(tt))) problems <- c(problems, sprintf("%d row(s) have a time that is not a number.", sum(is.na(tt))))
  if (any(!is.na(tt) & tt < 0)) problems <- c(problems, "Some times are negative.")
  if (any(is.na(ev)) || any(!ev %in% c(0, 1)))
    problems <- c(problems, sprintf("The event column must hold 1 (died) or 0 (censored); %d row(s) do not.",
                                    sum(is.na(ev) | !ev %in% c(0, 1))))
  g <- d[[group]]
  if (any(is.na(g) | g == "")) problems <- c(problems, sprintf("%d row(s) have no value for %s.", sum(is.na(g) | g == ""), group))
  if (length(unique(na.omit(g))) < 2) problems <- c(problems, sprintf("%s needs at least two groups to compare.", group))
  for (col in c(stratum, box)) if (nzchar(col)) {
    v <- d[[col]]
    if (any(is.na(v) | v == "")) problems <- c(problems, sprintf("%d row(s) have no value for %s.", sum(is.na(v) | v == ""), col))
    if (is.numeric(v)) warnings <- c(warnings, sprintf("%s holds numbers. It is used as a label, but names such as \"Box_1\" avoid confusion with a numeric variable.", col))
  }
  if (!length(problems)) {
    deaths <- tapply(ev, g, sum)
    if (any(deaths == 0)) warnings <- c(warnings, sprintf("No death in group(s): %s. Its hazard ratio cannot be estimated.",
                                                          paste(names(deaths)[deaths == 0], collapse = ", ")))
    if (nzchar(stratum) && nzchar(box)) {
      per_box <- tapply(d[[stratum]], d[[box]], function(x) length(unique(x)))
      if (any(per_box > 1)) warnings <- c(warnings, sprintf("Some boxes appear under more than one %s: box labels should be unique across the experiment.", stratum))
      boxes_per_day <- tapply(d[[box]], d[[stratum]], function(x) length(unique(x)))
      if (all(boxes_per_day == 1))
        warnings <- c(warnings, sprintf("Each %s holds a single box, so box and %s cannot be separated: the stratum already accounts for both. Use the Cox model with stratum only (coxph).", stratum, stratum))
    }
    within <- if (nzchar(box)) tapply(d[[group]], d[[box]], function(x) length(unique(x))) else NULL
    if (!is.null(within) && all(within == 1))
      warnings <- c(warnings, sprintf("No box holds more than one level of %s: the comparison is between boxes, so several boxes per group are needed.", group))
  }
  list(problems = problems, warnings = warnings)
}

# ------------------------------------------------------------------ analysis
prep <- function(d, time, event, group, ref, window, start = 0, within = "") {
  d$.time <- as.numeric(d[[time]])
  d$.event <- as.numeric(d[[event]])
  lv <- unique(as.character(d[[group]]))
  d$.group <- factor(as.character(d[[group]]), levels = c(ref, setdiff(sort(lv), ref)))
  if (nzchar(within)) d$.within <- factor(as.character(d[[within]]))
  # A start time keeps only the flies still at risk then. Everyone enters together and no
  # death among them falls at or before it, so the partial likelihood is the same as the
  # counting-process form Surv(start, time, event); checked, identical to machine precision.
  if (is.finite(start) && start > 0) d <- d[is.finite(d$.time) & d$.time > start, , drop = FALSE]
  if (is.finite(window)) {
    d$.time_w <- pmin(d$.time, window)
    d$.event_w <- ifelse(d$.time <= window, d$.event, 0)
  } else {
    d$.time_w <- d$.time; d$.event_w <- d$.event
  }
  d
}

# One model for the whole comparison. With a factor to compare within, the three fits are
# W, W + C and W / C: the last is the same fit as W * C, written so that its W:C coefficients
# are directly the log hazard ratios of C within each level of W (protocol, "Survival", step 6
# Note). Comparing W + C with W tests the effect of C, and W / C with W + C tests whether that
# effect differs between levels of W. Separate fits, one per level, cannot test the second and
# differ in power between levels, so an effect significant in one level and not another would
# say nothing about whether the two differ.
fit_joint <- function(d, s) {
  st <- if (nzchar(s$stratum)) sprintf(" + strata(`%s`)", s$stratum) else ""
  re <- if (s$model == "coxme") sprintf(" + (1 | `%s`)", s$box) else ""
  nested <- nzchar(s$within)
  f <- function(rhs) as.formula(paste0("Surv(.time_w, .event_w) ~ ", rhs, st, re))
  fitfun <- if (s$model == "coxme") function(ff) coxme::coxme(ff, data = d) else function(ff) coxph(ff, data = d)
  cf <- if (s$model == "coxme") coxme::fixef else coef
  vr <- function(m) if (s$model == "coxme") {
      b <- coxme::fixef(m); diag(as.matrix(m$var))[nrow(m$var) - length(b) + seq_along(b)]
    } else diag(m$var)
  ll <- function(m) if (s$model == "coxme") unname(m$loglik["Integrated"]) else unname(tail(m$loglik, 1))
  lr <- function(a, b) {
    chisq <- 2 * (ll(b) - ll(a)); df <- length(cf(b)) - length(cf(a))
    data.frame(Chisq = chisq, df = df, p = pchisq(chisq, df, lower.tail = FALSE))
  }

  if (nested) {
    m_w  <- fitfun(f(".within"))
    m_ws <- fitfun(f(".within + .group"))
    m1   <- fitfun(f(".within/.group"))
    lrt  <- lr(m_w, m_ws)          # the effect of the compared factor
    lrt_i <- lr(m_ws, m1)          # whether that effect differs between levels
  } else {
    m0 <- fitfun(f("1"))
    m1 <- fitfun(f(".group"))
    lrt <- lr(m0, m1); lrt_i <- NULL
  }
  beta <- cf(m1); se <- sqrt(vr(m1)); names(se) <- names(beta)   # vr() drops the names
  re_sd <- if (s$model == "coxme") sqrt(unlist(coxme::VarCorr(m1))) else NA

  # proportional hazards, on the fixed-effects fit, as cox.zph does not take random effects
  fz <- as.formula(paste0("Surv(.time_w, .event_w) ~ ", if (nested) ".within/.group" else ".group", st))
  zph <- tryCatch({
    mz <- coxph(fz, data = d)
    z1 <- cox.zph(mz); z2 <- cox.zph(mz, transform = "identity")
    data.frame(Test = c("Survival-scaled time (default)", "Time as recorded"),
               Chisq = c(z1$table["GLOBAL", "chisq"], z2$table["GLOBAL", "chisq"]),
               df = as.integer(z1$table["GLOBAL", "df"]),
               p = c(z1$table["GLOBAL", "p"], z2$table["GLOBAL", "p"]))
  }, error = function(e) NULL)

  list(beta = beta, se = se, lrt = lrt, lrt_i = lrt_i, zph = zph, re_sd = re_sd,
       nested = nested, formula = paste0(if (nested) ".within/.group" else ".group", st, re),
       glevels = levels(d$.group), wlevels = if (nested) levels(d$.within) else NULL)
}

# The rows of the hazard-ratio table for one panel, taken from the joint fit.
hr_rows <- function(j, level = NULL) {
  g <- j$glevels
  nm <- if (j$nested) paste0(".within", level, ":.group", g[-1]) else paste0(".group", g[-1])
  b <- unname(j$beta[nm]); e <- unname(j$se[nm])
  hr <- data.frame(Group = g[-1], beta = b, se = e)
  hr$lower <- hr$beta - qnorm(0.975) * hr$se
  hr$upper <- hr$beta + qnorm(0.975) * hr$se
  hr$HR <- exp(hr$beta); hr$HR_lower <- exp(hr$lower); hr$HR_upper <- exp(hr$upper)
  hr$p_wald <- 2 * pnorm(-abs(hr$beta / hr$se))
  rbind(data.frame(Group = g[1], beta = 0, se = 0, lower = 0, upper = 0,
                   HR = 1, HR_lower = 1, HR_upper = 1, p_wald = NA), hr)
}

counts <- function(d, stratum, box) {
  out <- data.frame(Group = levels(d$.group))
  out$Flies <- as.vector(table(d$.group))
  out$Deaths_in_window <- as.integer(tapply(d$.event_w, d$.group, sum))
  out$Deaths_total <- as.integer(tapply(d$.event, d$.group, sum))
  if (nzchar(box)) out$Boxes <- as.vector(tapply(d[[box]], d$.group, function(x) length(unique(x))))
  if (nzchar(stratum)) out$Days <- as.vector(tapply(d[[stratum]], d$.group, function(x) length(unique(x))))
  out
}

analyse <- function(d, s) {
  d <- prep(d, s$time, s$event, s$group, s$ref, s$window, s$start, s$within)
  joint <- tryCatch(fit_joint(d, s), error = function(e) e)
  # The data are still split by level for the curves and the counts, which are descriptive.
  # Only the estimates and the tests come from the joint fit above.
  parts <- if (nzchar(s$within)) split(d, d$.within, drop = TRUE) else list(All = d)
  res <- lapply(names(parts), function(nm) {
    x <- parts[[nm]]
    x$.group <- droplevels(x$.group)
    fit <- if (inherits(joint, "error")) joint else
      c(joint, list(hr = hr_rows(joint, if (nzchar(s$within)) nm else NULL)))
    list(name = nm, data = x, counts = counts(x, s$stratum, s$box), fit = fit)
  })
  names(res) <- names(parts)
  attr(res, "joint") <- joint
  res
}

# ------------------------------------------------------------------ plots
surv_points <- function(x, t0 = 0) {
  # With a start time, the flies that died before it are already gone, so survival among
  # those left is 1 all the way to t0. Drawing that stretch would say that nothing died
  # before t0, so the curve begins at t0, where every group restarts at 100%.
  times <- sort(unique(c(t0, x$.time[x$.time >= t0])))
  out <- lapply(levels(x$.group), function(g) {
    xx <- x[x$.group == g, ]
    if (!nrow(xx)) return(NULL)
    f <- survfit(Surv(.time, .event) ~ 1, data = xx)
    s <- summary(f, times = times, extend = TRUE)
    data.frame(Group = g, Time = s$time, Survival = s$surv)
  })
  do.call(rbind, out)
}

theme_surv <- theme_classic(base_size = 12) +
  theme(axis.line = element_line(linewidth = 0.6), axis.ticks = element_line(linewidth = 0.6),
        axis.text = element_text(colour = "black"), legend.title = element_blank(),
        # inside the panel, in the empty corner under the curves, so it costs no height
        legend.position = c(0.02, 0.04), legend.justification = c(0, 0),
        legend.background = element_blank(), legend.key = element_blank(),
        strip.background = element_rect(fill = NA, colour = "black"), strip.text = element_text(face = "italic"))

plot_survival <- function(res, s) {
  t0 <- if (is.finite(s$start)) s$start else 0
  pts <- do.call(rbind, lapply(res, function(r) { p <- surv_points(r$data, t0); p$Panel <- r$name; p }))
  lv <- unique(unlist(lapply(res, function(r) levels(r$data$.group))))
  pts$Group <- factor(pts$Group, levels = lv)
  cols <- group_colours(lv)
  p <- ggplot(pts, aes(Time, Survival, colour = Group))
  if (is.finite(s$window) && s$window < max(pts$Time))
    p <- p + annotate("rect", xmin = t0, xmax = s$window, ymin = 0, ymax = 1, fill = grey(0.92))
  p <- p + geom_line(linewidth = 0.8) + geom_point(size = 1.9) +
    scale_colour_manual(values = cols) +
    scale_y_continuous(if (t0 > 0) sprintf("Proportion of survivors\namong those alive at %s %s", t0, s$unit)
                       else "Proportion of survivors",
                       limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    scale_x_continuous(breaks = function(l) unique(round(pretty(l)))) +
    labs(x = s$xlab) + theme_surv + theme(aspect.ratio = 1)
  if (nzchar(s$within)) p <- p + facet_wrap(~Panel)
  p
}

plot_hr <- function(res, s) {
  rows <- do.call(rbind, lapply(res, function(r) {
    if (inherits(r$fit, "error")) return(NULL)
    h <- r$fit$hr; h$Panel <- r$name
    cn <- r$counts
    # one number per group, explained once under the axis, so the panel need not be
    # widened just to hold the words "flies" and "boxes" against every group
    h$label <- if (!is.null(cn$Boxes))
      paste0(cn$Flies[match(h$Group, cn$Group)], " / ", cn$Boxes[match(h$Group, cn$Group)])
      else as.character(cn$Flies[match(h$Group, cn$Group)])
    h
  }))
  if (is.null(rows) || !nrow(rows)) return(NULL)
  lv <- unique(unlist(lapply(res, function(r) levels(r$data$.group))))
  if (nzchar(s$ref)) lv <- c(s$ref, setdiff(lv, s$ref))        # the reference first on the axis
  rows$Group <- factor(rows$Group, levels = lv)
  isref <- rows$Group == s$ref
  rows$label[isref] <- paste0(rows$label[isref], "\nreference")   # nothing is estimated for the reference
  rows$lower[isref] <- NA; rows$upper[isref] <- NA                # so the reference carries no interval
  cols <- group_colours(lv)
  lo <- min(rows$lower, 0, na.rm = TRUE); hi <- max(rows$upper, 0, na.rm = TRUE)
  ylab_y <- lo - 0.15 * (hi - lo + 0.1)
  t0 <- if (is.finite(s$start)) s$start else 0
  win <- if (t0 > 0 && is.finite(s$window)) paste0(", ", t0, " to ", s$window, " ", s$unit)
         else if (t0 > 0) paste0(", from ", t0, " ", s$unit)
         else if (is.finite(s$window)) paste0(", up to ", s$window, " ", s$unit) else ""
  p <- ggplot(rows, aes(Group, beta)) +
    geom_hline(yintercept = 0, colour = grey(0.5), linetype = 2) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, linewidth = 0.5, na.rm = TRUE) +
    geom_point(aes(colour = Group), size = 2.5, show.legend = FALSE) +
    # the counts sit one step below the rest of the figure: 7 pt when the figure is set at 8
    geom_text(aes(y = ylab_y, label = label), size = (7 / 8) * 12 / .pt, vjust = 1, lineheight = 0.9) +
    scale_colour_manual(values = cols) +
    scale_y_continuous(paste0("log(HR) (± 95% CI)\nrelative to ", s$ref, win)) +
    coord_cartesian(ylim = c(ylab_y - 0.2 * (hi - lo + 0.1), hi + 0.05 * (hi - lo + 0.1))) +
    labs(x = if (any(grepl("/", rows$label))) "flies / boxes" else "flies") + theme_surv +
    theme(aspect.ratio = max(0.7, min(2, 3 / length(lv))))   # narrow, but wide enough for the counts
  if (nzchar(s$within)) p <- p + facet_wrap(~Panel)
  p
}

# ------------------------------------------------------------------ reports
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 3)))

methods_text <- function(res, s, n_rows) {
  j <- attr(res, "joint")
  if (inherits(j, "error")) return(paste("The model could not be fitted:", conditionMessage(j)))
  pkgs <- paste0("R (package survival", if (s$model == "coxme") " and coxme" else "", ")")
  model_txt <- if (s$model == "coxme")
    sprintf("a mixed-effects Cox model (coxme) with %s as random effect%s", s$box,
            if (nzchar(s$stratum)) sprintf(" and %s as stratum", s$stratum) else "")
  else sprintf("a Cox proportional hazards model (coxph)%s",
               if (nzchar(s$stratum)) sprintf(" with %s as stratum", s$stratum) else "")

  # what was fitted, in words, because the reader cannot see the formula
  if (j$nested) {
    fit_txt <- sprintf(paste0("Hazard ratios are those of %s within each level of %s, read from a single model ",
      "containing %s and the %s-by-%s terms, which is the same fit as their interaction written so that ",
      "those terms are the log hazard ratios of %s inside each level of %s. The effect of %s was tested by ",
      "comparing that model's additive version with the model holding %s alone, and whether the effect of %s ",
      "differs between levels of %s by comparing the full model with the additive one. The two tests therefore ",
      "come from the same fits as the estimates. "),
      s$group, s$within, s$within, s$within, s$group, s$group, s$within, s$group, s$within, s$group, s$within)
  } else {
    fit_txt <- sprintf("The effect of %s was tested by a likelihood ratio test against the model without it. ", s$group)
  }

  u <- s$unit; t0 <- if (is.finite(s$start)) s$start else 0
  win <- if (t0 > 0 && is.finite(s$window))
      sprintf(paste0("Deaths between %s and %s %s after injection were analysed, among the flies still alive at %s %s; ",
        "flies still alive at %s %s were censored there. "), t0, s$window, u, t0, u, s$window, u)
    else if (t0 > 0)
      sprintf("Deaths after %s %s were analysed, among the flies still alive at that time. ", t0, u)
    else if (is.finite(s$window))
      sprintf("Deaths up to %s %s after injection were analysed; flies still alive then were censored at %s %s. ",
              s$window, u, s$window, u)
    else "The whole observation period was analysed. "
  sel <- if (t0 > 0) sprintf(paste0("Flies that died before %s %s are therefore not in this analysis, so the comparison ",
    "is between the flies alive at that time; where mortality before it differed between groups, those are differently ",
    "selected sets of flies and the hazard ratio describes the survivors rather than the groups as injected. "), t0, u) else ""

  filt <- if (nzchar(s$filter_col) && length(s$filter_vals))
    sprintf("The analysis was restricted to flies with %s = %s. ", s$filter_col, paste(s$filter_vals, collapse = ", ")) else ""

  zph_txt <- if (!is.null(j$zph))
    sprintf(paste0("Proportional hazards were checked with cox.zph on the fixed-effects fit (global test, ",
      "survival-scaled time: chi2 = %.1f, df = %d, p = %s). "), j$zph$Chisq[1], j$zph$df[1], fmt_p(j$zph$p[1])) else ""
  re_txt <- if (s$model == "coxme" && is.finite(j$re_sd[1]))
    sprintf("The SD of the box random effect was %.2f on the log hazard scale. ", j$re_sd[1]) else ""

  res_txt <- vapply(res, function(r) {
    if (inherits(r$fit, "error")) return(sprintf("%s: the model could not be fitted (%s).", r$name, conditionMessage(r$fit)))
    h <- r$fit$hr[-1, , drop = FALSE]
    hr_txt <- paste(sprintf("%s: HR = %.2f (95%% CI %.2f to %.2f)", h$Group, h$HR, h$HR_lower, h$HR_upper), collapse = "; ")
    paste0(if (j$nested) paste0(r$name, ". ") else "", hr_txt, sprintf(", relative to %s.", s$ref))
  }, "")

  tests <- if (j$nested)
      sprintf(paste0("Effect of %s: likelihood ratio test, chi2 = %.1f, df = %d, p = %s. Difference between levels of %s: ",
        "chi2 = %.1f, df = %d, p = %s."), s$group, j$lrt$Chisq, j$lrt$df, fmt_p(j$lrt$p),
        s$within, j$lrt_i$Chisq, j$lrt_i$df, fmt_p(j$lrt_i$p))
    else sprintf("Likelihood ratio test, chi2 = %.1f, df = %d, p = %s.", j$lrt$Chisq, j$lrt$df, fmt_p(j$lrt$p))

  paste0("Survival was compared with ", model_txt, ", fitted in ", pkgs, ". ", fit_txt, win, sel, filt,
         "Hazard ratios are given with Wald 95% confidence intervals computed on the log scale. ", zph_txt, re_txt,
         "Analyses were done with Fly Survival, version ", APP_VERSION, ", on ", n_rows, " flies.\n\n",
         paste(res_txt, collapse = "\n"), "\n", tests)
}

r_code <- function(s, file_name, sep = ";") {
  q <- function(x) sprintf("`%s`", x)
  st <- if (nzchar(s$stratum)) sprintf(" + strata(%s)", q(s$stratum)) else ""
  re <- if (s$model == "coxme") sprintf(" + (1 | %s)", q(s$box)) else ""
  fun <- if (s$model == "coxme") "coxme" else "coxph"
  win <- if (is.finite(s$window)) s$window else "Inf"
  t0 <- if (is.finite(s$start)) s$start else 0
  nested <- nzchar(s$within)
  lrt <- if (s$model == "coxme")
'lr <- function(a, b) {
  chisq <- 2 * (b$loglik["Integrated"] - a$loglik["Integrated"])
  df <- length(fixef(b)) - length(fixef(a))
  c(chisq = unname(chisq), df = df, p = pchisq(chisq, df, lower.tail = FALSE))
}' else 'lr <- function(a, b) anova(a, b)'
  fits <- if (nested) paste0(
'm_w  <- ', fun, '(Surv(time, event) ~ within', st, re, ', data = d)
m_ws <- ', fun, '(Surv(time, event) ~ within + group', st, re, ', data = d)
m1   <- ', fun, '(Surv(time, event) ~ within/group', st, re, ', data = d)

# within/group is the same fit as within*group, written so that the within:group
# coefficients are the log hazard ratios of group inside each level of within.
lr(m_w, m_ws)    # the effect of group
lr(m_ws, m1)     # whether that effect differs between levels of within')
    else paste0(
'm0 <- ', fun, '(Surv(time, event) ~ 1', st, re, ', data = d)
m1 <- ', fun, '(Surv(time, event) ~ group', st, re, ', data = d)

lr(m0, m1)       # the effect of group')
  coefs <- if (s$model == "coxme")
'beta <- fixef(m1)
se <- sqrt(diag(as.matrix(m1$var))[nrow(m1$var) - length(beta) + seq_along(beta)])'
    else 'beta <- coef(m1)\nse <- sqrt(diag(m1$var))'
  paste0(
'library(survival)', if (s$model == "coxme") '\nlibrary(coxme)' else '', '

d <- read.table("', file_name, '", header = TRUE, sep = "', if (sep == "\t") "\\t" else sep, '")
', if (nzchar(s$filter_col) && length(s$filter_vals))
  paste0('d <- subset(d, ', q(s$filter_col), ' %in% c(', paste0('"', s$filter_vals, '"', collapse = ", "), '))\n') else '',
'd$group <- relevel(factor(d$', q(s$group), '), ref = "', s$ref, '")
', if (nested) paste0('d$within <- factor(d$', q(s$within), ')\n') else '', '
# Window: flies at risk from ', t0, ', deaths after ', win, ' censored at ', win, '
start <- ', t0, '
window <- ', win, '
d <- d[d$', q(s$time), ' > start, ]
d$time  <- pmin(d$', q(s$time), ', window)
d$event <- ifelse(d$', q(s$time), ' <= window, d$', q(s$event), ', 0)

', lrt, '

', fits, '

# Hazard ratios with 95% CI (log scale, then exponentiated)
', coefs, '
data.frame(HR = exp(beta), lower = exp(beta - 1.96 * se), upper = exp(beta + 1.96 * se))

# Proportional hazards, on the fixed-effects fit
cox.zph(coxph(Surv(time, event) ~ ', if (nested) 'within/group' else 'group', st, ', data = d))
')
}

# ------------------------------------------------------------------ downloads
# Files are made in R and handed to the browser as a data URL. Shiny's downloadHandler is not used:
# under shinylive it depends on the service worker, and fails (a 404 page saved as .html) whenever the
# worker is not active, for example after a hard reload.
dl_button <- function(id, label) actionButton(id, label, icon = icon("download"), class = "btn-outline-secondary btn-sm me-1")
DL_JS <- "
Shiny.addCustomMessageHandler('send-file', function(m) {
  var a = document.createElement('a');
  a.href = 'data:' + m.mime + ';base64,' + m.data;
  a.download = m.name;
  document.body.appendChild(a); a.click(); a.remove();
});"
send_file <- function(session, name, mime, write_fun) {
  f <- tempfile(fileext = paste0(".", tools::file_ext(name)))
  write_fun(f)
  data <- jsonlite::base64_enc(readBin(f, "raw", file.info(f)$size))
  session$sendCustomMessage("send-file", list(name = name, mime = mime, data = gsub("\n", "", data)))
}

# ------------------------------------------------------------------ UI
ui <- page_sidebar(
  title = span("Survival after infection ",
               span(style = "font-size:0.65em; font-weight:400; opacity:0.7;", paste0("v", APP_VERSION))),
  tags$head(tags$script(HTML(DL_JS)), tags$style(HTML("select.shiny-input-select:not(.selectized) { appearance: auto; -webkit-appearance: menulist; }"))),
  sidebar = sidebar(width = 330,
    h6("1. Data"),
    fileInput("file", NULL, accept = c(".csv", ".txt", ".tsv"), placeholder = "One row per fly"),
    div("Or try an example:"),
    actionLink("use_real", "Canton-S males and females (real data)"), br(),
    actionLink("use_sim", "Three lines, several boxes per day (simulated)"),
    div(class = "small text-muted mt-2", textOutput("data_info")),
    selectInput("filter_col", "Keep only rows where (optional)", NULL, selectize = FALSE),
    selectizeInput("filter_vals", NULL, choices = NULL, multiple = TRUE,
                   options = list(placeholder = "values to keep")),
    hr(),
    h6("2. Columns"),
    selectInput("time", "Time of death or censoring", NULL),
    selectInput("event", "Event (1 = died, 0 = censored)", NULL),
    selectInput("group", "Compare (fixed effect)", NULL),
    selectInput("ref", "Reference group: the least susceptible", NULL),
    div(class = "small text-muted", style = "margin-top:-0.6rem; margin-bottom:0.8rem",
        "Take the group that survives best, so that hazard ratios are above one and read in one direction (see the protocol).",
        textOutput("mortality", inline = TRUE)),
    selectInput("within", "Compare within each level of (optional)", NULL, selectize = FALSE),
    selectInput("stratum", "Day of injection (stratum, optional)", NULL, selectize = FALSE),
    selectInput("box", "Box (random effect)", NULL, selectize = FALSE),
    hr(),
    h6("3. Model"),
    radioButtons("model", NULL,
                 c("Cox model with stratum (coxph)" = "coxph",
                   "Mixed Cox model, box as random effect (coxme)" = "coxme")),
    uiOutput("coxme_note"),
    numericInput("start", "Analyse deaths from (empty = from injection)", value = NA, min = 0),
    numericInput("window", "Analyse deaths up to (empty = whole period)", value = NA, min = 0),
    textInput("unit", "Time unit", "days"),
    textInput("xlab", "x-axis label", "Days post-injection")
  ),
  uiOutput("messages"),
  navset_card_underline(
    nav_panel("Plots",
      plotOutput("plots", height = "430px"),
      div(class = "d-flex align-items-end flex-wrap gap-2",
          dl_button("dl_pdf", "PDF"), dl_button("dl_png", "PNG"),
          if (has_svglite) dl_button("dl_svg", "SVG"),
          div(style = "width: 13rem", selectInput("fig_w", "Width of the saved figure", FIG_WIDTHS,
                                                  selected = 174, selectize = FALSE)),
          div(style = "width: 8rem", numericInput("fig_h", "Height (mm)", round(174 * 4.5 / 9),
                                                   min = 20, max = 300, step = 5)),
          div(style = "width: 7rem", numericInput("fig_pt", "Font (pt)", 8, min = 4, max = 16, step = 0.5))),
      p(class = "small text-muted mt-1",
        "The saved figure is that many millimetres wide with text at that many points, ready to place without resizing. ",
        "Cell Press columns are 85, 114 and 174 mm and ask for 6 to 8 pt. To take up less of the page, narrow the figure ",
        "rather than flatten it: flattening compresses the y axis and makes a real difference look smaller.")),
    nav_panel("Results",
      h6("Hazard ratios"), tableOutput("hr_table"),
      h6("Likelihood ratio test"), tableOutput("lrt_table"),
      h6("Flies and deaths"), tableOutput("count_table"),
      h6("Proportional hazards (cox.zph)"), tableOutput("zph_table"),
      p(class = "text-muted small",
        "A non-significant test is weak evidence when deaths fall on a few scorings, as with daily scoring.",
        "What matters in practice is whether the survival curves cross."),
      dl_button("dl_results", "Results (CSV)")),
    nav_panel("Methods text", verbatimTextOutput("methods"), dl_button("dl_methods", "Text")),
    nav_panel("R code", verbatimTextOutput("rcode"), dl_button("dl_code", "R script")),
    nav_panel("Data", tableOutput("preview"))
  )
)

# ------------------------------------------------------------------ server
server <- function(input, output, session) {
  rv <- reactiveValues(d = NULL, name = NULL)

  observeEvent(input$file, {
    d <- tryCatch(read_any(input$file$datapath), error = function(e) NULL)
    if (is.null(d)) { showNotification("This file could not be read as a table.", type = "error"); return() }
    rv$d <- d; rv$name <- input$file$name
  })
  observeEvent(input$use_real, { rv$d <- read_any(EXAMPLES[["real"]]); rv$name <- EXAMPLES[["real"]] })
  observeEvent(input$use_sim,  { rv$d <- read_any(EXAMPLES[["sim"]]);  rv$name <- EXAMPLES[["sim"]] })

  # rows kept by the optional filter
  dat <- reactive({
    req(rv$d); d <- rv$d
    if (nzchar(input$filter_col %||% "") && length(input$filter_vals))
      d <- d[as.character(d[[input$filter_col]]) %in% input$filter_vals, , drop = FALSE]
    d
  })
  observeEvent(input$filter_col, {
    vals <- if (nzchar(input$filter_col)) sort(unique(as.character(rv$d[[input$filter_col]]))) else character(0)
    updateSelectizeInput(session, "filter_vals", choices = vals, selected = vals)
  }, ignoreInit = TRUE)

  observeEvent(rv$d, {
    cols <- names(rv$d); none <- c("(none)" = "")
    updateSelectInput(session, "time", choices = cols, selected = guess(cols, c("Time_to_day", "Time_to_death", "Time", "time", "Time_post_injection")))
    updateSelectInput(session, "event", choices = cols, selected = guess(cols, c("Censor", "Status", "status", "Event", "event")))
    updateSelectInput(session, "group", choices = cols, selected = guess(cols, c("Sex", "Genotype", "Treatment")))
    updateSelectInput(session, "within", choices = c(none, cols), selected = "")
    updateSelectInput(session, "filter_col", choices = c(none, cols), selected = "")
    updateSelectInput(session, "stratum", choices = c(none, cols), selected = guess(cols, c("Day_of_injection", "Day", "Experiment")))
    updateSelectInput(session, "box", choices = c(none, cols), selected = guess(cols, c("Box_ID", "Box", "box")))
    t <- suppressWarnings(as.numeric(rv$d[[guess(cols, c("Time_to_day", "Time_to_death", "Time", "time", "Time_post_injection"))]]))
    if (length(t) && any(is.finite(t))) updateNumericInput(session, "window", value = NA, max = max(t, na.rm = TRUE))
  })

  observeEvent(list(dat(), input$group), {
    req(nzchar(input$group))
    lv <- sort(unique(as.character(dat()[[input$group]])))
    cur <- isolate(input$ref)
    updateSelectInput(session, "ref", choices = c("Choose the reference group" = "", lv),
                      selected = if (!is.null(cur) && cur %in% lv) cur else "")
  })
  # mortality of each group over the analysed window, to help choose the reference
  output$mortality <- renderText({
    req(rv$d, nzchar(input$group), nzchar(input$time), nzchar(input$event))
    d <- dat(); t <- suppressWarnings(as.numeric(d[[input$time]])); e <- suppressWarnings(as.numeric(d[[input$event]]))
    w <- if (is.null(input$window) || is.na(input$window)) Inf else input$window
    died <- e == 1 & t <= w
    m <- tapply(died, as.character(d[[input$group]]), mean, na.rm = TRUE)
    m <- sort(m)
    paste0(" Mortality", if (is.finite(w)) paste0(" up to ", w, " ", input$unit) else "", ": ",
           paste(sprintf("%s %.0f%%", names(m), 100 * m), collapse = ", "), ".")
  })

  output$data_info <- renderText({
    if (is.null(rv$d)) return("No data loaded.")
    n <- nrow(dat())
    sprintf("%s: %d flies%s, %d columns.", rv$name, nrow(rv$d), if (n < nrow(rv$d)) sprintf(" (%d kept by the filter)", n) else "", ncol(rv$d))
  })
  output$coxme_note <- renderUI({
    if (!has_coxme) p(class = "text-danger small", "The coxme package is not available here: only the Cox model with stratum can be fitted.")
  })

  settings <- reactive({
    w <- if (is.null(input$window) || is.na(input$window)) Inf else input$window
    t0 <- if (is.null(input$start) || is.na(input$start)) 0 else input$start
    list(time = input$time, event = input$event, group = input$group, ref = input$ref,
         within = input$within, start = t0, stratum = input$stratum, box = input$box,
         model = if (input$model == "coxme" && has_coxme) "coxme" else "coxph",
         window = w, unit = input$unit, xlab = input$xlab,
         filter_col = input$filter_col %||% "", filter_vals = input$filter_vals %||% character(0))
  })

  checks <- reactive({
    req(rv$d); s <- settings()
    if (!nrow(dat())) return(list(problems = "The filter keeps no row: choose the values to keep.", warnings = character(0)))
    ch <- check_data(dat(), s$time, s$event, s$group, s$ref, s$stratum, s$box)
    if (s$model == "coxme" && !nzchar(s$box)) ch$problems <- c(ch$problems, "The mixed model needs a box column.")
    if (nzchar(s$within) && s$within == s$group)
      ch$problems <- c(ch$problems, sprintf("%s is chosen both to compare and to compare within: each level would then hold a single group. Set \"Compare within each level of\" to (none), or to another column.", s$group))
    if (is.finite(s$window) && s$start >= s$window)
      ch$problems <- c(ch$problems, "The start time is at or after the end of the window, so no fly is left to analyse.")
    d2 <- dat()
    if (s$start > 0 && nzchar(s$time)) {
      alive <- sum(suppressWarnings(as.numeric(d2[[s$time]])) > s$start, na.rm = TRUE)
      if (!alive) ch$problems <- c(ch$problems, sprintf("No fly is still alive at %s: choose an earlier start time.", s$start))
      else ch$warnings <- c(ch$warnings, sprintf("Starting at %s keeps the %d flies of %d still at risk then. The comparison is between survivors, so if mortality before that time differed between groups they are differently selected.", s$start, alive, nrow(d2)))
    }
    if (nzchar(s$within) && nzchar(s$group)) {
      tb <- table(as.character(d2[[s$within]]), as.character(d2[[s$group]]))
      if (any(tb == 0)) {
        e <- which(tb == 0, arr.ind = TRUE)
        ch$problems <- c(ch$problems, sprintf("These combinations hold no fly, so the model cannot be fitted: %s. Filter them out, or compare within another column.",
          paste(sprintf("%s with %s", rownames(tb)[e[, 1]], colnames(tb)[e[, 2]]), collapse = "; ")))
      }
    }
    if (nzchar(s$ref) && nzchar(s$group) && !s$ref %in% as.character(dat()[[s$group]])) ch$problems <- c(ch$problems, "Choose a reference group.")
    ch$no_ref <- !nzchar(s$ref %||% "")
    ch
  })

  results <- reactive({
    req(rv$d); ch <- checks(); req(!length(ch$problems), !ch$no_ref)
    analyse(dat(), settings())
  })

  output$messages <- renderUI({
    if (is.null(rv$d)) return(div(class = "alert alert-info", "Load a file with one row per fly, or try one of the examples."))
    ch <- checks()
    if (!length(ch$problems) && ch$no_ref)
      return(div(class = "alert alert-info", strong("Choose the reference group."),
                 " Take the least susceptible group, the one that survives best: hazard ratios are then above one, and mortality and load read in one direction. The mortality of each group is shown under the menu."))
    fit_err <- if (!length(ch$problems) && !ch$no_ref) {
      errs <- Filter(function(r) inherits(r$fit, "error"), results())
      vapply(errs, function(r) sprintf("%s: the model could not be fitted (%s).", r$name, conditionMessage(r$fit)), "")
    } else character(0)
    tagList(
      if (length(ch$problems)) div(class = "alert alert-danger", tags$ul(lapply(ch$problems, tags$li))),
      if (length(c(ch$warnings, fit_err))) div(class = "alert alert-warning", tags$ul(lapply(c(ch$warnings, fit_err), tags$li))))
  })

  both_plots <- reactive({
    res <- results(); s <- settings()
    p1 <- plot_survival(res, s); p2 <- plot_hr(res, s)
    if (is.null(p2)) p1 else p1 + p2 + plot_layout(widths = c(3, 2))   # close to the drawn widths, so little space is left over
  })
  output$plots <- renderPlot(both_plots(), res = 96)

  hr_tab <- reactive({
    res <- results()
    do.call(rbind, lapply(res, function(r) {
      if (inherits(r$fit, "error")) return(NULL)
      h <- r$fit$hr
      data.frame(Panel = r$name, Group = h$Group, `log HR` = round(h$beta, 3), SE = round(h$se, 3),
                 HR = round(h$HR, 2), `95% CI` = ifelse(h$se == 0, "reference", sprintf("%.2f to %.2f", h$HR_lower, h$HR_upper)),
                 `p (Wald)` = fmt_p(h$p_wald), check.names = FALSE)
    }))
  })
  output$hr_table <- renderTable({ h <- hr_tab(); if (!nzchar(settings()$within)) h$Panel <- NULL; h })
  output$lrt_table <- renderTable({
    do.call(rbind, lapply(results(), function(r) if (!inherits(r$fit, "error"))
      data.frame(Panel = r$name, Chisq = round(r$fit$lrt$Chisq, 2), df = r$fit$lrt$df, p = fmt_p(r$fit$lrt$p),
                 `Box SD (log hazard)` = if (is.na(r$fit$re_sd[1])) "" else round(r$fit$re_sd[1], 3), check.names = FALSE)))
  })
  output$count_table <- renderTable({
    do.call(rbind, lapply(results(), function(r) cbind(Panel = r$name, r$counts)))
  })
  output$zph_table <- renderTable({
    do.call(rbind, lapply(results(), function(r) if (!inherits(r$fit, "error") && !is.null(r$fit$zph))
      cbind(Panel = r$name, transform(r$fit$zph, Chisq = round(Chisq, 2), p = fmt_p(p)))))
  })

  methods <- reactive(methods_text(results(), settings(), nrow(dat())))
  output$methods <- renderText(methods())
  code <- reactive({ req(rv$d); r_code(settings(), rv$name, attr(rv$d, "sep") %||% ";") })
  output$rcode <- renderText(code())
  output$preview <- renderTable(head(dat(), 20))

  # the figure as it will be printed: the chosen width in mm, the font in points
  fig_mm <- reactive(as.numeric(input$fig_w %||% 174))
  fig_pt <- reactive({ v <- suppressWarnings(as.numeric(input$fig_pt)); if (is.na(v) || v <= 0) 8 else v })
  fig_h <- reactive({ v <- suppressWarnings(as.numeric(input$fig_h)); if (is.na(v) || v <= 0) NULL else v })
  observeEvent(input$fig_w, updateNumericInput(session, "fig_h",
    value = round(as.numeric(input$fig_w) * PUB_RATIO * 4.5 / 9)), ignoreInit = TRUE)
  save_fig <- function(f, p, ...) {
    d <- pub_size(fig_mm(), 9, 4.5, fig_h())
    ggsave(f, pub_figure(p, fig_pt(), fig_mm()), width = d$width, height = d$height, units = d$units, ...)
  }
  observeEvent(input$dl_pdf, send_file(session, "survival_plots.pdf", "application/pdf",
    function(f) save_fig(f, both_plots())))
  observeEvent(input$dl_png, send_file(session, "survival_plots.png", "image/png",
    function(f) save_fig(f, both_plots(), dpi = 600)))
  observeEvent(input$dl_svg, send_file(session, "survival_plots.svg", "image/svg+xml",
    function(f) save_fig(f, both_plots(), device = svglite::svglite)))
  observeEvent(input$dl_results, send_file(session, "survival_results.csv", "text/csv",
    function(f) write.table(hr_tab(), f, sep = ";", row.names = FALSE)))
  observeEvent(input$dl_methods, send_file(session, "survival_methods.txt", "text/plain",
    function(f) writeLines(methods(), f)))
  observeEvent(input$dl_code, send_file(session, "survival_analysis.R", "text/plain",
    function(f) writeLines(code(), f)))
}

shinyApp(ui, server)
