# Observed annual node minima, averaged equally over all available nodes.
# Rscript Code/R/Pfyn_soil_peak_drying.R
# In RStudio: source("Pfyn_soil_peak_drying.R"); peaks <- run_pfyn_peak_drying()
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(readr)
  library(ggplot2)
})

peak_config <- function(root = getwd()) {
  repeat {
    if (file.exists(file.path(root, "Data/Pfyn/PFY_daily_all_swp.csv"))) break
    parent <- dirname(root)
    if (parent == root) stop("Run from the project root or Code/R.")
    root <- parent
  }
  list(input = file.path(root, "Data/Pfyn/PFY_daily_all_swp.csv"),
       output = file.path(root, "Results/Pfyn_soil_peak_drying"),
       years = 2016:2023, depths = c(10, 80),
       seasons = list(Apr_Oct = 4:10, full_year = 1:12),
       primary_season = "Apr_Oct", first_late_years = 2017:2021,
       alpha = .05, r_library = file.path(root, "Code/R/.library"))
}

peak_read <- function(config) {
  raw <- read_csv(config$input, show_col_types = FALSE)
  trt <- if ("meta" %in% names(raw)) "meta" else "treatment"
  d <- raw %>% mutate(date = as.Date(date),
    treatment = recode(as.character(.data[[trt]]), irrigation_stop = "stop")) %>%
    filter(para == "SWP", year(date) %in% config$years, depth %in% config$depths,
           treatment %in% c("control", "stop")) %>%
    transmute(date, depth, node = as.character(node), plot = as.character(plot), treatment, SWP = value)
  if (anyDuplicated(d[c("date", "depth", "node")])) stop("Resolve duplicate node/depth/day records.")
  mapping <- distinct(d, node, plot, treatment)
  if (anyNA(mapping) || anyDuplicated(mapping$node)) stop("Each node must have one treatment.")
  if (!all(c("control", "stop") %in% mapping$treatment)) stop("Both treatments are required.")
  units <- distinct(mapping, plot, treatment)
  if (anyDuplicated(units$plot) || any((count(units, treatment))$n != 3L))
    stop("Inference expects three uniquely mapped plots per treatment.")
  # Explicit calendar days make coverage descriptive even for absent records.
  crossing(date = seq(as.Date(paste0(min(config$years), "-01-01")),
                      as.Date(paste0(max(config$years), "-12-31")), by = "day"),
           depth = config$depths, node = mapping$node) %>%
    filter(year(date) %in% config$years) %>% left_join(mapping, by = "node") %>%
    left_join(select(d, date, depth, node, SWP), by = c("date", "depth", "node")) %>%
    mutate(year = year(date), month = month(date))
}

peak_extract_nodes <- function(data, months) {
  data %>% filter(month %in% months) %>% arrange(date) %>%
    group_by(year, depth, treatment, node) %>% group_modify(function(.x, .y) {
      ok <- is.finite(.x$SWP)
      i <- if (any(ok)) which.min(replace(.x$SWP, !ok, NA_real_)) else NA_integer_
      tibble(value = if (is.finite(i)) .x$SWP[i] else NA_real_,
        peak_date = if (is.finite(i)) .x$date[i] else as.Date(NA),
        n_days = nrow(.x), n_observed = sum(ok), coverage = mean(ok))
    }) %>% ungroup()
}

peak_average_nodes <- function(nodes) {
  nodes %>% group_by(season, year, depth, treatment) %>%
    summarise(n_nodes = sum(is.finite(value)),
      severity = if (any(is.finite(value))) mean(value[is.finite(value)]) else NA_real_,
      .groups = "drop") %>%
    pivot_wider(names_from = treatment, values_from = c(severity, n_nodes), names_glue = "{treatment}_{.value}") %>%
    rename(control = control_severity, stop = stop_severity,
      n_control_nodes = control_n_nodes, n_stop_nodes = stop_n_nodes) %>%
    mutate(difference = stop - control)
}

peak_sign_intervals <- function(d) {
  d <- d %>% arrange(year)
  good <- which(is.finite(d$difference) & d$difference != 0)
  if (length(good) < 2) return(tibble(from_year = integer(), to_year = integer(), direction = character()))
  a <- head(good, -1); b <- tail(good, -1)
  keep <- sign(d$difference[a]) != sign(d$difference[b])
  tibble(from_year = d$year[a[keep]], to_year = d$year[b[keep]],
    direction = if (any(keep)) ifelse(d$difference[b[keep]] > 0,
      "negative_to_positive", "positive_to_negative") else character())
}

# Plots define dependence for inference; every point estimate still averages nodes.
peak_bootstrap_design <- function(mapping) {
  units <- distinct(mapping, plot, treatment) %>% arrange(treatment, plot)
  counts <- as.matrix(expand.grid(rep(list(0:3), 3)))
  counts <- counts[rowSums(counts) == 3, , drop = FALSE]
  prob <- apply(counts, 1, function(x) factorial(3)/prod(factorial(x)) * (1/3)^3)
  pairs <- expand.grid(control_draw = seq_len(nrow(counts)), stop_draw = seq_len(nrow(counts)))
  design <- tibble(draw = seq_len(nrow(pairs)),
    probability = prob[pairs$control_draw] * prob[pairs$stop_draw])
  long <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
    bind_rows(lapply(c("control", "stop"), function(trt) {
      plots <- units$plot[units$treatment == trt]
      if (length(plots) != 3L) stop("Three plots per treatment are required.")
      k <- pairs[[paste0(trt, "_draw")]][i]
      tibble(draw = i, plot = plots, count = as.integer(counts[k, ]))
    }))
  })) %>% left_join(design, by = "draw")
  stopifnot(abs(sum(design$probability)-1) < 1e-12)
  long
}

peak_bootstrap <- function(nodes) {
  design <- peak_bootstrap_design(nodes)
  # Duplicate each whole plot by its resampling count. Averaging over the
  # resulting nodes preserves equal-node weights, including unequal node counts.
  draws <- bind_rows(lapply(unique(design$draw), function(b) {
    counts <- filter(design, draw == b)
    selected <- uncount(select(counts, plot, count), count)
    x <- inner_join(nodes, selected, by = "plot", relationship = "many-to-many")
    peak_average_nodes(x) %>% mutate(draw = b, probability = counts$probability[1])
  }))
  list(design = design, draws = draws)
}

peak_weighted_quantile <- function(x, w, p) {
  good <- is.finite(x) & is.finite(w) & w > 0
  if (!any(good)) return(NA_real_)
  o <- order(x[good]); v <- x[good][o]; q <- w[good][o]/sum(w[good])
  v[which(cumsum(q) >= p - 1e-14)[1]]
}

peak_bootstrap_intervals <- function(draws, keys, config) {
  draws %>% group_by(across(all_of(keys))) %>% summarise(
    bootstrap_lower = peak_weighted_quantile(difference, probability, config$alpha/2),
    bootstrap_upper = peak_weighted_quantile(difference, probability, 1-config$alpha/2),
    bootstrap_fraction_positive = sum(probability[is.finite(difference) & difference > 0]) /
      sum(probability[is.finite(difference)]), .groups = "drop")
}

# Each year receives equal weight within a period. Candidate first late years
# are explicitly exploratory; all searched splits are retained.
peak_period_scan <- function(summary, config) {
  summary %>% group_by(season, depth) %>% group_modify(function(.x, .y) {
    bind_rows(lapply(config$first_late_years, function(cut) {
      early <- filter(.x, year < cut); late <- filter(.x, year >= cut)
      if (!nrow(early) || !nrow(late) || any(!is.finite(c(early$difference, late$difference))))
        stop("Every searched split requires finite annual contrasts in both periods.")
      tibble(first_late_year = cut, early_years = paste(range(early$year), collapse = "–"),
        late_years = paste(range(late$year), collapse = "–"),
        early_difference = mean(early$difference), late_difference = mean(late$difference),
        difference = late_difference - early_difference)
    }))
  }) %>% ungroup()
}

peak_change_tests <- function(nodes, config) {
  if (!requireNamespace("clubSandwich", quietly = TRUE))
    stop("Install clubSandwich into config$r_library; see Pfyn_soil_gam_workflow.md.")
  tests <- nodes %>% filter(is.finite(value)) %>% group_by(season, depth) %>%
    group_modify(function(.x, .y) {
      z <- mutate(.x, cell = factor(paste(treatment, year, sep = "_")))
      fit <- lm(value ~ 0 + cell, data = z)
      V <- clubSandwich::vcovCR(fit, cluster = z$plot, type = "CR2")
      bind_rows(lapply(config$first_late_years, function(cut) {
        yrs <- sort(unique(z$year)); early <- yrs[yrs < cut]; late <- yrs[yrs >= cut]
        L <- setNames(rep(0, length(coef(fit))), names(coef(fit)))
        for (trt in c("control", "stop")) {
          sign <- if (trt == "stop") 1 else -1
          L[paste0("cell", trt, "_", early)] <- -sign/length(early)
          L[paste0("cell", trt, "_", late)] <- sign/length(late)
        }
        if (length(L) != length(coef(fit)) || anyNA(coef(fit))) stop("Incomplete treatment/year cells.")
        constraint <- matrix(L, nrow = 1, dimnames = list(NULL, names(L)))
        test <- clubSandwich::Wald_test(fit, constraints = constraint, vcov = V, test = "HTZ")
        estimate <- sum(L * coef(fit)); se <- sqrt(drop(constraint %*% V %*% t(constraint)))
        df <- test$df_denom[1]
        tibble(first_late_year = cut, estimate, se, df, p_value = test$p_val[1],
          cr2_lower = estimate - qt(1-config$alpha/2, df)*se,
          cr2_upper = estimate + qt(1-config$alpha/2, df)*se,
          n_plots = n_distinct(z$plot))
      }))
    }) %>% ungroup() %>% group_by(season) %>% mutate(
      # One family per season: all five splits and both depths. Primary inference
      # is Apr_Oct; the full-year family is a separately labelled sensitivity.
      n_tests = n(), p_holm = p.adjust(p_value, "holm"),
      family_lower = estimate - qt(1-config$alpha/(2*n_tests), df)*se,
      family_upper = estimate + qt(1-config$alpha/(2*n_tests), df)*se) %>% ungroup()
  tests
}

peak_influence <- function(nodes, baseline, config) {
  specs <- bind_rows(
    distinct(nodes, node, treatment) %>% transmute(omission_type = "node", omitted = node, omitted_treatment = treatment),
    distinct(nodes, plot, treatment) %>% transmute(omission_type = "plot", omitted = plot, omitted_treatment = treatment))
  annual <- bind_rows(lapply(seq_len(nrow(specs)), function(i) {
    spec <- specs[i, ]
    kept <- if (spec$omission_type == "node") filter(nodes, node != spec$omitted) else filter(nodes, plot != spec$omitted)
    peak_average_nodes(kept) %>% mutate(omission_type = spec$omission_type,
      omitted = spec$omitted, omitted_treatment = spec$omitted_treatment)
  })) %>% left_join(select(baseline, season, year, depth, baseline_difference = difference),
    by = c("season", "year", "depth")) %>%
    mutate(change_from_full = difference - baseline_difference,
      sign_flip = is.finite(difference) & is.finite(baseline_difference) & sign(difference) != sign(baseline_difference))
  ranking <- annual %>% group_by(season, depth, omission_type, omitted, omitted_treatment) %>%
    summarise(max_abs_change = max(abs(change_from_full)),
      year_max_change = year[which.max(abs(change_from_full))],
      mean_abs_change = mean(abs(change_from_full)), n_year_sign_flips = sum(sign_flip), .groups = "drop") %>%
    arrange(season, depth, omission_type, desc(max_abs_change))
  crossings <- annual %>% group_by(season, depth, omission_type, omitted) %>% group_modify(function(.x, .y) {
    a <- peak_sign_intervals(.x); b <- peak_sign_intervals(mutate(.x, difference = baseline_difference))
    encode <- function(x) if (!nrow(x)) "none" else paste(paste(x$from_year, x$to_year, x$direction, sep = ":"), collapse = "; ")
    tibble(crossings = encode(a), full_crossings = encode(b), crossing_pattern_changed = encode(a) != encode(b))
  }) %>% ungroup()
  scan <- annual %>% group_by(omission_type, omitted) %>% group_modify(~peak_period_scan(.x, config)) %>% ungroup()
  list(annual = annual, ranking = left_join(ranking, crossings,
    by = c("season", "depth", "omission_type", "omitted")), period_scan = scan)
}

peak_report <- function(results) {
  cfg <- results$config
  primary <- filter(results$summary, season == cfg$primary_season)
  lines <- c("Peak severity is each node's actual observed minimum daily SWP, averaged equally across all available nodes within treatment, year and depth.", "",
    paste("Input:", basename(cfg$input), "; MD5:", tools::md5sum(cfg$input)),
    sprintf("Years: %s–%s. Primary season: %s. Full-year results are a secondary sensitivity.",
      min(cfg$years), max(cfg$years), cfg$primary_season), "",
    "Each node with at least one finite QC-retained value contributes one minimum. Tied minima use the first date. There is no additional coverage screen or missingness sensitivity. Positive Stop - Control means the stop treatment has a less negative average minimum. Plot membership is used only for resampling, dependence in the statistical test, and plot-omission influence checks; the point estimates always average nodes directly.", "",
    "Annual differences and exploratory whole-plot bootstrap percentile intervals:", "",
    "| Year | Depth (cm) | Control nodes | Stop nodes | Stop - Control (kPa) | Bootstrap 95% interval |",
    "| --- | --- | --- | --- | --- | --- |")
  for (i in seq_len(nrow(primary))) {
    z <- primary[i, ]
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %.1f | %.1f to %.1f |", z$year, z$depth,
      z$n_control_nodes, z$n_stop_nodes, z$difference, z$bootstrap_lower, z$bootstrap_upper))
  }
  lines <- c(lines, "", "The bootstrap enumerates all 100 distinct combinations of plot resampling counts with their correct multinomial probabilities. Three plots are sampled with replacement within each treatment, retaining every node, year and depth together. Each sampled plot copy contributes all its available node minima, then the same equal-node mean is calculated. Annual intervals are pointwise and exploratory with only three plots per treatment. This preserves the observed dependence within plots across sensors, years and depths, conditional on the recorded weather years and retained observations; it does not establish independence between plots. Bootstrap fractions above zero and best-split frequencies are resampling descriptions, not p-values or posterior probabilities.", "",
    "Individual-location influence:", "",
    "The workflow removes each node in turn across all years/depths, recalculates the same mean, and repeats for each whole plot. influence_annual.csv gives every omission's contrast, change from the full estimate and sign flips. influence_ranking.csv ranks maximum absolute changes and records whether the annual crossing pattern changes. A node with no values at a depth has zero influence there. influence_period_scan.csv shows effects of omission on every period comparison.", "",
    "| Depth (cm) | Omission | Location | Largest absolute change (kPa) | Year | Years with sign flips | Crossing pattern changed |",
    "| --- | --- | --- | --- | --- | --- | --- |")
  top <- results$influence$ranking %>% filter(season == cfg$primary_season) %>%
    group_by(depth, omission_type) %>% slice_max(max_abs_change, n = 3, with_ties = FALSE) %>% ungroup()
  for (i in seq_len(nrow(top))) {
    z <- top[i, ]
    lines <- c(lines, sprintf("| %s | %s | %s | %.1f | %s | %s | %s |", z$depth,
      z$omission_type, z$omitted, z$max_abs_change, z$year_max_change, z$n_year_sign_flips, z$crossing_pattern_changed))
  }
  lines <- c(lines, "", "Exploratory early-to-late change test:", "",
    paste("Candidate first late years:", paste(cfg$first_late_years, collapse = ", "),
      ". Earlier years form the early period; the candidate year and subsequent years form the late period."), "",
    "A 2017 first-late-year split uses 2016 alone as its early period. Larger effects at boundary splits can therefore depend on a single early year. The scan selects the largest increase in kPa, not the smallest p-value.", "",
    "The effect is mean annual Stop - Control in the late period minus its mean in the early period, with equal year weights within each period. The selected split maximizes this increase separately at each depth. Every candidate is retained in period_change_tests.csv. This is a search informed by the observed data; the selected year is not an estimated mechanistic breakpoint or proof of reversal.", "",
    "A saturated treatment-by-year linear model of node minima reproduces every equal-node annual treatment mean exactly. CR2 variance clustered by plot and the single-contrast HTZ/Satterthwaite approximation allow unrestricted dependence within plots across nodes and years, with a working independence target for the small-sample adjustment. This is an approximate association test with six independent plots assumed, not a design-based randomization test. No treatment-label permutation is performed because the historical assignment/restrictions have not been validated for this subset.", "",
    "Two-sided raw p-values are accompanied by Holm adjustments across all searched splits and both depths within a season (10 tests by default). The primary family is Apr_Oct. Full-year results form a separately labelled sensitivity family. Pointwise CR2 intervals are exported together with Bonferroni family intervals using the same searched family; use the latter for a selected split. All inferential calibration remains approximate with six plots. Increasing late-versus-early differences does not alone establish a supported negative-to-positive reversal.", "",
    "| Depth (cm) | Early years | Late years | Early difference | Late difference | Increase (kPa) | CR2 df | Raw p | Holm p | Family 95% interval |",
    "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
  best <- filter(results$scan, season == cfg$primary_season, selected)
  for (i in seq_len(nrow(best))) {
    z <- best[i, ]
    lines <- c(lines, sprintf("| %s | %s | %s | %.1f | %.1f | %.1f | %.2f | %.4f | %.4f | %.1f to %.1f |",
      z$depth, z$early_years, z$late_years, z$early_difference, z$late_difference, z$difference,
      z$df, z$p_value, z$p_holm, z$family_lower, z$family_upper))
  }
  lines <- c(lines, "", "period_split_bootstrap_frequencies.csv records how frequently each split maximizes the increase under the same paired whole-plot resamples (ties divide that draw's probability equally). Bootstrap intervals in period_change_tests.csv are pointwise for each fixed split and do not adjust for selecting the largest result; family CR2 intervals do account for the searched family approximately.", "",
    "Start with 09_node_influence.png, 10_node_omission_contrasts.png, 11_plot_influence.png and 12_period_change_scan.png. The original treatment curves remain in 08_primary_peak_severity.png. All node minima and dates remain in observed_node_minima.csv. No precise continuous crossing date is fitted.", "",
    "Methods: [Pustejovsky and Tipton, small-sample cluster-robust inference](https://doi.org/10.1080/07350015.2016.1247004); [clubSandwich Wald tests](https://jepusto.github.io/clubSandwich/reference/Wald_test.html); [cluster bootstrap sampling](https://pmc.ncbi.nlm.nih.gov/articles/PMC5965657/).")
  writeLines(lines, file.path(cfg$output, "Interpretation.md"))
}

run_pfyn_peak_drying <- function(config = peak_config()) {
  stopifnot(config$primary_season %in% names(config$seasons),
    all(config$first_late_years > min(config$years)),
    all(config$first_late_years <= max(config$years)), !anyDuplicated(config$first_late_years))
  if (dir.exists(config$r_library)) .libPaths(c(config$r_library, .libPaths()))
  if (!requireNamespace("clubSandwich", quietly = TRUE))
    stop("clubSandwich is required; see installation instructions in Pfyn_soil_gam_workflow.md.")
  dir.create(config$output, recursive = TRUE, showWarnings = FALSE)
  data <- peak_read(config)
  nodes <- bind_rows(lapply(names(config$seasons), function(season) {
    peak_extract_nodes(data, config$seasons[[season]]) %>% mutate(season = season)
  })) %>% left_join(distinct(data, node, plot), by = "node")
  summary <- peak_average_nodes(nodes)
  message("Enumerating paired whole-plot bootstrap and location omissions...")
  bootstrap <- peak_bootstrap(nodes)
  summary <- left_join(summary, peak_bootstrap_intervals(bootstrap$draws,
    c("season", "depth", "year"), config), by = c("season", "depth", "year"))
  changes <- summary %>% group_by(season, depth) %>% group_modify(~peak_sign_intervals(.x)) %>% ungroup()
  influence <- peak_influence(nodes, summary, config)
  message("Testing all candidate period splits with CR2 small-sample inference...")
  scan <- left_join(peak_period_scan(summary, config), peak_change_tests(nodes, config),
    by = c("season", "depth", "first_late_year"))
  stopifnot(max(abs(scan$difference - scan$estimate)) < 1e-8)
  boot_scan <- bootstrap$draws %>% group_by(draw, probability) %>%
    group_modify(~peak_period_scan(.x, config)) %>% ungroup()
  scan <- scan %>% left_join(peak_bootstrap_intervals(boot_scan,
    c("season", "depth", "first_late_year"), config), by = c("season", "depth", "first_late_year")) %>%
    group_by(season, depth) %>% arrange(first_late_year, .by_group = TRUE) %>%
    mutate(selected = row_number() == which.max(difference)) %>% ungroup()
  split_frequencies <- boot_scan %>% group_by(season, depth, draw) %>%
    arrange(first_late_year, .by_group = TRUE) %>% slice_max(difference, n = 1, with_ties = TRUE) %>%
    mutate(probability = probability/n()) %>% ungroup() %>%
    group_by(season, depth, first_late_year) %>% summarise(frequency = sum(probability), .groups = "drop") %>%
    complete(season, depth, first_late_year = config$first_late_years, fill = list(frequency = 0))
  results <- list(config = config, node_features = nodes, summary = summary, changes = changes,
    bootstrap = bootstrap, influence = influence, scan = scan, bootstrap_scan = boot_scan,
    split_frequencies = split_frequencies)
  output <- list(observed_node_minima = nodes, annual_peak_contrasts = summary,
    annual_peak_severity = filter(summary, season == config$primary_season),
    annual_sign_change_intervals = changes, bootstrap_plot_design = bootstrap$design,
    bootstrap_annual_draws = bootstrap$draws, influence_annual = influence$annual,
    influence_ranking = influence$ranking, influence_period_scan = influence$period_scan,
    period_change_tests = scan, period_change_bootstrap = boot_scan,
    period_split_bootstrap_frequencies = split_frequencies)
  for (name in names(output)) write_csv(output[[name]], file.path(config$output, paste0(name, ".csv")))
  save <- function(name, p) ggsave(file.path(config$output, name), p, width = 10, height = 7, dpi = 160)
  main <- filter(summary, season == config$primary_season)
  save("01_peak_contrasts.png", ggplot(main, aes(year, difference)) +
    geom_ribbon(aes(ymin = bootstrap_lower, ymax = bootstrap_upper), fill = "grey75", alpha = .5) +
    geom_hline(yintercept = 0, linetype = 2) + geom_line() + geom_point() +
    facet_wrap(~depth, ncol = 1, labeller = labeller(depth = function(x) paste(x, "cm"))) + theme_bw() +
    theme(axis.text = element_text(size = 12), axis.title = element_text(size = 14),
      strip.text = element_text(size = 12, face = "bold")) +
    labs(x = NULL, y = "Difference in minimum observed SWP\nIrrigation stop - Control (kPa)",
      title = NULL, subtitle = NULL))
  save("07_observed_node_minima.png", ggplot(nodes %>% filter(season == config$primary_season, is.finite(value)),
    aes(year, value, color = treatment, group = node)) + geom_line() + geom_point() +
    facet_wrap(~depth, ncol = 1, labeller = label_both) + theme_bw() +
    labs(x = "Year", y = "Observed node minimum SWP (kPa)", color = "Treatment"))
  save("08_primary_peak_severity.png", ggplot(main %>% pivot_longer(c(control, stop), names_to = "treatment", values_to = "SWP"),
    aes(year, SWP, color = treatment)) + geom_line() + geom_point() +
    facet_wrap(~depth, ncol = 1, labeller = label_both) + theme_bw() +
    labs(x = "Year", y = "Mean of observed node minima (kPa)", color = "Treatment"))
  for (type in c("node", "plot")) {
    z <- filter(influence$annual, season == config$primary_season, omission_type == type)
    save(if (type == "node") "09_node_influence.png" else "11_plot_influence.png",
      ggplot(z, aes(year, omitted, fill = change_from_full)) + geom_tile() +
        geom_point(data = filter(z, sign_flip), shape = 4, size = 2) +
        facet_wrap(~depth, ncol = 1, labeller = label_both) +
        scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) + theme_bw() +
        labs(x = "Year", y = paste("Omitted", type), fill = "Change (kPa)",
          subtitle = "Change in Stop - Control after omission; crosses mark annual sign flips"))
  }
  save("10_node_omission_contrasts.png", ggplot(filter(influence$annual,
    season == config$primary_season, omission_type == "node"), aes(year, difference, group = omitted)) +
    geom_hline(yintercept = 0, linetype = 2) + geom_line(color = "grey60") +
    geom_line(data = main, aes(group = 1), color = "black", linewidth = 1) +
    geom_point(data = main, aes(group = 1), color = "black") +
    facet_wrap(~depth, ncol = 1, labeller = label_both) + theme_bw() +
    labs(x = "Year", y = "Stop - Control (kPa)", subtitle = "Black: all nodes; grey: omit one node"))
  save("12_period_change_scan.png", ggplot(filter(scan, season == config$primary_season),
    aes(first_late_year, difference)) + geom_hline(yintercept = 0, linetype = 2) +
    geom_errorbar(aes(ymin = family_lower, ymax = family_upper), width = .12) +
    geom_line() + geom_point(aes(color = selected), size = 3) +
    scale_color_manual(values = c("FALSE" = "grey40", "TRUE" = "#b2182b"), guide = "none") +
    facet_wrap(~depth, ncol = 1, labeller = label_both) + theme_bw() +
    labs(x = "First year of later period", y = "Late minus early treatment difference (kPa)",
      subtitle = "Exploratory split search; approximate family 95% CR2 intervals; red = largest increase"))
  peak_report(results)
  capture.output(dput(config), file = file.path(config$output, "config.R"))
  capture.output(sessionInfo(), file = file.path(config$output, "sessionInfo.txt"))
  saveRDS(results, file.path(config$output, "peak_drying.rds"))
  print(main, n = Inf)
  message("Finished: ", file.path(config$output, "Interpretation.md"))
  invisible(results)
}

if (sys.nframe() == 0L) pfyn_peaks <- run_pfyn_peak_drying()
