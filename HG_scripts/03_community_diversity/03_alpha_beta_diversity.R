#!/usr/bin/env Rscript

# Configuration: input, output, metadata and seeds are supplied through existing CLI options.

# Purpose:
#     Calculate MAG alpha diversity and site/depth tests, Bray-Curtis and CLR-based beta
#     diversity, ordinations, PERMANOVA, dispersion checks and
#     sensitivity/leave-one-site-out outputs.
#
# Usage:
#    Rscript 02_alpha_beta_diversity.R --matrix /path/to/proportions.tsv --samples \
#        /path/to/samples.tsv --out /path/to/diversity
#
# Requirements:
#     R packages vegan, ggplot2, optparse; sample-by-cluster proportions TSV with
#     sample_id and sample metadata TSV with sample_id/site/depth_ft. Existing saved
#     diversity outputs are needed for --plots-only.

suppressPackageStartupMessages({
  library(optparse)
})

opts <- parse_args(OptionParser(option_list = list(
  make_option("--matrix", type = "character", help = "Sample-by-cluster proportions TSV with sample_id."), make_option("--samples", type = "character", help = "Sample metadata TSV with sample_id, site and depth_ft."),
  make_option("--out", type = "character", help = "Directory for diversity tables, figures and saved settings."), make_option("--epsilon", type = "double", default = 1e-5, help = "Pseudocount used for the standard CLR transformation."),
  make_option("--epsilon-grid", dest = "epsilon_grid", type = "character", default = "1e-6,1e-5,1e-4", help = "Comma-separated pseudocounts for CLR sensitivity checks."),
  make_option("--breadth", type = "double", default = .60, help = "Upstream presence-breadth cutoff recorded with these results."),
  make_option("--permutations", type = "integer", default = 9999, help = "Number of permutations used by the existing tests."),
  make_option("--seed", type = "integer", default = 2026, help = "Fixed random seed for reproducible permutations."),
  make_option("--robust-rank",
    dest = "robust_rank", type = "integer", default = NULL,
    help = "Matrix completion rank (default: min(3, smallest matrix dimension - 1))."
  ),
  make_option("--robust-iterations", dest = "robust_iterations", type = "integer", default = 100, help = "Iteration limit for robust CLR matrix completion."),
  make_option("--plots-only", dest = "plots_only", action = "store_true", default = FALSE, help = "Recreate plots from validated saved outputs in --out.")
)))
suppressPackageStartupMessages({library(vegan); library(ggplot2)})


cluster_vectors <- function(scores, features, label) {
  if (anyDuplicated(rownames(features)) || anyDuplicated(colnames(features)) ||

    !setequal(scores$sample_id, rownames(features))) stop("Cluster matrix does not match PCoA samples.")

  features <- features[scores$sample_id, , drop = FALSE]

  if (any(!is.finite(features))) stop("Nonfinite cluster values.")

  variable <- apply(features, 2, function(z) var(z) > 0)

  features <- features[, variable, drop = FALSE]

  if (!ncol(features)) stop("No variable clusters for biplot.")

  # Descriptive fits to the displayed axes, without permutation significance tests.

  axes <- as.matrix(scores[, c("Axis1", "Axis2")])

  axes <- sweep(axes, 2, colMeans(axes), "-")

  decomposition <- qr(axes)

  if (decomposition$rank < 1) stop("No variation in displayed ordination axes.")

  keep <- decomposition$pivot[seq_len(decomposition$rank)]

  fit <- envfit(axes[, keep, drop = FALSE], features, permutations = 0)

  fitted <- as.matrix(vegan::scores(fit, display = "vectors"))

  arrows <- matrix(0,
    nrow = nrow(fitted), ncol = 2,
    dimnames = list(rownames(fitted), c("Axis1", "Axis2"))
  )

  arrows[, keep] <- fitted

  result <- data.frame(
    cluster_id = rownames(arrows), Axis1 = arrows[, 1], Axis2 = arrows[, 2],
    r_squared = unname(fit$vectors$r),
    input_scale = if (label == "bray") "coverage_proportion" else if (label == "robust_aitchison") "completed_robust_CLR" else "CLR", row.names = NULL
  )

  result <- result[is.finite(result$r_squared) & is.finite(result$Axis1) & is.finite(result$Axis2), , drop = FALSE]

  result <- result[order(-result$r_squared, result$cluster_id), , drop = FALSE]

  result$rank <- seq_len(nrow(result))

  result$displayed <- result$rank <= 10 & result$r_squared > 0

  result
}

plot_pcoa <- function(scores, pct, label, path, vectors) {
  sites <- sort(unique(as.character(scores$site)))

  shapes <- c(16, 17, 15, 18, 3, 7, 8, 4, 0, 1, 2, 5, 6, 9, 10, 11, 12, 13, 14)

  if (length(sites) > length(shapes)) stop("Too many Sites for the PCoA shape palette.")

  scores$site <- factor(scores$site, levels = sites)

  arrows <- vectors[vectors$displayed, , drop = FALSE]

  # One common multiplier preserves relative arrow lengths within each plot.

  extent <- apply(abs(as.matrix(scores[, c("Axis1", "Axis2")])), 2, max)

  arrow_extent <- if (nrow(arrows)) apply(abs(as.matrix(arrows[, c("Axis1", "Axis2")])), 2, max) else c(0, 0)

  usable <- arrow_extent > 0 & extent > 0

  multiplier <- if (any(usable)) 0.70 * min(extent[usable] / arrow_extent[usable]) else 1

  arrows$Axis1 <- arrows$Axis1 * multiplier

  arrows$Axis2 <- arrows$Axis2 * multiplier

  arrows$hjust <- ifelse(arrows$Axis1 >= 0, 0, 1)

  arrows$label_x <- arrows$Axis1

  arrows$label_y <- arrows$Axis2

  # Spread labels vertically on either side, with leaders back to arrow tips.

  span <- vapply(scores[, c("Axis1", "Axis2")], function(z) diff(range(z)), numeric(1))

  for (side in c(FALSE, TRUE)) {
    ix <- which((arrows$Axis1 >= 0) == side)

    if (!length(ix)) next

    ix <- ix[order(arrows$Axis2[ix], arrows$cluster_id[ix])]

    yy <- arrows$Axis2[ix]

    gap <- max(span[2] * 0.055, 1e-8)

    if (length(ix) > 1) for (j in 2:length(ix)) yy[j] <- max(yy[j], yy[j - 1] + gap)

    yy <- yy - mean(yy - arrows$Axis2[ix])

    arrows$label_y[ix] <- yy

    arrows$label_x[ix] <- if (side) max(arrows$Axis1[ix]) + span[1] * 0.04 else min(arrows$Axis1[ix]) - span[1] * 0.04
  }

  p <- ggplot(scores, aes(Axis1, Axis2, color = depth_ft, shape = site)) +
    geom_point(size = 2.6) +
    scale_shape_manual(values = setNames(shapes[seq_along(sites)], sites)) +
    scale_color_viridis_c() +
    theme_bw(base_size = 12) +
    geom_segment(
      data = arrows, aes(x = 0, y = 0, xend = Axis1, yend = Axis2), inherit.aes = FALSE,
      color = "grey30", arrow = grid::arrow(length = grid::unit(0.15, "cm"))
    ) +
    geom_segment(
      data = arrows, aes(x = Axis1, y = Axis2, xend = label_x, yend = label_y),
      inherit.aes = FALSE, color = "grey65", linewidth = 0.3
    ) +
    geom_label(
      data = arrows, aes(label_x, label_y, label = cluster_id, hjust = hjust), inherit.aes = FALSE,
      size = 2.7, color = "grey20", fill = "white", show.legend = FALSE
    ) +
    coord_equal(clip = "off") +
    labs(
      title = paste(label, "PCoA biplot"),
      subtitle = "Top 10 cluster vectors by fit to displayed axes (descriptive)", x = sprintf("Axis 1 (%.1f%%)", pct[1]),
      y = sprintf("Axis 2 (%.1f%%)", pct[2]), color = "Depth (ft)", shape = "Site"
    )

  points <- ggplot_build(p)$data[[1]]

  if (nrow(points) != nrow(scores) || anyNA(points$shape))

    stop("PCoA plot does not contain all samples for ", label, ".")

  png(path, width = 1800, height = 1300, res = 220)

  on.exit(dev.off(), add = TRUE)

  print(p)
}

robust_clr <- function(z) {
  if (packageVersion("vegan") < "2.7.1")
    stop("Completed robust CLR requires vegan >= 2.7-1; update the pipeline environment.")
  if (is.null(opts$robust_rank)) opts$robust_rank <<- min(3L, min(dim(z)) - 1L)
  if (!is.finite(opts$robust_rank) || opts$robust_rank < 1 ||
    opts$robust_rank >= min(dim(z)))
    stop("--robust-rank must be positive and less than both matrix dimensions.")
  if (!is.finite(opts$robust_iterations) || opts$robust_iterations < 2)
    stop("--robust-iterations must be an integer of at least 2.")
  set.seed(opts$seed)
  result <- as.matrix(vegan::decostand(z,
    method = "rclr", impute = TRUE,
    ropt = opts$robust_rank, niter = opts$robust_iterations, tol = 1e-5
  ))
  if (!identical(dim(result), dim(z)) || any(!is.finite(result)))
    stop("Robust CLR matrix completion failed; inspect sparsity and rank.")
  dimnames(result) <- dimnames(z)
  result
}

if (isTRUE(opts$plots_only)) {
  if (is.null(opts$out) || !dir.exists(opts$out)) stop("--plots-only requires --out to name an existing diversity output directory.")

  if (!is.finite(opts$epsilon) || opts$epsilon <= 0 || opts$epsilon >= 0.01) stop("Invalid CLR epsilon.")

  saved_x <- as.matrix(read.delim(file.path(opts$out, "beta_input_proportions.tsv"),
    row.names = 1, check.names = FALSE
  ))

  storage.mode(saved_x) <- "double"

  if (any(!is.finite(saved_x)) || any(saved_x < 0)) stop("Invalid saved cluster proportions.")

  # Older pipeline runs contain only Bray and epsilon-based Aitchison results.
  labels <- c("bray", "aitchison")
  robust_files <- file.path(opts$out, paste0(
    "robust_aitchison_",
    c("pcoa_scores.tsv", "distance.tsv")
  ))
  if (any(file.exists(robust_files))) {
    if (!all(file.exists(robust_files))) stop("Incomplete saved robust Aitchison outputs.")
    labels <- c(labels, "robust_aitchison")
  }

  for (label in labels) {
    scores <- read.delim(file.path(opts$out, paste0(label, "_pcoa_scores.tsv")), stringsAsFactors = FALSE)

    d <- read.delim(file.path(opts$out, paste0(label, "_distance.tsv")),
      row.names = 1, check.names = FALSE
    )

    if (!all(c("sample_id", "site", "depth_ft", "Axis1", "Axis2") %in% names(scores)) ||

      anyDuplicated(scores$sample_id) || !identical(scores$sample_id, rownames(d)) ||

      !identical(rownames(d), colnames(d)) ||

      anyNA(scores[, c("site", "depth_ft", "Axis1", "Axis2")]) ||

      any(!is.finite(as.matrix(d)))) stop("Invalid saved PCoA scores or distance matrix for ", label, ".")

    ord <- wcmdscale(as.dist(as.matrix(d)), k = 2, eig = TRUE, add = "lingoes")

    positive <- ord$eig[ord$eig > 0]

    pct <- if (length(positive)) 100 * head(c(ord$eig, 0), 2) / sum(positive) else c(NA_real_, NA_real_)

    features <- saved_x

    if (label == "aitchison") {
      features <- log(features + opts$epsilon)

      features <- sweep(features, 1, rowMeans(features), "-")

      expected <- as.matrix(dist(features))
    } else if (label == "robust_aitchison") {
      completed <- file.path(opts$out, "robust_aitchison_clr.tsv")
      if (file.exists(completed)) {
        features <- as.matrix(read.delim(completed, row.names = 1, check.names = FALSE))
        storage.mode(features) <- "double"
        if (!setequal(rownames(features), rownames(saved_x)) ||
          !identical(colnames(features), colnames(saved_x)) || any(!is.finite(features)))
          stop("Invalid saved robust CLR features.")
      } else features <- robust_clr(features)
      expected <- as.matrix(dist(features))
    } else expected <- as.matrix(vegdist(features, method = "bray"))

    if (!setequal(rownames(expected), rownames(d)) ||

      !isTRUE(all.equal(unname(expected[rownames(d), colnames(d)]),
        unname(as.matrix(d)),
        tolerance = 1e-7
      )))

      stop("Saved proportions/settings do not reproduce ", label, " distances; check --epsilon or robust CLR settings.")

    vectors <- cluster_vectors(scores, features, label)

    target <- file.path(opts$out, paste0(label, "_pcoa.png"))

    staged <- tempfile(paste0(".", label, "_pcoa-"), tmpdir = opts$out, fileext = ".png")

    tryCatch(
      {
        plot_pcoa(scores, pct, label, staged, vectors)

        if (!file.rename(staged, target)) stop("Could not replace ", target)
      },
      finally = if (file.exists(staged)) unlink(staged)
    )

    write.table(vectors, file.path(opts$out, paste0(label, "_pcoa_cluster_vectors.tsv")),
      sep = "\t", quote = FALSE, row.names = FALSE
    )

    cat("Redrew ", target, " with ", nrow(scores), " samples.\n", sep = "")
  }

  quit(status = 0)
}

if (any(vapply(opts[c("matrix", "samples", "out")], is.null, logical(1)))) stop("Supply --matrix, --samples and --out.")

if (!is.finite(opts$epsilon) || opts$epsilon <= 0 || opts$epsilon >= 0.01) stop("CLR epsilon must be in (0,0.01).")

if (!is.finite(opts$breadth) || opts$breadth <= 0 || opts$breadth > 1) stop("Presence breadth must be in (0,1].")

grid <- suppressWarnings(as.numeric(strsplit(opts$epsilon_grid, ",", fixed = TRUE)[[1]]))

if (!length(grid) || any(!is.finite(grid)) || any(grid <= 0 | grid >= 0.01) || !any(abs(grid - opts$epsilon) < 1e-12))

  stop("Epsilon grid must include the primary epsilon and contain positive values below 0.01.")

grid <- unique(grid)

if (is.na(opts$seed)) stop("--seed must be a finite integer.")

if (is.na(opts$permutations) || opts$permutations < 99) stop("Use at least 99 permutations.")

dir.create(opts$out, recursive = TRUE, showWarnings = FALSE)

set.seed(opts$seed)

m <- read.delim(opts$matrix, check.names = FALSE, row.names = 1)

meta <- read.delim(opts$samples, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")

if (!all(c("sample_id", "site", "depth_ft") %in% colnames(meta)))
  stop("Metadata needs sample_id, site and depth_ft.")

if (anyNA(meta$sample_id) || any(!nzchar(trimws(meta$sample_id))) ||
  anyNA(meta$site) || any(!nzchar(trimws(meta$site))))
  stop("Metadata sample_id and site must be nonmissing and nonempty.")

if (anyDuplicated(rownames(m)) || anyDuplicated(colnames(m)) || anyDuplicated(meta$sample_id) ||

  !identical(rownames(m), meta$sample_id)) stop("Matrix and metadata sample identifiers must be unique and in the same order.")

meta$site <- factor(meta$site)

meta$depth_ft <- suppressWarnings(as.numeric(meta$depth_ft))

if (any(!is.finite(meta$depth_ft)) || nlevels(meta$site) < 2) stop("Invalid depth or site metadata.")

x <- as.matrix(m)
storage.mode(x) <- "double"

if (any(!is.finite(x)) || any(x < 0) || !ncol(x)) stop("Invalid proportion matrix.")

rs <- rowSums(x)

if (any(abs(rs[rs > 0] - 1) > 1e-6)) stop("Every nonzero row must be a coverage proportion summing to one.")

x <- x[, colSums(x) > 0, drop = FALSE]

if (ncol(x) < 2) stop("At least two nonzero genome clusters are required.")

zero <- rowSums(x) == 0

rich <- rowSums(x > 0)

shannon <- vegan::diversity(x, index = "shannon")

simpson <- vegan::diversity(x, index = "simpson")

q1 <- exp(shannon)

q2 <- 1 / (1 - simpson)

alpha <- data.frame(
  sample_id = rownames(x), site = meta$site, depth_ft = meta$depth_ft,
  observed_species_clusters = rich, shannon = shannon, simpson = simpson,
  hill_q0 = rich, hill_q1 = q1, hill_q2 = q2, check.names = FALSE
)

alpha[zero, c("shannon", "simpson", "hill_q1", "hill_q2")] <- NA_real_

write.table(alpha, file.path(opts$out, "alpha_per_sample.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

write.table(
  data.frame(
    sample_id = rownames(x), site = meta$site, depth_ft = meta$depth_ft,
    included_alpha_model = !zero, included_beta = !zero, reason = ifelse(zero, "no_detected_clusters", "included")
  ),
  file.path(opts$out, "sample_inclusion.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

if (sum(!zero) < nlevels(meta$site) + 5) stop("Insufficient nonzero samples for adjusted models.")

md <- droplevels(meta[!zero, , drop = FALSE])

if (nlevels(md$site) < 2) stop("At least two Sites must have nonzero samples.")

x <- x[!zero, , drop = FALSE]

design <- do.call(rbind, lapply(split(md, md$site), function(z)
  data.frame(
    site = z$site[[1]], n = nrow(z), distinct_depths = length(unique(z$depth_ft)),
    minimum_depth = min(z$depth_ft), maximum_depth = max(z$depth_ft)
  )))

write.table(design, file.path(opts$out, "site_depth_design.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

if (sum(design$distinct_depths >= 2) < 2 || qr(model.matrix(~ site + depth_ft, md))$rank < nlevels(md$site) + 1)

  stop("Depth is not estimable within at least two Sites.")

safe_fit <- function(z, metric) {
  z <- droplevels(z)

  fit <- lm(reformulate(c("site", "depth_ft"), response = metric), data = z)

  if (fit$df.residual < 3 || anyNA(coef(fit))) return(NULL)

  a <- drop1(fit, test = "F")

  depthrow <- a["depth_ft", , drop = FALSE]

  site_row <- a["site", , drop = FALSE]

  df2 <- fit$df.residual

  out <- data.frame(
    metric = metric, term = c("depth_ft", "site"), n = nrow(z),
    estimate = c(unname(coef(fit)["depth_ft"]), NA_real_),
    ci_low = c(confint(fit, "depth_ft")[1], NA_real_),
    ci_high = c(confint(fit, "depth_ft")[2], NA_real_),
    F = c(depthrow$"F value", site_row$"F value"),
    df_term = c(depthrow$Df, site_row$Df), df_residual = df2,
    p_value = c(depthrow$"Pr(>F)", site_row$"Pr(>F)")
  )

  out$partial_r2 <- with(out, F * df_term / (F * df_term + df_residual))

  out
}

alpha_effects <- list()
loso <- list()

for (metric in c("hill_q0", "hill_q1", "hill_q2")) {
  z <- alpha[!zero, c("site", "depth_ft", metric), drop = FALSE]

  fit <- safe_fit(z, metric)

  if (is.null(fit)) stop("Could not fit adjusted alpha model: ", metric)

  alpha_effects[[metric]] <- fit

  for (site in levels(md$site)) {
    zz <- z[z$site != site, , drop = FALSE]

    if (nlevels(droplevels(zz$site)) < 2) next

    f <- safe_fit(zz, metric)

    if (!is.null(f)) loso[[length(loso) + 1L]] <- data.frame(
      metric = metric, excluded_site = site,
      n = f$n[[1]], depth_estimate = f$estimate[[1]], depth_p_value = f$p_value[[1]]
    )
  }
}

effects <- do.call(rbind, alpha_effects)

effects$depth_fdr_bh <- NA_real_

where <- effects$term == "depth_ft"

effects$depth_fdr_bh[where] <- p.adjust(effects$p_value[where], method = "BH")

write.table(effects, file.path(opts$out, "alpha_site_depth_tests.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")

if (length(loso)) write.table(do.call(rbind, loso), file.path(opts$out, "alpha_loso_depth.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

bray <- vegdist(x, method = "bray")

write.table(as.matrix(bray), file.path(opts$out, "bray_curtis_distance.tsv"), sep = "\t", quote = FALSE)

write.table(data.frame(sample_id = rownames(x), x, check.names = FALSE), file.path(opts$out, "beta_input_proportions.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

run_distance <- function(d, label, full = TRUE, features = x) {
  # Depth inference permutes within Site. Site inference is a separate exploratory

  # test with unrestricted permutations after Depth adjustment.

  depth_fit <- adonis2(d ~ site + depth_ft,
    data = md, permutations = opts$permutations,
    by = "margin", strata = md$site
  )

  depth_row <- as.data.frame(depth_fit)["depth_ft", , drop = FALSE]

  depth_row$term <- "depth_ft"
  depth_row$permutation_scheme <- "within_site"

  site_fit <- adonis2(d ~ depth_ft + site, data = md, permutations = opts$permutations, by = "margin")

  site_row <- as.data.frame(site_fit)["site", , drop = FALSE]

  site_row$term <- "site"
  site_row$permutation_scheme <- "unrestricted_exploratory"

  result <- rbind(depth_row, site_row)

  write.table(result, file.path(opts$out, paste0(label, "_permanova.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )

  if (!full) return(invisible(NULL))

  write.table(as.matrix(d), file.path(opts$out, paste0(label, "_distance.tsv")), sep = "\t", quote = FALSE)

  ord <- wcmdscale(d, k = 2, eig = TRUE, add = "lingoes")

  eig <- ord$eig

  positive <- eig[eig > 0]

  pct <- if (length(positive)) 100 * head(c(eig, 0), 2) / sum(positive) else c(NA_real_, NA_real_)

  axes <- as.matrix(ord$points)

  if (ncol(axes) < 2) axes <- cbind(axes, 0)

  scores <- data.frame(
    sample_id = rownames(x), site = md$site, depth_ft = md$depth_ft,
    Axis1 = axes[, 1], Axis2 = axes[, 2]
  )

  write.table(scores, file.path(opts$out, paste0(label, "_pcoa_scores.tsv")),
    sep = "\t",
    quote = FALSE, row.names = FALSE
  )

  vectors <- cluster_vectors(scores, features, label)

  write.table(vectors, file.path(opts$out, paste0(label, "_pcoa_cluster_vectors.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  plot_pcoa(scores, pct, label, file.path(opts$out, paste0(label, "_pcoa.png")), vectors)

  if (all(table(md$site) >= 2)) {
    disp <- betadisper(d, group = md$site, add = "lingoes", bias.adjust = TRUE)

    capture.output(permutest(disp, permutations = opts$permutations),
      file = file.path(opts$out, paste0(label, "_permdisp_site.txt"))
    )

    dispersion <- data.frame(
      sample_id = rownames(x), site = md$site, depth_ft = md$depth_ft,
      distance_to_site_median = disp$distances
    )

    write.table(dispersion, file.path(opts$out, paste0(label, "_dispersion_by_sample.tsv")),
      sep = "\t", quote = FALSE, row.names = FALSE
    )

    # This is an exploratory trend in within-site dispersion, not a formal

    # continuous-covariate analogue of PERMDISP.

    fit <- lm(distance_to_site_median ~ site + depth_ft, dispersion)

    capture.output(summary(fit), file = file.path(opts$out, paste0(label, "_depth_dispersion_exploratory.txt")))
  } else writeLines(
    "Not tested: at least one site has fewer than two beta-eligible samples.",
    file.path(opts$out, paste0(label, "_permdisp_site.txt"))
  )

  for (excluded in levels(md$site)) {
    keep <- md$site != excluded

    mm <- droplevels(md[keep, , drop = FALSE])

    if (nlevels(mm$site) < 2 || sum(keep) <= nlevels(mm$site) + 2 ||

      qr(model.matrix(~ site + depth_ft, mm))$rank < nlevels(mm$site) + 1) next

    fit <- adonis2(as.dist(as.matrix(d)[keep, keep]) ~ site + depth_ft,
      data = mm,
      permutations = opts$permutations, by = "margin", strata = mm$site
    )

    row <- as.data.frame(fit)["depth_ft", , drop = FALSE]

    loso_beta[[length(loso_beta) + 1L]] <<- data.frame(
      metric = label, excluded_site = excluded,
      n = sum(keep), depth_R2 = row$R2, depth_F = row$F, depth_p_value = row$"Pr(>F)"
    )
  }
}

loso_beta <- list()

run_distance(bray, "bray")

sensitivity <- list()

for (eps in grid) {
  clr <- log(x + eps)

  clr <- sweep(clr, 1, rowMeans(clr), "-")

  d <- dist(clr)

  label <- if (abs(eps - opts$epsilon) < 1e-12) "aitchison" else paste0("aitchison_eps_", format(eps, scientific = TRUE))

  run_distance(d, label, full = abs(eps - opts$epsilon) < 1e-12, features = clr)

  if (abs(eps - opts$epsilon) < 1e-12) write.table(as.matrix(d),
    file.path(opts$out, "aitchison_distance.tsv"),
    sep = "\t", quote = FALSE
  )

  sensitivity[[length(sensitivity) + 1L]] <- data.frame(
    epsilon = eps, label = label,
    median_distance = median(as.vector(d))
  )
}

write.table(do.call(rbind, sensitivity), file.path(opts$out, "clr_epsilon_sensitivity.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

robust_features <- robust_clr(x)
write.table(data.frame(sample_id = rownames(robust_features), robust_features, check.names = FALSE),
  file.path(opts$out, "robust_aitchison_clr.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
robust_distance <- dist(robust_features)
run_distance(robust_distance, "robust_aitchison", features = robust_features)

if (length(loso_beta)) write.table(do.call(rbind, loso_beta),
  file.path(opts$out, "beta_loso_depth.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(
  c(
    sprintf("Samples: %d total; %d retained after presence detection", nrow(meta), nrow(md)),
    sprintf("Nonzero clusters: %d; presence: covered fraction >= %.3f only", ncol(x), opts$breadth),
    "Alpha: direct Hill diversity from normalized trimmed mean coverage; not iNEXT coverage standardization.",
    "Primary depth PERMANOVA: within-Site permutations, marginal test after Site.",
    "Site PERMANOVA: unrestricted permutation after depth adjustment, exploratory; core dependence is not modeled.",
    "Bray: coverage proportions; Aitchison: CLR of coverage proportions with epsilon sensitivity.",
    sprintf(
      "Robust Aitchison: completed robust CLR, rank %d, max %d iterations; zeros treated as unobserved entries.",
      opts$robust_rank, opts$robust_iterations
    ),
    "Interpret robust Aitchison as a sensitivity analysis; zero MAG values may represent true absence or detection limits.",
    "Interpret only as diversity within the recovered genome catalog."
  ),
  file.path(opts$out, "analysis_notes.txt")
)

cat("Diversity analyses completed; beta samples:", nrow(md), "\n")
