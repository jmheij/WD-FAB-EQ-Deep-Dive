# Graded response models, CAT simulations, and bifactor models

source("0_prepare_data.R")

# ---- 1. sample ----------------------------------------------------------------------------------
d$age_group <- cut(d$age, c(-Inf, 50, 60, Inf), c("<50", "50-59", ">=60"), right = FALSE)
count_levels <- function(v) {
  n <- table(d[[v]], useNA = "always")
  data.frame(variable = v, level = names(n), n = as.vector(n))
}
describe <- function(v) {
  x <- d[[v]]
  q <- unname(quantile(x, c(.5, .25, .75), na.rm = TRUE))
  data.frame(variable = v, n = sum(!is.na(x)), mean = mean(x, na.rm = TRUE),
             sd = sd(x, na.rm = TRUE), median = q[1], q25 = q[2], q75 = q[3])
}
categorical <- c("questoinnaire_code", "Z_SEX", "age_group", "Z_SCHULAB", "Z_GRUND_RENTE", "Z_SRH",
                 "Z_GEHHILFE", eq_vars)
save_results(do.call(rbind, lapply(categorical, count_levels)), "sample_counts.csv")
save_results(do.call(rbind, lapply(c("age", "Z_EQVAS_n"), describe)), "sample_means.csv")

# ---- 2. graded response model of the bank items and the EQ-5D-5L item (joint model) -------------
band_edges <- seq(min(THETA_GRID), max(THETA_GRID), BAND_WIDTH)
band_names <- paste(head(band_edges, -1), "to", band_edges[-1])
to_bands <- function(theta) {
  cut(theta, band_edges, band_names, include.lowest = TRUE, right = FALSE)
}

fit_grm <- function(X, label, SE = FALSE) {
  fit <- mirt(X, 1, itemtype = "graded", SE = SE, verbose = FALSE,
              technical = list(NCYCLES = NCYCLES))
  check_converged(fit, label)
}

item_parameters <- function(fit, X) {
  parameters <- c("a", paste0("b", 1:5))         # b5: PD458, six levels
  est <- t(sapply(coef(fit, IRTpars = TRUE, printSE = TRUE)[names(X)],
                  function(m) c(m["par", ][parameters], m["SE", ][parameters])))
  colnames(est) <- c(parameters, paste0(parameters, "_SE"))
  infit <- itemfit(fit, fit_stats = "infit")
  data.frame(item = names(X), n = colSums(!is.na(X)), est,
             loading = summary(fit, verbose = FALSE)$rotF[, 1],
             outfit = infit$outfit, z_outfit = infit$z.outfit,
             infit = infit$infit, z_infit = infit$z.infit)
}

# S-X2 and C2: model refitted to the complete cases of each form
fit_by_form <- function(p) {
  by_form <- lapply(names(p$forms), function(form) {
    X <- p$X[p$version %in% p$forms[[form]], ]
    X <- X[, colMeans(is.na(X)) < MISS_MAX]
    X <- na.omit(X[, setdiff(names(X), p$fit_drop[[form]])])
    fit <- fit_grm(X, paste(p$bank, "form", form))
    sx <- itemfit(fit)
    c2 <- M2(fit, type = "C2", calcNULL = FALSE)
    list(items = data.frame(form = form, item = sx$item, S_X2 = sx$S_X2, df = sx$df.S_X2,
                            RMSEA = sx$RMSEA.S_X2, p = sx$p.S_X2,
                            p_BH = p.adjust(sx$p.S_X2, "BH"),
                            p_bonferroni = p.adjust(sx$p.S_X2, "bonferroni")),
         model = data.frame(form = form, n = nrow(X), n_items = ncol(X), C2 = c2$M2, df = c2$df,
                            p = c2$p, RMSEA = c2$RMSEA, SRMSR = c2$SRMSR))
  })
  list(items = do.call(rbind, lapply(by_form, `[[`, "items")),
       model = do.call(rbind, lapply(by_form, `[[`, "model")))
}

# mean information and rank of each item by theta band and overall
mean_information <- function(fit, X, ...) {
  theta <- matrix(THETA_GRID)
  if (extract.mirt(fit, "nfact") > 1) theta <- cbind(theta, 0, 0)    # specific factors at 0
  info <- sapply(seq_along(X), function(i) iteminfo(extract.item(fit, i), Theta = theta, ...))
  bands <- apply(info, 2, function(v) tapply(v, to_bands(THETA_GRID), mean))
  means <- cbind(t(bands), colMeans(info))
  colnames(means) <- c(band_names, paste(min(THETA_GRID), "to", max(THETA_GRID)))
  ranks <- apply(-means, 2, rank)                # 1 = most informative
  colnames(ranks) <- paste("rank", colnames(means))
  data.frame(item = names(X), means, ranks, check.names = FALSE)
}

# ---- 3. bank-only theta by EQ-5D-5L level -------------------------------------------------------
bank_only_theta <- function(p) {
  bank <- p$X[, p$items]
  fit <- fit_grm(bank, paste(p$bank, "bank-only model"))
  answered_form <- p$version %in% unlist(p$forms)
  people <- data.frame(group = ifelse(answered_form, "form", "anchors only"),
                       level = p$X[[p$eq]], theta = fscores(fit, method = "EAP")[, 1])
  people[!is.na(people$level) & rowSums(!is.na(bank)) > 0, ]
}

theta_by_level <- function(people) {
  by_level <- aggregate(theta ~ level + group, people, function(x) {
    c(n = length(x), median = median(x), q25 = unname(quantile(x, .25)),
      q75 = unname(quantile(x, .75)))
  })
  rho <- sapply(split(people, people$group),
                function(x) cor(x$level, x$theta, method = "spearman"))
  data.frame(by_level[c("group", "level")], by_level$theta,
             spearman_rho = unname(rho[by_level$group]))
}

# ---- 4. post hoc (real-data) CAT simulation -----------------------------------------------------
# EQ-5D-5L item first, then the bank item with the most information at the current EAP estimate,
# among the items the participant answered
run_cat <- function(fit, responses, start, max_items, min_SEM) {
  available <- which(!is.na(responses))
  next_item <- function(design, person, test) {
    left <- setdiff(available, na.omit(person$items_answered))
    if (!length(left)) return(NA)
    findNextItem(person = person, design = design, test = test, subset = left, criteria = "MI")
  }
  responses[is.na(responses)] <- 1               # placeholder, never administered
  mirtCAT(mo = fit, local_pattern = matrix(responses, 1), start_item = start, criteria = "MI",
          method = "EAP", design = list(max_items = min(max_items, length(available)),
                                        customNextItem = next_item, min_SEM = min_SEM))
}

simulate_cat <- function(p, fit) {
  X <- p$X
  # responses must equal mirt's categories (1 to k without gaps)
  stopifnot(sapply(X, function(v) setequal(v[!is.na(v)], seq_len(max(v, na.rm = TRUE)))))
  n_answered <- rowSums(!is.na(X[, p$items]))
  use <- which(p$version %in% unlist(p$forms) & !is.na(X[[p$eq]]) & n_answered > 0)
  start <- which(names(X) == p$eq)
  level <- X[[p$eq]][use]

  # full theta: all answered bank items, EQ-5D-5L item excluded
  X_bank <- X[use, ]
  X_bank[[p$eq]] <- NA
  full <- fscores(fit, response.pattern = as.matrix(X_bank), method = "EAP")[, "F1"]

  fixed <- matrix(NA, length(use), N_FIXED + 1)  # EQ-5D-5L item alone, then + 1 to N_FIXED items
  to_se <- data.frame(theta = rep(NA, length(use)), SE = NA, n_items = NA)
  for (i in seq_along(use)) {
    responses <- unlist(X[use[i], ])
    run <- run_cat(fit, responses, start, 1 + N_FIXED, 1e-6)         # fixed length
    fixed[i, ] <- run$thetas_history[-1, 1]      # row 1: prior
    run <- run_cat(fit, responses, start, length(responses), SE_STOP)
    to_se[i, ] <- c(run$thetas[1, 1], run$SE_thetas[1, 1], length(run$items_answered))
  }

  mad <- function(theta, who = TRUE) mean(abs(theta - full)[who])    # mean absolute difference
  fixed_length <- data.frame(n = length(use), n_items = seq_len(N_FIXED + 1),
                             r = apply(fixed, 2, cor, full), mad = apply(fixed, 2, mad))
  se_rule <- data.frame(n = length(use), min_answered = min(n_answered[use]),
                        max_answered = max(n_answered[use]),
                        share_reached = mean(to_se$SE < SE_STOP),
                        median_items = median(to_se$n_items), mean_items = mean(to_se$n_items),
                        r = cor(to_se$theta, full), mad = mad(to_se$theta))

  # participants at level 1 (or 1 and 2) stop after the EQ-5D-5L item, the others continue
  continued <- list(fixed_length = fixed[, N_FIXED + 1], se_rule = to_se$theta)
  stop_rules <- do.call(rbind, lapply(1:2, function(max_level) {
    stops <- level <= max_level
    do.call(rbind, lapply(names(continued), function(rule) {
      theta <- ifelse(stops, fixed[, 1], continued[[rule]])
      data.frame(stop_up_to_level = max_level, others_continue_with = rule,
                 share_stopped = mean(stops), n_continued = sum(!stops),
                 r_all = cor(theta, full), mad_all = mad(theta),
                 mad_stopped = mad(fixed[, 1], stops),
                 mad_stopped_had_they_continued = mad(continued[[rule]], stops),
                 mad_continued_eq_item_only = mad(fixed[, 1], !stops),
                 mad_continued = mad(continued[[rule]], !stops))
    }))
  }))
  list(fixed_length = fixed_length, se_rule = se_rule, stop_rules = stop_rules)
}

# ---- 5. exploratory bifactor model (sensitivity analysis) ---------------------------------------
# each bank item goes to the specific factor with its larger loading in a two-factor exploratory
# model; the EQ-5D-5L item loads on the general factor only
fit_bifactor <- function(p) {
  X <- p$X
  efa <- mirt(X, 2, itemtype = "graded", verbose = FALSE, technical = list(NCYCLES = NCYCLES))
  efa <- check_converged(efa, paste(p$bank, "two-factor exploratory model"))
  L <- summary(efa, rotate = "oblimin", verbose = FALSE)$rotF
  specific <- ifelse(abs(L[, 1]) >= abs(L[, 2]), 1, 2)
  specific[names(X) == p$eq] <- NA
  fit <- bfactor(X, unname(specific), itemtype = "graded", verbose = FALSE,
                 technical = list(NCYCLES = NCYCLES))
  fit <- check_converged(fit, paste(p$bank, "bifactor model"))
  est <- coef(fit, simplify = TRUE)$items[names(X), ]
  b <- -est[, match(paste0("d", 1:5), colnames(est))] / est[, "a1"]  # on the general factor
  colnames(b) <- paste0("b", 1:5)
  list(parameters = data.frame(item = names(X), specific_factor = unname(specific),
                               a = est[, "a1"], b,
                               loading = summary(fit, verbose = FALSE)$rotF[, 1]),
       information = mean_information(fit, X, degrees = c(0, 90, 90)))
}

# ---- 6. run for MO and AD -----------------------------------------------------------------------
results <- lapply(pairs, function(p) {
  fit <- fit_grm(p$X, paste(p$bank, "joint model"), SE = TRUE)
  theta <- fscores(fit, method = "EAP")[, 1]
  list(fit = fit, theta = theta,
       theta_counts = setNames(as.data.frame(table(to_bands(theta))), c("theta", "n")),
       parameters = item_parameters(fit, p$X), information = mean_information(fit, p$X),
       by_form = fit_by_form(p), bank_only = bank_only_theta(p), cat = simulate_cat(p, fit),
       bifactor = fit_bifactor(p))
})

save_pairs <- function(get, file) {
  save_results(do.call(rbind, lapply(names(results), function(key) {
    data.frame(pair = key, get(results[[key]]), check.names = FALSE, row.names = NULL)
  })), file)
}
save_pairs(function(r) r$parameters, "item_parameters.csv")
save_pairs(function(r) r$information, "item_information.csv")
save_pairs(function(r) r$theta_counts, "theta_distribution.csv")
save_pairs(function(r) r$by_form$items, "item_fit.csv")
save_pairs(function(r) r$by_form$model, "model_fit.csv")
save_pairs(function(r) theta_by_level(r$bank_only), "theta_by_level.csv")
save_pairs(function(r) r$cat$fixed_length, "cat_fixed_length.csv")
save_pairs(function(r) r$cat$se_rule, "cat_se_rule.csv")
save_pairs(function(r) r$cat$stop_rules, "cat_stop_rules.csv")
save_pairs(function(r) r$bifactor$parameters, "bifactor_parameters.csv")
save_pairs(function(r) r$bifactor$information, "bifactor_information.csv")
