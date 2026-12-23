# Differential item functioning of MO and AD

source("0_prepare_data.R")

# ---- 1. groupings (reference group first) -------------------------------------------------------
split_age <- function(cut) {
  labels <- sprintf(c("age < %d", "age >= %d"), cut)
  factor(ifelse(d$age < cut, labels[1], labels[2]), labels)
}
recode <- function(x, reference, focal) {        # reference and focal: name = codes
  out <- ifelse(x %in% reference[[1]], names(reference),
                ifelse(x %in% focal[[1]], names(focal), NA))
  factor(out, c(names(reference), names(focal)))
}
groupings <- list(
  sex           = recode(d$Z_SEX, list(women = c(1, 3)), list(men = 2)),
  age           = split_age(AGE_DIF),
  school        = recode(d$Z_SCHULAB, list("lower school" = 1:3), list("higher school" = 4:5)),
  reason        = recode(d$Z_GRUND_RENTE, list(physical = c(1, 3)), list(psychiatric = 2)),
  age_check     = split_age(AGE_DIF_CHECK),
  reason_check  = recode(d$Z_GRUND_RENTE, list(musculoskeletal = 1), list(psychiatric = 2)))
main_groupings <- c("sex", "age", "school", "reason")

# ---- 2. DIF models ------------------------------------------------------------------------------
# two-group joint model with the bank items (or only the WD-FAB anchor items) as DIF anchors and the
# focal group's mean and variance free; LR test of the EQ-5D-5L item's slope and thresholds
run_dif <- function(key, grouping, anchors = "all bank items") {
  p <- pairs[[key]]
  X <- d[, c(if (anchors == "all bank items") p$items else p$anchors, p$eq)]
  group <- groupings[[grouping]]
  keep  <- rowSums(!is.na(X)) > 0 & !is.na(group)
  X     <- X[keep, ]
  group <- group[keep]
  stopifnot(table(factor(X[[p$eq]], 1:5), group) > 0)                # all levels in both groups
  label <- paste(key, "by", grouping, "|", anchors, "|")

  constrained <- multipleGroup(X, 1, group = group, itemtype = "graded",
                               invariance = c(names(X), "free_means", "free_var"),
                               verbose = FALSE, technical = list(NCYCLES = NCYCLES))
  constrained <- check_converged(constrained, paste(label, "constrained"))
  freed <- DIF(constrained, which.par = c("a1", paste0("d", 1:4)), items2test = p$eq,
               scheme = "drop", return_models = TRUE, verbose = FALSE,
               technical = list(NCYCLES = NCYCLES))[[1]]
  freed <- check_converged(freed, paste(label, "freed"))

  change <- function(what) extract.mirt(freed, what) - extract.mirt(constrained, what)
  X2 <- 2 * change("logLik")
  df <- change("nest")
  focal <- coef(constrained, simplify = TRUE)[[2]]
  effect <- empirical_ES(freed, focal_items = which(names(X) == p$eq), DIF = TRUE)
  est <- lapply(coef(freed, IRTpars = TRUE, simplify = TRUE)[1:2],
                function(g) g$items[p$eq, c("a", paste0("b", 1:4))])
  data.frame(item = key, grouping = grouping, anchors = anchors,
             reference = levels(group)[1], focal = levels(group)[2],
             n_reference = sum(group == levels(group)[1]), n_focal = sum(group == levels(group)[2]),
             focal_mean = unname(focal$means[1]), focal_sd = sqrt(focal$cov[1, 1]),
             X2 = X2, df = df, p = pchisq(X2, df, lower.tail = FALSE),
             AIC_change = change("AIC"), SABIC_change = change("SABIC"), BIC_change = change("BIC"),
             SIDS = effect$SIDS, UIDS = effect$UIDS, D_max = effect$max.D, ESSD = effect$ESSD,
             reference = t(est[[1]]), focal = t(est[[2]]), row.names = NULL)
}

main <- do.call(rbind, lapply(names(pairs), function(key) {
  do.call(rbind, lapply(main_groupings, function(g) run_dif(key, g)))
}))
main$p_BH         <- p.adjust(main$p, "BH")
main$p_bonferroni <- p.adjust(main$p, "bonferroni")

checks <- do.call(rbind, lapply(names(pairs), function(key) {
  rbind(do.call(rbind, lapply(main_groupings, function(g) run_dif(key, g, "WD-FAB anchor items"))),
        do.call(rbind, lapply(c("age_check", "reason_check"), function(g) run_dif(key, g))))
}))

save_results(main, "dif_main.csv")
save_results(checks, "dif_checks.csv")
