#' @title normalizeDat.binary
#'
#' @description Group-vs-rest comparison of metabolome data using linear or
#'   linear mixed-effects models.
#'
#' @inheritParams normalizeDat
#'
#' @return A list with \itemize{
#'   \item adjusted.values: covariate-adjusted values, using all original groups
#'   \item summaryFC: group - rest results, with BH correction across
#'     metabolites within each comparison
#' }
#'
#' @export
normalizeDat.binary <- function(dataList,
                                confounders = NULL,
                                stratifier,
                                fix.effect = NULL,
                                random.effect = NULL) {
  stopifnot(
    is.list(dataList),
    all(c("imputed.matrix", "metadata") %in% names(dataList)),
    length(stratifier) == 1
  )

  meta <- as.data.frame(dataList[["metadata"]])
  stopifnot(
    stratifier %in% colnames(meta),
    !stratifier %in% confounders,
    !"bin.stratifier" %in% colnames(meta)
  )

  group <- as.character(meta[[stratifier]])
  groups <- unique(group[!is.na(group)])
  stopifnot(length(groups) >= 2, !"rest" %in% groups)

  # In fix.effect, swap the stratifier for the binary variable
  bin.effect <- NULL
  if (!is.null(fix.effect)) {
    f <- reformulate(fix.effect)
    stopifnot(stratifier %in% all.vars(f))
    swap <- setNames(list(as.name("bin.stratifier")), stratifier)
    f <- do.call(substitute, list(f, swap))
    bin.effect <- paste(deparse(f[[2]]), collapse = " ")
  }

  # Adjusted values: fitted once, independent of the group-vs-rest loop
  adjusted <- normalizeDat(
    dataList,
    confounders = confounders,
    stratifier = stratifier,
    reference = groups[1],
    fix.effect = fix.effect,
    random.effect = random.effect
  )$adjusted.values

  # Group-vs-rest statistics
  results <- lapply(groups, function(g) {
    binList <- dataList
    meta$bin.stratifier <- ifelse(group == g, g, "rest")
    binList[["metadata"]] <- meta

    res <- normalizeDat(
      binList,
      confounders = confounders,
      stratifier = "bin.stratifier",
      reference = "rest",
      fix.effect = bin.effect,
      random.effect = random.effect
    )$summaryFC

    if (nrow(res) > 0) res$contrast <- paste(g, "- rest")
    res
  })

  list(
    adjusted.values = adjusted,
    summaryFC = dplyr::bind_rows(results)
  )
}
