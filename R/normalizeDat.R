#' @title normalizeDat
#'
#' @description Covariate adjustment and group comparison of metabolome data
#'   using linear or linear mixed-effects models.
#'
#' @param dataList list with "imputed.matrix" (log10-transformed, unscaled)
#'   and "metadata"; row names must match.
#' @param confounders character vector of confounders, or NULL.
#' @param stratifier name of the grouping variable (length 1).
#' @param reference reference level of the stratifier (length 1).
#' @param fix.effect optional right-hand side of the fixed effects as a string,
#'   e.g. "age + sex + group". Must include the stratifier. If NULL, it is
#'   built from confounders and stratifier.
#' @param random.effect optional random-effects formula, e.g. ~ 1 | subject.
#'   If NULL, lm() is used; otherwise nlme::lme().
#'
#' @return A list with \itemize{
#'   \item adjusted.values: metadata and covariate-adjusted metabolite values
#'   \item summaryFC: contrasts (group - reference), FC, log2 FC and p-values
#' }
#'
#' @importFrom emmeans emmeans
#' @importFrom nlme lme
#' @importFrom dplyr bind_rows
#' @importFrom stats lm predict p.adjust relevel reformulate ave na.exclude
#' @importFrom graphics pairs
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @export
normalizeDat <- function(dataList,
                         confounders = NULL,
                         stratifier,
                         reference,
                         fix.effect = NULL,
                         random.effect = NULL) {
  stopifnot(
    is.list(dataList),
    all(c("imputed.matrix", "metadata") %in% names(dataList)),
    length(stratifier) == 1,
    length(reference) == 1
  )

  imputed <- as.data.frame(dataList[["imputed.matrix"]], check.names = FALSE)
  meta <- as.data.frame(dataList[["metadata"]])
  stopifnot(identical(rownames(imputed), rownames(meta)))

  # Model terms
  rhs <- if (is.null(fix.effect)) {
    paste0("`", c(confounders, stratifier), "`")
  } else {
    fix.effect
  }
  fixed.vars <- all.vars(reformulate(rhs))
  stopifnot(stratifier %in% fixed.vars)

  random.vars <- if (is.null(random.effect)) NULL else all.vars(random.effect)
  vars <- unique(c(fixed.vars, confounders, random.vars))
  stopifnot(all(vars %in% colnames(meta)))
  meta <- meta[, vars, drop = FALSE]

  # Variable types
  for (v in vars) {
    x <- meta[[v]]
    meta[[v]] <- if (is.numeric(x) || inherits(x, "difftime")) {
      as.numeric(x)
    } else {
      factor(x)
    }
  }
  meta[[stratifier]] <- relevel(droplevels(factor(meta[[stratifier]])),
                                ref = reference)

  mets <- setdiff(colnames(imputed), vars)
  stopifnot(length(mets) > 0)
  data <- cbind(meta, imputed[, mets, drop = FALSE])
  adjusted <- data
  results <- list()

  pb <- txtProgressBar(min = 0, max = length(mets), style = 3, char = "=")
  on.exit(close(pb))

  for (i in seq_along(mets)) {
    met <- mets[i]
    setTxtProgressBar(pb, i)

    if (!is.numeric(data[[met]]) || all(is.na(data[[met]]))) next

    # Fit model
    form <- reformulate(rhs, response = as.name(met))
    model <- if (is.null(random.effect)) {
      lm(form, data = data, na.action = na.exclude)
    } else {
      nlme::lme(form, random = random.effect, data = data,
                na.action = na.exclude)
    }

    # Pairwise contrasts; reverse = TRUE gives group - reference
    emm <- emmeans::emmeans(model, stratifier, data = data)
    res <- as.data.frame(summary(pairs(emm, reverse = TRUE), adjust = "none"))

    res$Metabolite <- met
    res$FC <- 10^res$estimate            # fold change, always > 0
    res$logFC <- res$estimate * log2(10) # log2 fold change, signed
    results[[met]] <- res

    # Remove covariate effects, keeping group differences and residuals
    ref.data <- data
    for (v in setdiff(fixed.vars, stratifier)) {
      ref.data[[v]] <- if (is.numeric(data[[v]])) {
        mean(data[[v]], na.rm = TRUE)
      } else {
        factor(levels(data[[v]])[1], levels = levels(data[[v]]))
      }
    }

    pred <- function(d) {
      if (is.null(random.effect)) {
        as.numeric(predict(model, newdata = d))
      } else {
        as.numeric(predict(model, newdata = d, level = 0,
                           na.action = na.exclude))
      }
    }
    adjusted[[met]] <- data[[met]] - pred(data) + pred(ref.data)
  }

  summaryFC <- dplyr::bind_rows(results)

  if (nrow(summaryFC) > 0) {
    # BH correction across metabolites, within each contrast
    summaryFC$adj.P.Val <- ave(summaryFC$p.value, summaryFC$Metabolite,
                               FUN = function(p) p.adjust(p, "BH"))

    column.order <- c("contrast", "Metabolite", "logFC", "FC", "estimate",
                      "SE", "df", "t.ratio", "p.value", "adj.P.Val")
    summaryFC <- summaryFC[, column.order]
  }

  list(adjusted.values = adjusted, summaryFC = summaryFC)
}
