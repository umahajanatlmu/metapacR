#' @title ImputeTransformScale
#'
#' @description Median imputation, log10 transformation and scaling.
#'
#' @param Data data frame with samples in rows and variables in columns
#' @param Impute whether to perform median imputation, default FALSE
#' @param Transform whether to log10 transform, default FALSE. Values <= 0
#'   are treated as missing.
#' @param Scaling whether to scale, default FALSE
#' @param ScaleType "Centering", "Auto", "Range", "Pareto", "Vast" or "Level"
#'
#' @return processed data frame; non-numeric columns are unchanged
#'
#' @importFrom stats median sd
#' @export
ImputeTransformScale <- function(Data,
                                 Impute = FALSE,
                                 Transform = FALSE,
                                 Scaling = FALSE,
                                 ScaleType = c("Centering", "Auto", "Range",
                                               "Pareto", "Vast", "Level")) {
  stopifnot(is.data.frame(Data))
  ScaleType <- match.arg(ScaleType)

  for (i in seq_along(Data)) {
    x <- Data[[i]]
    if (!is.numeric(x)) next
    met <- names(Data)[i]

    x[!is.finite(x)] <- NA

    if (Transform) {
      bad <- !is.na(x) & x <= 0
      if (any(bad)) {
        warning(met, ": ", sum(bad), " values <= 0 set to NA")
        x[bad] <- NA
      }
    }

    if (all(is.na(x))) {
      Data[[i]] <- x
      next
    }

    if (Impute) x[is.na(x)] <- median(x, na.rm = TRUE)
    if (Transform) x <- log10(x)

    if (Scaling) {
      avg <- mean(x, na.rm = TRUE)
      s <- sd(x, na.rm = TRUE)
      centred <- x - avg

      denom <- switch(ScaleType,
        Centering = 1,
        Auto      = s,
        Range     = diff(range(x, na.rm = TRUE)),
        Pareto    = sqrt(s),
        Vast      = s^2 / avg,
        Level     = avg
      )

      if (!is.finite(denom) || abs(denom) < sqrt(.Machine$double.eps)) {
        warning(met, ": cannot be scaled (", ScaleType, "); set to NA")
        x[] <- NA_real_
      } else {
        x <- centred / denom
      }
    }

    Data[[i]] <- x
  }

  Data
}
