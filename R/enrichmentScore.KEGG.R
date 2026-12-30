#' @title enrichmentScore.KEGG
#'
#' @description Over-representation analysis of up and down metabolites in KEGG
#'   pathways (one-sided hypergeometric test, equivalent to Fisher's exact).
#'
#' @inheritParams diffAbundanceScore
#' @param results unfiltered summaryFC with contrast, Metabolite, logFC (signed
#'   log2) and adj.P.Val
#' @param use.adjusted select pathways by FDR (TRUE) or raw p-value (FALSE)
#'
#' @return data frame of all tested pathways; enrichment is observed/expected,
#'   negative for the down direction
#' @import ggplot2
#' @export
enrichmentScore.KEGG <- function(species = c("hsa", "mmu"),
                                 ref.path = NULL,
                                 results,
                                 p.value.cutoff = 0.05,
                                 fold.changes.cutoff = 1.5,
                                 save = c("pdf", "svg", "png", "none"),
                                 data.type = c("MH", "Metabolon", "Others"),
                                 fig.width = 12,
                                 fig.height = 9,
                                 dpi = 300,
                                 Other_metadata = NULL,
                                 use.adjusted = TRUE) {
  species <- match.arg(species)
  save <- match.arg(save)
  data.type <- match.arg(data.type)
  stopifnot(
    is.data.frame(results),
    all(c("contrast", "Metabolite", "logFC", "adj.P.Val") %in% names(results)),
    fold.changes.cutoff >= 1
  )

  ## Annotation
  if (data.type == "Others") {
    stopifnot(is.data.frame(Other_metadata),
              all(c("Metabolite", "KEGG") %in% names(Other_metadata)))
    ann <- Other_metadata
    id.col <- "Metabolite"
  } else {
    set <- if (data.type == "Metabolon") {
      "chemicalMetadata"
    } else if (species == "hsa") {
      "chemicalMetadata_MH"
    } else {
      "chemicalMetadata_MH_mmu"
    }
    env <- new.env()
    utils::data(list = set, envir = env)
    ann <- get(set, envir = env)
    id.col <- "MET_CHEM_NO"
  }
  kegg.col <- intersect(c("KEGG", "KEGG_ID"), names(ann))[1]
  stopifnot(!is.na(kegg.col))

  ann <- data.frame(Metabolite = as.character(ann[[id.col]]),
                    keggID = as.character(ann[[kegg.col]]))
  ann <- tidyr::separate_rows(ann, keggID, sep = "[,;]")
  ann$keggID <- trimws(ann$keggID)
  ann <- unique(ann[grepl("^C[0-9]{5}$", ann$keggID), ])

  ## KEGG reference: compounds per species pathway
  paths <- KEGGREST::keggList("pathway", species)
  path.num <- sub(paste0("^(path:)?", species), "", names(paths))
  link <- KEGGREST::keggLink("pathway", "compound")
  link <- data.frame(keggID = sub("^cpd:", "", names(link)),
                     num = sub("^path:map", "", unname(link)))
  sets <- split(link$keggID, link$num)
  sets <- sets[intersect(path.num, names(sets))]
  path.names <- setNames(sub(" - [^-]*$", "", unname(paths)), path.num)

  results$Metabolite <- as.character(results$Metabolite)
  results <- results[!is.na(results$contrast) & !is.na(results$adj.P.Val) &
                       !is.na(results$logFC), ]
  cut <- log2(fold.changes.cutoff)

  ## Enrichment per contrast and direction
  out <- list()
  for (con in unique(as.character(results$contrast))) {
    d <- results[results$contrast == con, ]
    d <- merge(d, ann, by = "Metabolite")
    universe <- unique(d$keggID)
    if (length(universe) == 0) next

    sig <- d[d$adj.P.Val < p.value.cutoff & abs(d$logFC) >= cut, ]
    hits.by.dir <- list(up = unique(sig$keggID[sig$logFC > 0]),
                        down = unique(sig$keggID[sig$logFC < 0]))

    in.universe <- lapply(sets, function(s) intersect(unique(s), universe))
    in.universe <- in.universe[lengths(in.universe) > 0]
    if (length(in.universe) == 0) next

    for (dir in names(hits.by.dir)) {
      hits <- hits.by.dir[[dir]]
      if (length(hits) == 0) next

      N <- length(universe)
      n <- length(hits)
      K <- lengths(in.universe)
      k <- vapply(in.universe, function(s) sum(s %in% hits), integer(1))
      p <- stats::phyper(k - 1, K, N - K, n, lower.tail = FALSE)

      out[[paste(con, dir)]] <- data.frame(
        contrast = con,
        direction = dir,
        pathway = paste0(species, names(in.universe)),
        pathwayName = unname(path.names[names(in.universe)]),
        hits = unname(k),
        pathwaySize = unname(K),
        selected = n,
        background = N,
        enrichment = unname((k / (n * K / N)) * ifelse(dir == "up", 1, -1)),
        pValue = unname(p),
        adjPValueFDR = stats::p.adjust(unname(p), "BH")
      )
    }
  }

  enrichment.results <- dplyr::bind_rows(out)
  if (nrow(enrichment.results) == 0) {
    message("No metabolites passed the cutoffs or mapped to KEGG pathways.")
    return(enrichment.results)
  }

  ## Plots
  if (save != "none") {
    if (is.null(ref.path)) ref.path <- here::here("results")
    dir.create(ref.path, showWarnings = FALSE, recursive = TRUE)
  }

  p.col <- if (use.adjusted) "adjPValueFDR" else "pValue"
  shown <- enrichment.results[enrichment.results[[p.col]] < p.value.cutoff &
                                enrichment.results$hits > 0, ]
  if (nrow(shown) == 0) message("No pathway passed ", p.col, "; no plots.")

  for (con in unique(shown$contrast)) {
    d <- shown[shown$contrast == con, ]
    g <- ggplot(d, aes(x = reorder(pathwayName, enrichment),
                       y = enrichment, fill = direction)) +
      geom_col(position = "identity", colour = "black") +
      scale_fill_manual(values = c(up = "#e41a1c", down = "#377eb8")) +
      coord_flip() +
      labs(x = "KEGG pathways", y = "Fold enrichment (negative = down)",
           title = paste("Enriched pathways:", con)) +
      theme_bw()

    if (save == "none") {
      print(g)
    } else {
      file <- paste0("KEGG.enrichmentScore_",
                     gsub("[^A-Za-z0-9]+", "_", con), ".", save)
      ggsave(file.path(ref.path, file), plot = g,
             width = fig.width, height = fig.height, dpi = dpi)
    }
  }

  enrichment.results
}
