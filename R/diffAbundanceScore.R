#' @title diffAbundanceScore
#'
#' @description DA score per KEGG pathway and contrast:
#'   (n_up - n_down) / (n_up + n_down), using significantly changed metabolites.
#'
#' @param species "hsa" or "mmu"
#' @param ref.path output folder; default is "results" in the project folder
#' @param results summaryFC with contrast, Metabolite, logFC (signed log2) and
#'   adj.P.Val
#' @param p.value.cutoff adjusted p-value cutoff
#' @param fold.changes.cutoff fold-change cutoff (>= 1), applied in both
#'   directions
#' @param common.mets minimum number of changed metabolites per pathway
#' @param save "pdf", "svg", "png" or "none"
#' @param data.type "MH", "Metabolon" or "Others"
#' @param fig.width,fig.height,dpi output settings
#' @param Other_metadata for "Others": data frame with Metabolite and KEGG
#'
#' @return invisibly, a list with scores and plots
#' @import ggplot2
#' @export
diffAbundanceScore <- function(species = c("hsa", "mmu"),
                               ref.path = NULL,
                               results,
                               p.value.cutoff = 0.05,
                               fold.changes.cutoff = 1.5,
                               common.mets = 3,
                               save = c("pdf", "svg", "png", "none"),
                               data.type = c("MH", "Metabolon", "Others"),
                               fig.width = 12,
                               fig.height = 9,
                               dpi = 300,
                               Other_metadata = NULL) {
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
                    keggID = as.character(ann[[kegg.col]])) %>%
    tidyr::separate_rows(keggID, sep = "[,;]") %>%
    dplyr::mutate(keggID = trimws(keggID)) %>%
    dplyr::filter(grepl("^C[0-9]{5}$", keggID)) %>%
    dplyr::distinct()

  ## Significant and changed metabolites
  cut <- log2(fold.changes.cutoff)
  sig <- results %>%
    dplyr::mutate(Metabolite = as.character(Metabolite)) %>%
    dplyr::filter(!is.na(contrast), adj.P.Val < p.value.cutoff,
                  abs(logFC) >= cut, logFC != 0)
  if (nrow(sig) == 0) {
    stop("No metabolites pass p.value.cutoff and fold.changes.cutoff.")
  }

  mapped <- sig %>%
    dplyr::select(contrast, Metabolite, logFC) %>%
    dplyr::inner_join(ann, by = "Metabolite",
                      relationship = "many-to-many")
  if (nrow(mapped) == 0) {
    stop("None of the significant metabolites has a KEGG compound ID.")
  }

  ## Compound-pathway links, restricted to pathways of the species
  link <- KEGGREST::keggLink("pathway", "compound")
  link <- data.frame(keggID = sub("^cpd:", "", names(link)),
                     num = sub("^path:map", "", unname(link)))
  sp.path <- KEGGREST::keggList("pathway", species)
  sp.num <- sub(paste0("^(path:)?", species), "", names(sp.path))
  link <- dplyr::distinct(link[link$num %in% sp.num, ])

  ## Scores
  scores <- mapped %>%
    dplyr::inner_join(link, by = "keggID",
                      relationship = "many-to-many") %>%
    dplyr::mutate(keggPath = paste0(species, num)) %>%
    dplyr::distinct(contrast, keggPath, Metabolite, logFC) %>%
    dplyr::group_by(contrast, keggPath) %>%
    dplyr::summarise(positive = sum(logFC > 0),
                     negative = sum(logFC < 0),
                     .groups = "drop") %>%
    dplyr::mutate(size = positive + negative,
                  das = (positive - negative) / size) %>%
    dplyr::filter(size >= common.mets)
  if (nrow(scores) == 0) {
    stop("No pathway has at least ", common.mets,
         " changed metabolites. Lower common.mets.")
  }

  ## Pathway names and classes
  annotation <- dplyr::bind_rows(lapply(unique(scores$keggPath), function(id) {
    info <- KEGGREST::keggGet(id)[[1]]
    name <- sub(" - .*", "", unname(info$NAME)[1])
    class <- if (is.null(info$CLASS)) name else sub("^.*; ", "", info$CLASS)
    data.frame(keggPath = id, keggName = name, class = unname(class))
  }))
  scores <- dplyr::left_join(scores, annotation, by = "keggPath")

  ## Output folder
  if (save != "none") {
    if (is.null(ref.path)) ref.path <- here::here("results")
    dir.create(ref.path, showWarnings = FALSE, recursive = TRUE)
  }

  ## Plots
  plots <- lapply(split(scores, scores$contrast, drop = TRUE), function(d) {
    ggplot(d, aes(x = reorder(keggName, das), y = das)) +
      geom_segment(aes(xend = reorder(keggName, das), yend = 0),
                   alpha = 0.5) +
      geom_point(aes(size = size, fill = das), shape = 21) +
      geom_hline(yintercept = 0) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                           limits = c(-1, 1), name = "DAS") +
      coord_flip(ylim = c(-1, 1)) +
      labs(x = NULL, y = "Differential abundance score",
           size = "Changed metabolites", title = d$contrast[1]) +
      theme_bw()
  })

  for (nm in names(plots)) {
    if (save == "none") {
      print(plots[[nm]])
    } else {
      file <- paste0("das_", gsub("[^A-Za-z0-9]+", "_", nm), ".", save)
      ggsave(file.path(ref.path, file), plot = plots[[nm]],
             width = fig.width, height = fig.height, dpi = dpi)
    }
  }

  invisible(list(scores = scores, plots = plots))
}
