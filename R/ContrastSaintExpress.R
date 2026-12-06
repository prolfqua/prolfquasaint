# ContrastsSAINTexpress ----
#' Wrapper to results produced by SAINTexpress
#'
#' SAINTexpress writes
#'
#'
#'
#' @export
#' @family modelling
#' @return An R6 class generator.
#'
#' @examples
#' seout <- prolfqua::prolfqua_data("data_SAINTe_output", package = "prolfquasaint")
#' cse <- ContrastsSAINTexpress$new(seout$list)
#' stopifnot(dim(cse$to_wide()) == c(64,13))
#' cse$get_contrast_sides()
#' stopifnot(dim(cse$get_contrasts()) == c(236,8))
#' cse$get_linfct()
#' pl <- cse$get_plotter()
#' stopifnot(c("gg", "ggplot") %in% class(pl$volcano()$FDR))
ContrastsSAINTexpress <- R6::R6Class(
  "ContrastsSAINTexpress",
  inherit = prolfqua::ContrastsInterface, # or remove it?
  public = list(
    #' @field contrast_result data.frame with the contrast computation results
    contrast_result = NULL,
    #' @field model_name model name
    model_name = character(),
    #' @field feature_id feature id column, default 'Prey'
    feature_id = character(),
    #' @description
    #' initialize
    #' @param contrastsdf return value of \code{\link{runSaint}}
    #' @param feature_id feature id column, default "Prey"
    #' @param model_name name of model
    initialize = function(
      contrastsdf,
      feature_id = "Prey",
      model_name = "ContrastSaint"
    ) {
      self$contrast_result <- contrastsdf
      self$feature_id <- feature_id
      self$model_name <- model_name
      self$config <- prolfqua::ContrastConfiguration$new(
        feature_id = feature_id,
        contrast_col = "Bait",
        effect_col = "log2_EFCs",
        score_col = "SaintScore",
        pvalue_col = NA_character_,
        fdr_col = "BFDR",
        avg_abundance_col = "avg_abundance",
        supports_dea_qc = FALSE,
        needs_saint_annotation = TRUE,
        significance_directional = TRUE
      )

      if ("AvgIntensity" %in% colnames(contrastsdf)) {
        self$contrast_result <- contrastsdf |>
          dplyr::mutate(
            log2_EFCs = log2(FoldChange),
            avg_abundance = log2(AvgIntensity),
            model_name = model_name,
            # SAINTexpress imputes nothing: every value it reports is measured.
            estimate_type = "observed"
          )
      } else {
        self$contrast_result <- contrastsdf |>
          dplyr::mutate(
            log2_EFCs = log2(FoldChange),
            avg_abundance = log2(AvgSpec),
            model_name = model_name,
            # SAINTexpress imputes nothing: every value it reports is measured.
            estimate_type = "observed"
          )
      }
    },
    #' @description
    #' show contrasts
    #' @return data.frame
    get_contrast_sides = function() {
      dd <- self$contrast_result
      baits <- unique(dd$Bait)
      tt <- data.frame(
        contrast = paste0(baits, " vs Control"),
        group_1 = baits,
        group_2 = "Control"
      )
      return(tt)
    },
    #' @description
    #' no available for SaintExpress
    #'
    get_linfct = function() {
      NULL
    },

    #' @description
    #' get contrasts
    #' @seealso the ROPECA summary in prolfqua (`build_contrast_analysis(method = "ropeca_nested")`)
    #' @param all should all columns be returned (default FALSE)
    #' @param global use a global linear function (determined by get_linfct)
    get_contrasts = function(all = FALSE) {
      res <- self$contrast_result |>
        dplyr::select(
          tidyselect::all_of(c(
            self$feature_id,
            "model_name",
            "estimate_type",
            "Bait",
            "avg_abundance",
            "log2_EFCs",
            "SaintScore",
            "BFDR"
          ))
        )
      res
    },
    #' @description get \code{\link[prolfqua]{ContrastsPlotter}}
    #' @param fc_threshold fold change threshold to show
    #' @param SaintScore SaintScore threshold to show in the heatmap.
    #' @param bfdr_threshold BFDR threshold
    #' @return \code{\link[prolfqua]{ContrastsPlotter}}
    get_plotter = function(
      fc_threshold = 1,
      SaintScore = 0.75,
      bfdr_threshold = 0.1
    ) {
      contrast_result <- self$get_contrasts()
      res <- prolfqua::ContrastsPlotter$new(
        contrast_result,
        feature_id = self$feature_id,
        fc_threshold = fc_threshold,
        volcano = list(list(
          score = "BFDR",
          name = "FDR",
          thresh = bfdr_threshold
        )),
        histogram = list(
          list(score = "BFDR", breaks = seq(0, 1, by = 0.05)),
          list(score = "SaintScore", breaks = seq(0, 1, by = 0.05))
        ),
        score = list(list(score = "SaintScore", thresh = SaintScore)),
        color = "model_name",
        estimate = "log2_EFCs",
        contrast = "Bait"
      )
      return(res)
    },
    #' @description convert to wide format
    #' @param columns value column default SaintScore, BFDR
    #' @return data.frame
    to_wide = function(columns = c("SaintScore", "BFDR")) {
      values <- c("log2_EFCs", columns)
      contrast_minimal <- self$get_contrasts() |>
        dplyr::select(dplyr::all_of(c(self$feature_id, "Bait", values)))
      tidyr::pivot_wider(
        contrast_minimal,
        names_from = "Bait",
        values_from = dplyr::all_of(values),
        names_glue = "{.value}.{Bait}"
      )
    },
    #' @description get signed rank-list input table for enrichment tools.
    #' @param score column to use as rank score, or NULL for the
    #'   effect size this backend reports
    #' @return data.frame with feature id, contrast, and score columns.
    get_rank = function(score = NULL) {
      # NULL means "choose for me", as ContrastsInterface$get_rank() defines
      # it. The effect size is this backend's rank: SaintScore is a bounded
      # probability and carries no direction, so it cannot order a ranked list.
      if (is.null(score)) {
        score <- "log2_EFCs"
      }
      contrasts <- self$get_contrasts()
      required <- c(self$feature_id, "Bait", score)
      missing_columns <- setdiff(required, colnames(contrasts))
      if (length(missing_columns) > 0) {
        stop(
          "Cannot create SAINT rank table. Missing columns: ",
          paste(missing_columns, collapse = ", ")
        )
      }
      rank_table <- contrasts |>
        dplyr::select(
          dplyr::all_of(self$feature_id),
          contrast = "Bait",
          score = dplyr::all_of(score)
        ) |>
        dplyr::filter(!is.na(.data$score))
      return(rank_table)
    },
    #' @description get SAINT ORA input table.
    #' @param up if TRUE return bait-enriched prey, otherwise negative effects
    #' @param FDR_threshold BFDR threshold
    #' @param diff_threshold log2 EFC threshold
    #' @return filtered SAINT contrast data.frame for ORA input.
    get_ora = function(up = TRUE, FDR_threshold = 0.05, diff_threshold = 1) {
      contrasts <- self$get_contrasts()
      required <- c(self$feature_id, "Bait", "BFDR", "log2_EFCs")
      missing_columns <- setdiff(required, colnames(contrasts))
      if (length(missing_columns) > 0) {
        stop(
          "Cannot create SAINT ORA table. Missing columns: ",
          paste(missing_columns, collapse = ", ")
        )
      }
      if (up) {
        ora <- contrasts |>
          dplyr::filter(
            .data$BFDR < FDR_threshold,
            .data$log2_EFCs > diff_threshold
          )
      } else {
        ora <- contrasts |>
          dplyr::filter(
            .data$BFDR < FDR_threshold,
            .data$log2_EFCs < -diff_threshold
          )
      }
      ora$contrast <- ora$Bait
      return(ora)
    }
  )
)
