#' Combine Footprint-Based and PhosphoScore Analyses
#'
#' This function integrates footprint-based analysis (`VIPER`) with
#' regulatory phosphosite-based (`PhosphoScore`) activity inference.
#' It computes a **final score** for inferred proteins by merging the results
#' of both approaches.
#'
#' @param footprint_output A dataframe containing inferred protein activity from the **VIPER footprint-based** method.
#' @param phosphoscore_df A dataframe containing inferred protein activity from the **PhosphoScore phosphosite-based** method.
#' @param analysis A string specifying the analysis type (`"tfea"` for transcription factor enrichment or `"ksea"` for kinase and phosphatase enrichment).
#'
#' @return A dataframe containing:
#' \describe{
#'   \item{`gene_name`}{The name of the inferred protein.}
#'   \item{`UNIPROT`}{The UniProt ID of the inferred protein.}
#'   \item{`mf`}{Molecular function (`"tf"` for transcription factors, `"kin"` or `"phos"` for kinases and phosphatases).}
#'   \item{`final_score`}{The combined activity score from both methods.}
#'   \item{`method`}{Indicates whether the score is derived from `"VIPER"`, `"PhosphoScore"`, or `"VIPER+PhosphoScore"`.}
#' }
#'
#' @examples
#' # Example footprint-based output
#' footprint_data <- data.frame(
#'   gene_name = c("TP53", "MYC"),
#'   UNIPROT = c("P04637", "P01106"),
#'   mf = c("tf", "tf"),
#'   weightedNES = c(2.5, -1.8)
#' )
#'
#' # Example phosphoscore output
#' phosphoscore_data <- data.frame(
#'   gene_name = c("TP53", "MYC"),
#'   UNIPROT = c("P04637", "P01106"),
#'   mf = c("tf", "tf"),
#'   phosphoscore = c(1.9, -1.5)
#' )
#'
#' # Combine footprint and phosphoscore analyses
#' combined_results <- combine_footprint_and_phosphoscore(footprint_data, phosphoscore_data, "tfea")
#' head(combined_results)
#'
#' @export
combine_footprint_and_phosphoscore <- function(footprint_output, phosphoscore_df, analysis) {
  
  message("** Combining Footprint and PhosphoScore Analyses **")
  
  # Validate analysis type
  analysis <- match.arg(analysis, c("tfea", "ksea"))
  
  # Molecular functions to keep for each analysis
  mf_keep <- if (analysis == "tfea") "tf" else c("kin", "phos")
  
  # Filter PhosphoScore dataset based on analysis type
  if ("mf" %in% colnames(phosphoscore_df)) {
    phosphoscore_df <- dplyr::filter(phosphoscore_df, mf %in% mf_keep)
  }
  
  # Ensure footprint_output contains `weightedNES` (rename if necessary)
  nes_was_renamed <- !"weightedNES" %in% colnames(footprint_output)
  if (nes_was_renamed) {
    footprint_output <- dplyr::rename(footprint_output, weightedNES = NES)
  }
  
  # Merge datasets
  merge_cols <- if ("mf" %in% colnames(footprint_output) && "mf" %in% colnames(phosphoscore_df)) {
    c("gene_name", "UNIPROT", "mf")
  } else {
    c("gene_name", "UNIPROT")
  }
  
  combined_df <- dplyr::full_join(footprint_output, phosphoscore_df, by = merge_cols)
  
  # Compute the final score and method
  combined_df <- combined_df %>%
    dplyr::mutate(
      final_score = dplyr::case_when(
        !is.na(weightedNES) & !is.na(phosphoscore) ~ (weightedNES + phosphoscore) / 2,
        !is.na(weightedNES) ~ weightedNES,
        !is.na(phosphoscore) ~ phosphoscore,
        TRUE ~ NA_real_
      ),
      method = dplyr::case_when(
        !is.na(weightedNES) & !is.na(phosphoscore) ~ "VIPER+PhosphoScore",
        !is.na(weightedNES) ~ "VIPER",
        !is.na(phosphoscore) ~ "PhosphoScore",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::select(gene_name, UNIPROT, mf, final_score, method, dplyr::everything()) %>%
    dplyr::arrange(dplyr::desc(final_score))
  
  # Restore original `NES` column name if necessary
  if (nes_was_renamed) {
    combined_df <- dplyr::rename(combined_df, NES = weightedNES)
  }
  
  return(combined_df)
}