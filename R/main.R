#' Encode Fixed-length DNA Strings into Positional Factors
#'
#' This function converts a character vector of equal-length DNA strings of
#'   A/T/C/G into a data frame with columns `nt_pos1`, ..., `nt_posK`.
#' Each column is a factor with levels `A`, `T`, `C`, `G`.
#'
#' @param dna_strings A character vector. All elements must share the same
#'   length K and use only A/T/C/G (case-insensitive).
#'
#' @return A data frame of K columns named `nt_pos1`, ..., `nt_posK`,
#'   one row per input string; each column is a factor with levels
#'   `A`, `T`, `C`, `G`.
#'
#' @examples
#' \dontrun{
#' # just an example, this function is not exported
#' dna_encoding(c("ATCGA", "GGGTA"))
#' }
#'
#' @family m6A-prediction-helpers
#'
#' @keywords internal
dna_encoding <- function(dna_strings){
  nn <- nchar( dna_strings[1] )
  seq_m <- matrix(unlist( strsplit(dna_strings, "")), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}


#' Batched Sample Prediction for m6A Sites
#'
#' This function takes batched feature values and use a trained model to
#'   predict m6A probability and status for multiple samples.
#' It returns a data frame with raw feature values, predicted m6A
#'   probabilities, and predicted m6A status for each sample.
#'
#' @param ml_fit A trained machine-learning model.
#' @param feature_df A data frame. Contain columns below:
#'   `gc_content`, `RNA_type`, `RNA_region`, `exon_length`,
#'   `distance_to_junction`, `evolutionary_conservation`, `DNA_5mer`.
#' @param positive_threshold A numeric value in (0,1), default is 0.5.
#'   if the probability is greater than the threshold,
#'   m6A status will be classified as "Positive".
#'
#' @return A data frame.
#'   Contain the input `feature_df` with two appended columns:
#'   `predicted_m6A_prob` and `predicted_m6A_status`.
#'
#' @examples
#' # Load a trained model and an example feature table bundled with the package
#' rf_fit <- readRDS(
#'   system.file("extdata", "rf_fit.rds", package="m6APrediction")
#'   )
#' feature_df <- read.csv(
#'   system.file("extdata", "m6A_input_example.csv", package="m6APrediction")
#'   )
#'
#' # Run batched samples prediction
#' results <- prediction_multiple(rf_fit, feature_df, positive_threshold = 0.5)
#'
#' # Inspect the first rows
#' head (results)
#'
#' @seealso [dna_encoding()]
#'
#' @family m6A-prediction-helpers
#'
#' @import randomForest
#'
#' @export
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){

  # 1. process input data
  feature_df <- cbind(feature_df, dna_encoding(feature_df$DNA_5mer))
  feature_df$RNA_type <- factor(
    feature_df$RNA_type, levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene")
    )
  feature_df$RNA_region <- factor(
    feature_df$RNA_region, levels = c("CDS", "intron", "3'UTR", "5'UTR")
    )

  # 2. predict and classify
  prob <- predict(ml_fit, feature_df, type = "prob")
  prob_binary <- ifelse(prob[, 2] <= positive_threshold, "Negative", "Positive")

  # 3. add rows for output
  feature_df$predicted_m6A_prob <- prob[, 2]
  feature_df$predicted_m6A_status <- prob_binary
  feature_df$predicted_m6A_status <- factor(
    feature_df$predicted_m6A_status, levels = c("Negative", "Positive")
    )

  # 4. delete expanded one-hot DNA-5mer columns
  feature_df <- subset(
    feature_df, select = -c(nt_pos1, nt_pos2, nt_pos3, nt_pos4, nt_pos5)
    )

  return(feature_df)
}


#' Single Sample Prediction for m6A Sites
#'
#' This function takes individual feature values and use a trained model to
#'   predict m6A probability and status for a single sample.
#' It returns a named vector of a predicted m6A probability and a status.
#'
#' @param ml_fit A trained machine-learning model.
#' @param gc_content A numeric value for the GC content of the sequence window.
#' @param RNA_type A character string specify the RNA type,
#'   including "mRNA", "lincRNA", "lncRNA", and "pseudogene".
#' @param RNA_region A character string specify the RNA region,
#'   including "CDS", "intron", "3'UTR", and "5'UTR".
#' @param exon_length A numeric value in (0,1). Exon length in base pairs.
#' @param distance_to_junction A numeric value. Distance to the nearest
#'   exon–intron junction.
#' @param evolutionary_conservation A numeric value. Conservation score.
#' @param DNA_5mer A character string. Uppercase DNA 5-mer.
#' @param positive_threshold A numeric value in (0,1), default is 0.5.
#'   if the probability is greater than the threshold,
#'   m6A status will be classified as "Positive".
#'
#' @return A named vector with two elements: `predicted_m6A_prob` and
#'   `predicted_m6A_status`.
#'
#' @examples
#' # Load a trained model bundled with the package
#' rf_fit <- readRDS(system.file("extdata", "rf_fit.rds",
#'                               package = "m6APrediction"))
#'
#' # Run single sample prediction
#' results <- prediction_single(ml_fit = rf_fit,
#'                   gc_content = 0.5,
#'                   RNA_type = "mRNA",
#'                   RNA_region = "CDS",
#'                   exon_length = 10,
#'                   distance_to_junction = 8,
#'                   evolutionary_conservation = 0.5,
#'                   DNA_5mer = "GGACA",
#'                   positive_threshold = 0.5)
#'
#' # Inspect the named vector
#' results
#'
#' @seealso [dna_encoding()]
#'
#' @family m6A-prediction-helpers
#'
#' @export
prediction_single <- function(
    ml_fit,
    gc_content,
    RNA_type,
    RNA_region,
    exon_length,
    distance_to_junction,
    evolutionary_conservation,
    DNA_5mer,
    positive_threshold = 0.5
    ){

  # 1. construct single-row data frame
  single_row_df <- data.frame(
    gc_content = as.numeric(gc_content),
    RNA_type = RNA_type,
    RNA_region = RNA_region,
    exon_length = as.numeric(exon_length),
    distance_to_junction = as.numeric(distance_to_junction),
    evolutionary_conservation = as.numeric(evolutionary_conservation),
    DNA_5mer = toupper(trimws(DNA_5mer))
  )

  # 2. evoke prediction_multiple()
  results_full <- prediction_multiple(ml_fit, single_row_df, positive_threshold)

  # 3. extract prediction results
  returned_vector <- c(
    results_full[1, "predicted_m6A_prob"],
    as.character(results_full[1, "predicted_m6A_status"])
    )
  names(returned_vector) <- c("predicted_m6A_prob", "predicted_m6A_status")

  return(returned_vector)
}
