evaluate_buffering_prediction <- \(object, reference = correlations(object), pairs = 5000,
                                    true_positive_pairs, proximity_pairs,
                                    protected_pairs = true_positive_pairs,
                                    scores = c("correlation", "BaCoN"),
                                    sample_scores = character()) {
  matrices <- list()
  if ("correlation" %in% scores) matrices$correlation <- correlations(object)
  if ("BaCoN" %in% scores) matrices$BaCoN <- bacon_scores(object)
  if ("regression" %in% scores) matrices$regression <- regression_results(object)$scores

  purrr::imap(matrices, \(matrix, score) {
    predictions <- top_predictions(object, pairs = pairs,
                                   reference_correlations = reference, score = score) |>
      annotate_predictions(object = object, true_positive_pairs = true_positive_pairs,
                           proximity_pairs = proximity_pairs,
                           protected_pairs = protected_pairs,
                           coexpression_source = "original") |>
      as.data.table()
    stats <- if (is.null(reference)) list() else list(
      ref_mean = mean(reference, na.rm = TRUE),
      ref_sd = sd(reference, na.rm = TRUE))
    result <- list(predictions = predictions, matrix_stats = stats)
    if (score %in% sample_scores) {
      set.seed(692097)
      ss <- sample(1:length(matrix), 10000000)
      result$sample_scores <- list(matrix = matrix[ss])
      if (!is.null(reference)) result$sample_scores$reference <- reference[ss]
    }
    result
  })
}
