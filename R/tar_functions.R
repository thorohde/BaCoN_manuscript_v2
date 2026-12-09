matrix_stats <- \(matrix) list(
  nrow = nrow(matrix),
  ncol = ncol(matrix),
  na_perc = mean(is.na(matrix)),
  mean = mean(matrix, na.rm = TRUE),
  sd = sd(matrix, na.rm = TRUE)
)

lineage_regression <- \(expression, fitness, cell_line_metadata,
                                 covariate = "lineage") {
  adjustment <- if (is.null(covariate)) NULL else cell_line_metadata[[covariate]][
    match(rownames(expression), cell_line_metadata$cell_line)
  ]
  scores <- matrix(
    NA_real_, ncol(expression), ncol(fitness),
    dimnames = list(colnames(expression), colnames(fitness))
  )
  for (i in seq_len(ncol(expression))) {
    for (j in seq_len(ncol(fitness))) {
      model <- if (is.null(covariate)) {
        summary(lm(fitness[, j] ~ expression[, i]))
      } else {
        summary(lm(fitness[, j] ~ expression[, i] + adjustment))
      }
      coefficients <- model$coefficients
      if ("expression[, i]" %in% rownames(coefficients)) {
        slope <- coefficients["expression[, i]", "Estimate"]
        p_value <- coefficients["expression[, i]", "Pr(>|t|)"]
        scores[i, j] <- sign(slope) * -log10(p_value)
      }
    }
  }
  scores
}

select_cell_lines <- \(expression, fitness, parameters) {
  set.seed(parameters$seed)
  cells <- sample(rownames(expression), parameters$size)
  list(
    cells = cells,
    expression = expression[cells, , drop = FALSE],
    fitness = fitness[cells, , drop = FALSE]
  )
}

select_gene_space <- \(expression, fitness, parameters) {
  cells <- intersect(rownames(expression), rownames(fitness))
  expression <- expression[cells, , drop = FALSE]
  expression_genes <- colSums(expression >= 3, na.rm = TRUE) >=
    parameters$expression_threshold
  fitness_genes <- colSums(abs(fitness) > parameters$fitness_threshold) >= 30

  list(
    expression = expression[, expression_genes, drop = FALSE],
    fitness = fitness[, fitness_genes, drop = FALSE]
  )
}

make_prediction <- \(expression, fitness, expression_threshold = NULL,
                         match_fitness_genes = TRUE, cell_line_metadata = NULL,
                         gene_metadata = NULL, whitening = NULL,
                         combat_method = NULL, combat_axis = NULL,
                         correlation_method = "pearson") {
  prediction <- BufferingPrediction(
    expression, fitness,
    expression_threshold = expression_threshold,
    match_fitness_genes = match_fitness_genes,
    cell_line_metadata = cell_line_metadata,
    gene_metadata = gene_metadata
  )
  if (!is.null(whitening)) prediction <- whiten_input(prediction, method = whitening)
  if (!is.null(combat_method)) {
    prediction <- combat(prediction, method = combat_method, axis = combat_axis)
  }
  prediction |> correlate(method = correlation_method) |> BaCoN()
}

summarize_prediction <- \(prediction, pairs, reference = NULL) {
  scores <- correlations(prediction)
  if (!is.null(reference)) {
    reference <- reference[rownames(scores), colnames(scores), drop = FALSE]
  }
  matrices <- list(pearson = scores, bacon = bacon_scores(prediction))
  if (!is.null(reference)) matrices$reference <- reference

  list(
    bacon = top_predictions(prediction, pairs = pairs),
    pearson = BaconData::collect_predictions(
      scores, reference_matrix = reference, pairs = pairs
    ),
    stats = lapply(matrices, matrix_stats)
  )
}
