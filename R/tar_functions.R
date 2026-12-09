matrix_stats <- \(matrix) list(
  nrow = nrow(matrix),
  ncol = ncol(matrix),
  na_perc = mean(is.na(matrix)),
  mean = mean(matrix, na.rm = TRUE),
  sd = sd(matrix, na.rm = TRUE)
)

import_methylation <- \(file, cell_line_metadata, expression_genes) {
  data <- data.table::fread(file)
  cells <- intersect(names(data)[-(1:7)], cell_line_metadata$ccle_code)
  data <- data[gene %in% expression_genes, c("gene", cells), with = FALSE]
  data <- data.table::melt(data, id.vars = "gene", variable.name = "ccle_code",
                           value.name = "methylation", variable.factor = FALSE)
  data[, cell_line := cell_line_metadata$cell_line[match(ccle_code, cell_line_metadata$ccle_code)]]
  data <- data[, .(methylation = mean(methylation, na.rm = TRUE)), by = .(cell_line, gene)]
  data <- data.table::dcast(data, cell_line ~ gene, value.var = "methylation")
  cells <- data$cell_line
  data[, cell_line := NULL]
  result <- as.matrix(data)
  rownames(result) <- cells
  result
}

import_rnai <- \(file, cell_line_metadata, expression_genes) {
  data <- data.table::fread(file)
  genes <- sub(" \\(.*$", "", data[[1]])
  cells <- intersect(names(data)[-1], cell_line_metadata$ccle_code)
  data <- as.matrix(data[genes %in% expression_genes, cells, with = FALSE])
  rownames(data) <- genes[genes %in% expression_genes]
  result <- t(data)
  rownames(result) <- cell_line_metadata$cell_line[match(cells, cell_line_metadata$ccle_code)]
  result
}

import_protein_expression <- \(file, sample_file, cell_line_metadata) {
  data <- data.table::fread(file)
  cells <- names(data)[49:426]
  data <- data[Gene_Symbol != "", c("Gene_Symbol", cells), with = FALSE]
  data <- data[, lapply(.SD, mean, na.rm = TRUE), by = Gene_Symbol, .SDcols = cells]
  genes <- data$Gene_Symbol
  data[, Gene_Symbol := NULL]
  result <- t(as.matrix(data))
  colnames(result) <- genes
  result <- result[, colSums(!is.na(result)) > 200, drop = FALSE]

  samples <- data.table::as.data.table(readxl::read_xlsx(sample_file, sheet = 2))
  data.table::setnames(samples, make.names(names(samples)))
  samples[Cell.Line == "CNI-H1568", Cell.Line := "NCI-H1568"]
  codes <- sub("_TenPx.*$", "", rownames(result))
  codes[!codes %in% samples$CCLE.Code] <- NA_character_
  models <- cell_line_metadata$cell_line[match(codes, cell_line_metadata$ccle_code)]
  keep <- !is.na(models) & !duplicated(models)
  result <- result[keep, , drop = FALSE]
  rownames(result) <- models[keep]
  result
}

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
