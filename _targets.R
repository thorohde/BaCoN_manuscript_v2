library(targets)

devtools::load_all("D:/Promotion_projects_github/BaCoN/CRISPRBaCoN")
devtools::load_all("D:/Promotion_projects_github/BaCoN/BaconData")
source("R/tar_functions.R")

depmap_dir <- "D:/Promotion_databases/depmap/23Q2"

list(
  tar_target(
    methylation_file,
    "D:/Promotion_databases/depmap/CCLE_RRBS_TSS_1kb_20180614.txt",
    format = "file"
  ),
  tar_target(
    rnai_file,
    "D:/Promotion_databases/CCLE_DEMETER2_v6/D2_Achilles_gene_dep_scores.csv",
    format = "file"
  ),
  tar_target(
    protein_expression_file,
    "D:/Promotion_databases/gygi_protein_expression/protein_quant_current_normalized.csv.gz",
    format = "file"
  ),
  tar_target(
    protein_sample_file,
    "D:/Promotion_databases/gygi_protein_expression/Table_S1_Sample_information.xlsx",
    format = "file"
  ),
  tar_target(copy_number_release, c("23Q2", "24Q2")),
  tar_target(
    copy_number_file,
    file.path("D:/Promotion_databases/depmap", copy_number_release,
              paste0(copy_number_release, "_OmicsCNGene.csv")),
    pattern = map(copy_number_release),
    format = "file"
  ),
  tar_target(
    copy_number_complete,
    import_depmap(copy_number_file),
    pattern = map(copy_number_file),
    iteration = "list"
  ),
  tar_target(other_depmap_release, c("22Q4", "24Q2")),
  tar_target(
    other_expression_file,
    file.path("D:/Promotion_databases/depmap", other_depmap_release,
              paste0(other_depmap_release, "_OmicsExpressionProteinCodingGenesTPMLogp1.csv")),
    pattern = map(other_depmap_release),
    format = "file"
  ),
  tar_target(
    other_fitness_file,
    file.path("D:/Promotion_databases/depmap", other_depmap_release,
              paste0(other_depmap_release, "_CRISPRGeneEffect.csv")),
    pattern = map(other_depmap_release),
    format = "file"
  ),
  tar_target(
    other_model_file,
    file.path("D:/Promotion_databases/depmap", other_depmap_release,
              paste0(other_depmap_release, "_Model.csv")),
    pattern = map(other_depmap_release),
    format = "file"
  ),
  tar_target(
    uncorrected_fitness_file_24q2,
    "D:/Promotion_databases/depmap/24Q2/24Q2_CRISPRGeneEffectUncorrected.csv",
    format = "file"
  ),
  tar_target(
    uncorrected_chronos_complete_24q2,
    import_depmap(uncorrected_fitness_file_24q2, impute = TRUE)
  ),
  tar_target(
    other_gene_expression_complete,
    import_depmap(other_expression_file),
    pattern = map(other_expression_file),
    iteration = "list"
  ),
  tar_target(
    other_chronos_complete,
    import_depmap(other_fitness_file, impute = TRUE),
    pattern = map(other_fitness_file),
    iteration = "list"
  ),
  tar_target(
    copy_number_prediction,
    {
      effect <- if (copy_number_release == "23Q2") chronos_complete else {
        other_chronos_complete[[match("24Q2", other_depmap_release)]]
      }
      prediction <- make_prediction(copy_number_complete, effect, match_fitness_genes = FALSE)
      c(list(release = copy_number_release), summarize_prediction(prediction, 10000))
    },
    pattern = map(copy_number_release, copy_number_complete),
    iteration = "list"
  ),
  tar_target(
    other_default_prediction,
    {
      prediction <- make_prediction(
        other_gene_expression_complete, other_chronos_complete, expression_threshold = 1
      )
      c(list(release = other_depmap_release), summarize_prediction(prediction, 10000))
    },
    pattern = map(other_depmap_release, other_gene_expression_complete, other_chronos_complete),
    iteration = "list"
  ),
  tar_target(
    uncorrected_prediction_24q2,
    if (other_depmap_release == "24Q2") {
      prediction <- make_prediction(
        other_gene_expression_complete, uncorrected_chronos_complete_24q2,
        expression_threshold = 1
      )
      summarize_prediction(prediction, 10000)
    } else NULL,
    pattern = map(other_depmap_release, other_gene_expression_complete),
    iteration = "list"
  ),
  tar_target(
    expression_file,
    file.path(depmap_dir, "23Q2_OmicsExpressionProteinCodingGenesTPMLogp1.csv"),
    format = "file"
  ),
  tar_target(
    fitness_file,
    file.path(depmap_dir, "23Q2_CRISPRGeneEffect.csv"),
    format = "file"
  ),
  tar_target(
    model_file,
    file.path(depmap_dir, "23Q2_Model.csv"),
    format = "file"
  ),
  tar_target(
    cell_line_metadata,
    {
      metadata <- data.table::fread(model_file)
      metadata <- metadata[, .(cell_line = ModelID, ccle_code = CCLEName,
                               growthpattern = GrowthPattern,
                               OncotreePrimaryDisease, OncotreeLineage)]
      metadata[, lineage := data.table::fcase(
        OncotreePrimaryDisease == "Non-Small Cell Lung Cancer", "NSCLC",
        OncotreePrimaryDisease == "Lung Neuroendocrine Tumor", "SCLC",
        OncotreeLineage %in% c("Lung", "Skin", "Peripheral Nervous System"),
        OncotreePrimaryDisease,
        default = OncotreeLineage
      )]
      metadata[is.na(lineage), lineage := OncotreeLineage]
      metadata[, lineage := gsub("[-/ ]", "_", lineage)]
      metadata[, growthpattern := gsub("[-/ ]", "_", growthpattern)]
      metadata
    }
  ),
  tar_target(
    gene_metadata,
    {
      metadata <- data.table::copy(BaconData::gene_database_coding)
      metadata[, chromosome := chr]
      metadata[, chromosome_arm := ifelse(
        is.na(chr) | is.na(arm), NA_character_, paste0("chr", chr, arm)
      )]
      metadata
    }
  ),
  tar_target(gene_expression_complete, import_depmap(expression_file)),
  tar_target(chronos_complete, import_depmap(fitness_file, impute = TRUE)),
  tar_target(
    methylation_complete,
    import_methylation(methylation_file, cell_line_metadata, colnames(gene_expression_complete))
  ),
  tar_target(
    rnai_complete,
    import_rnai(rnai_file, cell_line_metadata, colnames(gene_expression_complete))
  ),
  tar_target(
    rnai_expression_prediction,
    {
      prediction <- make_prediction(
        expression_matrix(default_prediction), rnai_complete, match_fitness_genes = FALSE
      )
      summarize_prediction(prediction, 10000)
    }
  ),
  tar_target(
    methylation_prediction,
    {
      prediction <- make_prediction(
        methylation_complete, fitness(default_prediction), match_fitness_genes = FALSE
      )
      summarize_prediction(prediction, 10000)
    }
  ),
  tar_target(
    complete_lineage_regression,
    {
      cells <- intersect(rownames(gene_expression_complete), rownames(chronos_complete))
      lineage_regression(
        gene_expression_complete[cells, , drop = FALSE],
        chronos_complete[cells, , drop = FALSE],
        cell_line_metadata
      )
    }
  ),
  tar_target(
    complete_pearson_reference,
    BufferingPrediction(
      gene_expression_complete,
      chronos_complete,
      match_fitness_genes = FALSE
    ) |>
      correlate() |>
      correlations()
  ),
  tar_target(
    default_prediction,
    make_prediction(
      gene_expression_complete,
      chronos_complete,
      expression_threshold = 1
    )
  ),
  tar_target(default_top_predictions, top_predictions(default_prediction, pairs = 10000)),
  tar_target(
    default_matrix_stats,
    lapply(
      list(pearson = correlations(default_prediction), bacon = bacon_scores(default_prediction)),
      matrix_stats
    )
  ),
  tar_target(
    default_sample_scores,
    {
      scores <- bacon_scores(default_prediction)
      reference <- correlations(default_prediction)
      set.seed(692097)
      indices <- sample(seq_along(scores), 10000000)
      list(matrix = scores[indices], reference = reference[indices])
    }
  ),
  tar_target(
    default_pearson_predictions,
    BaconData::collect_predictions(correlations(default_prediction), pairs = 10000)
  ),
  tar_target(
    lineage_regression_prediction,
    {
      scores <- lineage_regression(
        expression_matrix(default_prediction), fitness(default_prediction), cell_line_metadata
      )
      reference <- correlations(default_prediction)
      list(
        predictions = BaconData::collect_predictions(
          scores, reference_matrix = reference, pairs = 5000
        ),
        stats = lapply(list(regression = scores, reference = reference), matrix_stats)
      )
    }
  ),
  tar_target(regression_covariate, c("none", "growthpattern")),
  tar_target(
    additional_regression_prediction,
    {
      scores <- lineage_regression(
        expression_matrix(default_prediction), fitness(default_prediction), cell_line_metadata,
        covariate = if (regression_covariate == "none") NULL else regression_covariate
      )
      reference <- correlations(default_prediction)
      list(
        model = regression_covariate,
        predictions = BaconData::collect_predictions(
          scores, reference_matrix = reference, pairs = 5000
        ),
        stats = lapply(list(regression = scores, reference = reference), matrix_stats)
      )
    },
    pattern = map(regression_covariate),
    iteration = "list"
  ),
  tar_target(
    spearman_prediction,
    {
      prediction <- make_prediction(
        gene_expression_complete,
        chronos_complete,
        expression_threshold = 1,
        correlation_method = "spearman"
      )
      set.seed(692097)
      indices <- sample(seq_along(correlations(prediction)), 10000000)
      list(
        bacon = top_predictions(prediction, pairs = 10000),
        spearman = BaconData::collect_predictions(
          correlations(prediction),
          reference_matrix = correlations(default_prediction),
          pairs = 10000
        ),
        stats = lapply(
          list(
            spearman = correlations(prediction),
            bacon = bacon_scores(prediction),
            reference = correlations(default_prediction)
          ),
          matrix_stats
        ),
        sample_scores = list(
          spearman = correlations(prediction)[indices],
          bacon = bacon_scores(prediction)[indices],
          reference = correlations(default_prediction)[indices]
        )
      )
    }
  ),
  tar_target(
    cell_line_subset_parameters,
    split(
      data.frame(
        size = rep(c(100, 200, 500), each = 10),
        replicate = rep(seq_len(10), 3),
        seed = c(
          26327, 42079, 87450, 69377, 15247, 27114, 76848, 85076, 91155, 61657,
          42790, 53560, 76948, 99320, 95753, 74973, 55784, 51426, 43000, 34779,
          24022, 78870, 31236, 67505, 39942, 28989, 54639, 52702, 33779, 83893
        )
      ),
      seq_len(30)
    ),
    iteration = "list"
  ),
  tar_target(
    cell_line_subset_prediction,
    {
      inputs <- select_cell_lines(
        expression_matrix(default_prediction), fitness(default_prediction),
        cell_line_subset_parameters
      )
      prediction <- make_prediction(inputs$expression, inputs$fitness)
      c(
        list(parameters = cell_line_subset_parameters, cells = inputs$cells),
        summarize_prediction(prediction, 5000)
      )
    },
    pattern = map(cell_line_subset_parameters),
    iteration = "list"
  ),
  tar_target(
    cell_line_subset_whitened_prediction,
    {
      inputs <- select_cell_lines(
        expression_matrix(default_prediction), fitness(default_prediction),
        cell_line_subset_parameters
      )
      reference <- cor(inputs$expression, inputs$fitness, use = "pairwise.complete.obs")
      prediction <- make_prediction(inputs$expression, inputs$fitness, whitening = "Cholesky")
      c(
        list(parameters = cell_line_subset_parameters, cells = inputs$cells),
        summarize_prediction(prediction, 5000, reference)
      )
    },
    pattern = map(cell_line_subset_parameters),
    iteration = "list"
  ),
  tar_target(
    cell_line_subset_combat_parameters,
    unlist(lapply(cell_line_subset_parameters, \(parameters) {
      lapply(c("lineage", "growthpattern", "chromosome", "chromosome_arm"), \(method) {
        c(parameters, list(method = method))
      })
    }), recursive = FALSE),
    iteration = "list"
  ),
  tar_target(
    cell_line_subset_combat_prediction,
    {
      inputs <- select_cell_lines(
        expression_matrix(default_prediction), fitness(default_prediction),
        cell_line_subset_combat_parameters
      )
      reference <- cor(inputs$expression, inputs$fitness, use = "pairwise.complete.obs")
      method <- cell_line_subset_combat_parameters$method
      prediction <- make_prediction(
        inputs$expression, inputs$fitness,
        cell_line_metadata = cell_line_metadata,
        gene_metadata = gene_metadata,
        combat_method = method,
        combat_axis = if (method %in% c("lineage", "growthpattern")) "cell_lines" else "genes"
      )
      c(
        list(parameters = cell_line_subset_combat_parameters, cells = inputs$cells),
        summarize_prediction(prediction, 5000, reference)
      )
    },
    pattern = map(cell_line_subset_combat_parameters),
    iteration = "list"
  ),
  tar_target(
    gene_space_parameters,
    split(
      expand.grid(
        expression_threshold = c(10, 30, 60, 100, 300, 600, 900, 1000),
        fitness_threshold = c(seq(0.2, 0.5, 0.05), 0.6, 0.8, 1, 1.2, 1.5)
      ),
      seq_len(96)
    ),
    iteration = "list"
  ),
  tar_target(
    dynamic_prediction,
    {
      inputs <- select_gene_space(gene_expression_complete, chronos_complete, gene_space_parameters)
      prediction <- make_prediction(
        inputs$expression,
        inputs$fitness,
        match_fitness_genes = FALSE
      )
      c(list(parameters = gene_space_parameters), summarize_prediction(prediction, 1500))
    },
    pattern = map(gene_space_parameters),
    iteration = "list"
  ),
  tar_target(
    dynamic_lineage_regression_prediction,
    {
      inputs <- select_gene_space(gene_expression_complete, chronos_complete, gene_space_parameters)
      expression_genes <- colnames(inputs$expression)
      fitness_genes <- colnames(inputs$fitness)
      scores <- complete_lineage_regression[expression_genes, fitness_genes, drop = FALSE]
      reference <- complete_pearson_reference[expression_genes, fitness_genes, drop = FALSE]
      list(
        parameters = gene_space_parameters,
        predictions = BaconData::collect_predictions(scores, reference_matrix = reference, pairs = 1500),
        stats = lapply(list(regression = scores, reference = reference), matrix_stats)
      )
    },
    pattern = map(gene_space_parameters),
    iteration = "list"
  ),
  tar_target(
    whitening_gene_space_parameters,
    Filter(\(x) x$fitness_threshold != 1.5, gene_space_parameters),
    iteration = "list"
  ),
  tar_target(
    dynamic_whitened_prediction,
    {
      inputs <- select_gene_space(gene_expression_complete, chronos_complete, whitening_gene_space_parameters)
      prediction <- make_prediction(
        inputs$expression,
        inputs$fitness,
        match_fitness_genes = FALSE,
        whitening = "Cholesky"
      )
      c(list(parameters = whitening_gene_space_parameters),
        summarize_prediction(prediction, 1500, complete_pearson_reference))
    },
    pattern = map(whitening_gene_space_parameters),
    iteration = "list"
  ),
  tar_target(
    combat_gene_space_parameters,
    unlist(lapply(gene_space_parameters, \(parameters) {
      lapply(c("lineage", "chromosome", "chromosome_arm"), \(method) {
        c(parameters, list(method = method))
      })
    }), recursive = FALSE),
    iteration = "list"
  ),
  tar_target(
    dynamic_combat_prediction,
    {
      inputs <- select_gene_space(gene_expression_complete, chronos_complete, combat_gene_space_parameters)
      method <- combat_gene_space_parameters$method
      prediction <- make_prediction(
        inputs$expression,
        inputs$fitness,
        cell_line_metadata = cell_line_metadata,
        gene_metadata = gene_metadata,
        match_fitness_genes = FALSE,
        combat_method = method,
        combat_axis = if (method == "lineage") "cell_lines" else "genes"
      )
      c(list(parameters = combat_gene_space_parameters),
        summarize_prediction(prediction, 1500, complete_pearson_reference))
    },
    pattern = map(combat_gene_space_parameters),
    iteration = "list"
  ),
  tar_target(whitening_method, c("PCA", "Cholesky")),
  tar_target(
    whitened_prediction,
    {
      prediction <- make_prediction(
        gene_expression_complete,
        chronos_complete,
        expression_threshold = 1,
        whitening = whitening_method
      )
      set.seed(692097)
      indices <- sample(seq_along(correlations(prediction)), 10000000)
      list(
        method = whitening_method,
        bacon = top_predictions(prediction, pairs = 10000),
        pearson = BaconData::collect_predictions(
          correlations(prediction),
          reference_matrix = correlations(default_prediction),
          pairs = 10000
        ),
        stats = lapply(
          list(
            pearson = correlations(prediction),
            bacon = bacon_scores(prediction),
            reference = correlations(default_prediction)
          ),
          matrix_stats
        ),
        sample_scores = list(
          pearson = correlations(prediction)[indices],
          bacon = bacon_scores(prediction)[indices],
          reference = correlations(default_prediction)[indices]
        )
      )
    },
    pattern = map(whitening_method),
    iteration = "list"
  )
)
