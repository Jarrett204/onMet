# OnMet final-table reconstruction
# UTF-8. This script uses base R and the standard stats and utils packages.
#
# results3  Read the five original results3.csv files and rebuild the final table.
# gene_sets Recalculate pathway enrichment first from a complete annotation table.
# replay    Recalculate the miRNA column from the seven pathway columns of an archive.
#           The archive's miRNA column is used only for comparison in this mode.
#
# For results3 mode, use folders such as GO结果/results3.csv, GO/results3.csv,
# or separate filenames such as GO_results3.csv in pathway_input.
# For gene_sets mode, provide Category, Pathway, Gene, and optionally Cancer.
# Gene can be one symbol per row or a comma-separated gene list. A blank Cancer
# applies the pathway to every cancer. Keep all tested pathways for BH correction.
# For replay mode, set pathway_input to your archived final CSV.
#
# Set the paths below and run with Rscript OnMet_Rebuild_Final.R.
# In RStudio, source this script and call rebuild_onmet(config).

config <- list(
  mode = "results3",
  pathway_input = "./work/做数据库网站用的一组数据",
  driver_csv = "./work/不算driverDB 的unique.csv",
  targets_csv = "./work/mirna/total宽格式.csv",
  output_csv = "./work/做数据库网站用的一组数据/OnMet_rebuild/最终结果2025.3.20格式已改.csv",
  background_size = 20190L,
  # Supply mirna-两行.csv, mirna-三行.csv and mirna-三行-2.csv here when available.
  priority_csvs = character(),
  reference_csv = NULL
)

categories <- c("GO", "Reactome", "HMDB", "Hallmark", "KEGG")
stage_columns <- c("Cancer", "Pathway", "Gene", "Set_In_set", "pValue", "FDR")
final_columns <- c(stage_columns, "Category", "Regulating_miRna")
missing_tokens <- c("", "na", "n/a", "nan", "null")

read_input <- function(path, columns = character()) {
  if (is.null(path) || length(path) != 1L || !file.exists(path)) {
    stop("Missing input file ", paste(path, collapse = ", "), call. = FALSE)
  }
  table <- utils::read.csv(
    path, check.names = FALSE, colClasses = "character",
    na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM"
  )
  absent <- setdiff(columns, names(table))
  if (length(absent)) {
    stop(path, " is missing columns ", paste(absent, collapse = ", "), call. = FALSE)
  }
  table
}

valid_tokens <- function(values) {
  values <- trimws(values)
  values[!is.na(values) & !tolower(values) %in% missing_tokens]
}

row_key <- function(category, cancer, pathway) {
  paste(category, cancer, pathway, sep = "\t")
}

read_results3 <- function(directory) {
  files <- vapply(categories, function(category) {
    candidates <- c(
      file.path(directory, paste0(category, "结果"), "results3.csv"),
      file.path(directory, category, "results3.csv"),
      file.path(directory, paste0(category, "_results3.csv"))
    )
    existing <- candidates[file.exists(candidates)]
    if (length(existing)) existing[[1L]] else candidates[[1L]]
  }, character(1))
  if (any(!file.exists(files))) {
    stop("Missing first-stage files\n",
         paste(files[!file.exists(files)], collapse = "\n"), call. = FALSE)
  }
  tables <- Map(function(path, category) {
    result <- read_input(path, stage_columns)[stage_columns]
    result$Category <- rep(category, nrow(result))
    result
  }, files, categories)
  result <- do.call(rbind, unname(tables))
  attr(result, "source_files") <- unname(files)
  result
}

build_results3 <- function(pathway_csv, driver_csv, background_size) {
  drivers <- read_input(driver_csv, c("Cancer_type", "driver_gene"))
  driver_sets <- lapply(split(drivers$driver_gene, drivers$Cancer_type), valid_tokens)
  driver_sets <- driver_sets[lengths(driver_sets) > 0L]
  if (!length(driver_sets)) {
    stop("No cancer gene sets were found in ", driver_csv, call. = FALSE)
  }
  catalog <- read_input(pathway_csv, c("Category", "Pathway", "Gene"))
  if (!"Cancer" %in% names(catalog) && "Cancer_type" %in% names(catalog)) {
    catalog$Cancer <- catalog$Cancer_type
  }
  if (!"Cancer" %in% names(catalog)) {
    catalog$Cancer <- rep("", nrow(catalog))
  }
  catalog$Cancer[is.na(catalog$Cancer)] <- ""
  if (!setequal(catalog$Category, categories)) {
    stop("Provide the complete annotation sets for GO, Reactome, HMDB, Hallmark and KEGG.",
         call. = FALSE)
  }
  groups <- split(seq_len(nrow(catalog)), row_key(catalog$Category, catalog$Cancer, catalog$Pathway))
  pathways <- catalog[vapply(groups, function(ids) ids[[1L]], integer(1)), , drop = FALSE]
  pathway_genes <- lapply(groups, function(ids) {
    valid_tokens(unlist(strsplit(catalog$Gene[ids], ",", fixed = TRUE), use.names = FALSE))
  })
  pathway_sizes <- lengths(pathway_genes)
  if (any(c(pathway_sizes, lengths(driver_sets)) > background_size)) {
    stop("A pathway or cancer gene set exceeds the background size.", call. = FALSE)
  }

  category_results <- lapply(categories, function(category) {
    pathway_ids <- which(pathways$Category == category)
    scopes <- lapply(names(driver_sets), function(cancer) {
      pathway_ids[pathways$Cancer[pathway_ids] %in% c("", cancer)]
    })
    number_tests <- sum(lengths(scopes))
    cancer_results <- Map(function(cancer, cases) {
      cancer_genes <- driver_sets[[cancer]]
      overlaps <- lapply(pathway_genes[cases], function(genes) intersect(cancer_genes, genes))
      hit_count <- lengths(overlaps)
      use <- hit_count >= 2L
      sizes <- pathway_sizes[cases[use]]
      number_tested <- sum(use)
      data.frame(
        Cancer = rep(cancer, number_tested),
        Pathway = pathways$Pathway[cases[use]],
        Gene = vapply(overlaps[use], paste, collapse = ",", FUN.VALUE = character(1)),
        Set_In_set = if (number_tested) paste0("'", hit_count[use], "/", sizes, "'") else character(),
        # Historical phyper(k, ...) call, including P = 0 when k is the upper support.
        pValue = stats::phyper(
          hit_count[use], sizes, background_size - sizes, length(cancer_genes),
          lower.tail = FALSE
        ),
        Category = rep(category, number_tested),
        stringsAsFactors = FALSE
      )
    }, names(driver_sets), scopes)
    result <- do.call(rbind, cancer_results)
    # All combinations with fewer than two hits contribute P = 1 to BH.
    result$FDR <- stats::p.adjust(result$pValue, method = "BH", n = number_tests)
    result[order(result$pValue), c(stage_columns, "Category"), drop = FALSE]
  })
  do.call(rbind, category_results)
}

attach_pathway_mirnas <- function(stage, selected, targets_path, background_size) {
  report <- stage[selected, c(stage_columns, "Category"), drop = FALSE]
  report$Regulating_miRna <- rep("NA", nrow(report))
  if (!nrow(report)) {
    return(report)
  }
  destinations <- split(seq_len(nrow(report)), row_key(report$Category, report$Cancer, report$Pathway))
  source <- which(!is.na(stage$Gene) & grepl(",", stage$Gene, fixed = TRUE))
  fragments <- strsplit(stage$Pathway[source], ",", fixed = TRUE)
  # In 123.R the split pathway name was passed as a vector to data.frame().
  # A hit was repeated for each fragment. The old join retained a fragment
  # only when it matched a full pathway label in the same category and cancer.
  destination_rows <- Map(function(index, pathway_parts) {
    keys <- row_key(stage$Category[index], stage$Cancer[index], pathway_parts)
    unlist(destinations[keys], use.names = FALSE)
  }, source, fragments)
  routable <- lengths(destination_rows) > 0L
  source <- source[routable]
  destination_rows <- destination_rows[routable]
  if (!length(source)) {
    return(report)
  }

  target_table <- read_input(targets_path, c("miRNA", "gene"))
  target_lists <- strsplit(target_table$gene, ",", fixed = TRUE)
  target_genes <- lapply(target_lists, valid_tokens)
  usable <- lengths(target_genes) > 0L & !is.na(target_table$miRNA) & nzchar(target_table$miRNA)
  target_names <- trimws(target_table$miRNA[usable])
  # The archive used the original list length, including embedded NA tokens.
  target_sizes <- lengths(target_lists)[usable]
  target_genes <- target_genes[usable]
  if (!length(target_names)) {
    stop("No usable miRNA target lists were found in ", targets_path, call. = FALSE)
  }
  if (any(target_sizes > background_size)) {
    stop("A miRNA target list exceeds the background size.", call. = FALSE)
  }
  query_lists <- strsplit(stage$Gene[source], ",", fixed = TRUE)
  query_genes <- lapply(query_lists, valid_tokens)
  gene_names <- unique(unlist(query_genes, use.names = FALSE))
  hit_matrix <- matrix(FALSE, nrow = length(gene_names), ncol = length(target_names))
  for (column in seq_along(target_names)) {
    positions <- match(target_genes[[column]], gene_names, nomatch = 0L)
    hit_matrix[positions[positions > 0L], column] <- TRUE
  }

  by_destination <- vector("list", nrow(report))
  for (index in seq_along(source)) {
    positions <- match(unique(query_genes[[index]]), gene_names)
    overlaps <- colSums(hit_matrix[positions, , drop = FALSE])
    shortlist <- which(overlaps >= 2L)
    if (!length(shortlist)) {
      next
    }
    draws <- length(query_lists[[index]])
    if (draws > background_size) {
      stop("A pathway hit list exceeds the background size.", call. = FALSE)
    }
    p <- stats::phyper(
      overlaps[shortlist], target_sizes[shortlist],
      background_size - target_sizes[shortlist], draws, lower.tail = FALSE
    )
    admitted <- target_names[shortlist[p < 0.05]]
    for (destination in destination_rows[[index]]) {
      by_destination[[destination]] <- c(by_destination[[destination]], admitted)
    }
  }
  has_mirna <- lengths(by_destination) > 0L
  report$Regulating_miRna[has_mirna] <- vapply(
    by_destination[has_mirna], paste, collapse = ",", FUN.VALUE = character(1)
  )
  report
}

apply_mircancer_priority <- function(report, files) {
  if (!length(files)) {
    return(report)
  }
  sources <- lapply(files, function(path) {
    table <- read_input(path)
    cancer <- match(TRUE, tolower(names(table)) %in% c("cancer", "cancer_type", "cancertype"))
    mirna <- match(TRUE, tolower(names(table)) %in% c("mirld", "mirid", "mirna"))
    if (is.na(cancer) || is.na(mirna)) {
      stop("Expected cancer and miRNA columns in ", path, call. = FALSE)
    }
    data.frame(Cancer = trimws(table[[cancer]]), miRNA = tolower(trimws(table[[mirna]])))
  })
  catalog <- do.call(rbind, sources)
  by_cancer <- split(catalog$miRNA, catalog$Cancer)
  for (i in which(report$Regulating_miRna != "NA")) {
    miRNAs <- strsplit(report$Regulating_miRna[i], ",", fixed = TRUE)[[1L]]
    selected <- tolower(miRNAs) %in% by_cancer[[report$Cancer[i]]]
    if (any(selected)) {
      # The second script moves overlapping names to the front and uses unique().
      report$Regulating_miRna[i] <- paste(unique(c(miRNAs[selected], miRNAs)), collapse = ",")
    }
  }
  report
}

archive_display <- function(values) {
  numeric_values <- as.numeric(values)
  positive <- numeric_values[!is.na(numeric_values) & numeric_values > 0]
  if (length(positive)) {
    numeric_values[!is.na(numeric_values) & numeric_values == 0] <- min(positive)
  }
  as.character(signif(numeric_values, 3L))
}

compare_archive <- function(report, path) {
  archive <- read_input(path, final_columns)
  keys <- function(data) row_key(data$Category, data$Cancer, data$Pathway)
  old_keys <- keys(archive)
  new_keys <- keys(report)
  if (anyDuplicated(old_keys) || anyDuplicated(new_keys)) {
    warning("Duplicate category, cancer and pathway keys prevent a one-to-one comparison.", call. = FALSE)
    return(invisible(NULL))
  }
  index <- match(old_keys, new_keys)
  common <- !is.na(index)
  normalize_lists <- function(column, sort_names = FALSE) {
    vapply(strsplit(column, ",", fixed = TRUE), function(entries) {
      entries <- valid_tokens(entries)
      if (sort_names) entries <- sort(entries)
      paste(entries, collapse = ",")
    }, character(1))
  }
  current <- report[index[common], , drop = FALSE]
  prior <- archive[common, , drop = FALSE]
  same <- function(column) sum(current[[column]] == prior[[column]], na.rm = TRUE)
  cat(sprintf("Archive comparison\n  Keys matched %d of %d. Output-only keys %d.\n",
              sum(common), nrow(archive), sum(!new_keys %in% old_keys)))
  cat(sprintf("  Gene and Gene/Pathway-count columns matched %d and %d of %d.\n",
              same("Gene"), same("Set_In_set"), sum(common)))
  cat(sprintf("  Pathway P values and FDR matched %d and %d of %d numerically.\n",
              sum(as.numeric(current$pValue) == as.numeric(prior$pValue), na.rm = TRUE),
              sum(as.numeric(current$FDR) == as.numeric(prior$FDR), na.rm = TRUE), sum(common)))
  cat(sprintf("  miRNA names with multiplicities matched %d of %d. Exact list order matched %d.\n",
              sum(normalize_lists(current$Regulating_miRna, TRUE) ==
                    normalize_lists(prior$Regulating_miRna, TRUE)), sum(common),
              sum(normalize_lists(current$Regulating_miRna) == normalize_lists(prior$Regulating_miRna))))
}

rebuild_onmet <- function(settings) {
  mode <- match.arg(settings$mode, c("results3", "gene_sets", "replay"))
  background_size <- settings$background_size
  if (length(background_size) != 1L || is.na(background_size) ||
      background_size < 1 || background_size != as.integer(background_size)) {
    stop("background_size must be a positive integer.", call. = FALSE)
  }
  stage <- switch(
    mode,
    results3 = read_results3(settings$pathway_input),
    gene_sets = build_results3(settings$pathway_input, settings$driver_csv, background_size),
    replay = read_input(settings$pathway_input, c(stage_columns, "Category"))[c(stage_columns, "Category")]
  )
  selected <- if (mode == "replay") {
    seq_len(nrow(stage))
  } else {
    which(as.numeric(stage$pValue) < 0.05)
  }
  report <- attach_pathway_mirnas(stage, selected, settings$targets_csv, background_size)
  report <- apply_mircancer_priority(report, settings$priority_csvs)
  if (mode != "replay") {
    # Match the archived display convention after applying the full-precision cutoff.
    report$pValue <- archive_display(report$pValue)
    report$FDR <- archive_display(report$FDR)
    report <- report[order(report$Regulating_miRna == "NA"), , drop = FALSE]
  }
  reference <- settings$reference_csv
  if (mode == "replay" && is.null(reference)) {
    reference <- settings$pathway_input
  }
  protected <- c(reference, settings$pathway_input, settings$targets_csv, settings$driver_csv,
                 settings$priority_csvs, attr(stage, "source_files"))
  if (normalizePath(settings$output_csv, mustWork = FALSE) %in%
      normalizePath(protected, mustWork = FALSE)) {
    stop("Choose an output path distinct from the input and reference files.", call. = FALSE)
  }
  if (!is.null(reference)) {
    compare_archive(report, reference)
  }
  dir.create(dirname(settings$output_csv), showWarnings = FALSE, recursive = TRUE)
  utils::write.table(
    report[final_columns], file = settings$output_csv, sep = ",", eol = "\r\n",
    quote = TRUE, row.names = FALSE, qmethod = "double", na = "NA", fileEncoding = "UTF-8"
  )
  cat(sprintf("Wrote %d pathway rows (%d with miRNA) to %s\n",
              nrow(report), sum(report$Regulating_miRna != "NA"), settings$output_csv))
  invisible(report)
}

if (sys.nframe() == 0L) {
  rebuild_onmet(config)
}
