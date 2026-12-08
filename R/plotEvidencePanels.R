evidencePanelTheme <- function() {
  plotEvidenceTheme() +
    ggplot2::theme(
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(lineheight = 0.95),
      panel.grid.major.y = ggplot2::element_line(colour = "#E5EDF1", linewidth = 0.35),
      plot.title.position = "plot",
      plot.margin = ggplot2::margin(9, 16, 9, 10)
    )
}

evidencePanels <- function(panels, title, subtitle = NULL, caption = NULL) {
  panels <- Map(function(p, letter) {
    p + ggplot2::labs(title = paste(letter, p$labels$title, sep = "  "))
  }, panels, LETTERS[seq_along(panels)])
  patchwork::wrap_plots(panels, ncol = 1) +
    patchwork::plot_annotation(
      title = title, subtitle = subtitle, caption = caption,
      theme = ggplot2::theme(
        text = ggplot2::element_text(family = "sans", colour = "#172B3A"),
        plot.title = ggplot2::element_text(size = 16, face = "bold"),
        plot.subtitle = ggplot2::element_text(size = 10, colour = "#486071"),
        plot.caption = ggplot2::element_text(size = 8, colour = "#486071", hjust = 0),
        plot.margin = ggplot2::margin(10, 12, 10, 12)
      )
    )
}

evidenceVariant <- function(variant) {
  variant <- sub("^CHR", "", toupper(variant))
  gsub("[:-]", "_", sub("_B38$", "", variant))
}

colocEvidencePanels <- function(p, coloc, phewas, eqtl, phenotype_map) {
  key <- unique(evidenceVariant(coloc$query_variant))
  if (length(key) != 1L || anyNA(key) || !grepl("^[^_]+_[0-9]+_[ACGT]_[ACGT]$", key)) {
    stop("Use full genColoc() output for one query variant.", call. = FALSE)
  }
  effect_allele <- sub(".*_", "", key)
  panels <- list()
  if (!is.null(phewas)) {
    columns <- c("assembly", "variant", "trait", "rsid", "status", "effect_allele",
                 "effect_scale", "cohort", "beta", "se", "cases")
    if (!is.data.frame(phewas) || !all(columns %in% names(phewas))) {
      stop("Supply selected rows from full genPhewas() output.", call. = FALSE)
    }
    provenance <- attr(phewas, "provenance")
    queries <- attr(phewas, "queries")
    phewas <- phewas[phewas$status %in% "reported" & phewas$effect_scale %in% "log odds" &
                       is.finite(phewas$beta) & is.finite(phewas$se) & phewas$se > 0, , drop = FALSE]
    if (!nrow(phewas)) stop("Select PheWAS records with reported log odds and standard errors.", call. = FALSE)
    checkEvidencePhenotype(phewas, coloc, phenotype_map)
    rsids <- unique(phewas$rsid)
    if (length(rsids) != 1L || is.na(rsids) || !isSnpId(rsids) ||
        !all(phewas$effect_allele %in% effect_allele)) {
      stop("Select PheWAS records for one rsID and the same effect allele.", call. = FALSE)
    }
    checkEvidencePlacement(phewas, key, rsids, provenance$dbsnp_placements, queries)
    phewas$label <- paste0(phewas$cohort, "\n", format(phewas$cases, big.mark = ",", trim = TRUE), " cases")
    phewas$label <- factor(phewas$label, levels = rev(unique(phewas$label)))
    phewas$lower <- phewas$beta - stats::qnorm(0.975) * phewas$se
    phewas$upper <- phewas$beta + stats::qnorm(0.975) * phewas$se
    panels[[length(panels) + 1L]] <- ggplot2::ggplot(phewas, ggplot2::aes(y = .data$label, x = .data$beta)) +
      ggplot2::geom_vline(xintercept = 0, colour = "#A6BAC6", linetype = "dashed", linewidth = 0.4) +
      ggplot2::geom_segment(ggplot2::aes(x = .data$lower, xend = .data$upper, yend = .data$label),
                           colour = "#176681", linewidth = 0.75) +
      ggplot2::geom_point(colour = "#176681", size = 3) +
      ggplot2::expand_limits(x = 0) +
      ggplot2::labs(title = paste(phewas$trait[1], "across cohorts"),
                    subtitle = "Cohort-specific estimates and 95% Wald intervals",
                    x = paste0("Log odds per ", effect_allele, " allele"), y = NULL) +
      evidencePanelTheme()
  }
  if (!is.null(eqtl)) {
    columns <- c("variant", "gene", "tissue", "effect_allele", "nes")
    if (!is.data.frame(eqtl) || !all(columns %in% names(eqtl))) {
      stop("Supply selected rows from full genQtl() output.", call. = FALSE)
    }
    eqtl <- eqtl[is.finite(eqtl$nes), , drop = FALSE]
    if (!nrow(eqtl) || !all(evidenceVariant(eqtl$variant) %in% key) ||
        !all(eqtl$effect_allele %in% effect_allele)) {
      stop("Select eQTL rows for the same GRCh38 variant and effect allele.", call. = FALSE)
    }
    eqtl$label <- paste(eqtl$gene, eqtl$tissue, sep = "  |  ")
    if (anyDuplicated(eqtl$label)) stop("Select one eQTL estimate per gene and tissue.", call. = FALSE)
    eqtl$label <- factor(eqtl$label, levels = rev(eqtl$label))
    eqtl$direction <- ifelse(eqtl$nes < 0, "Negative", "Positive")
    panels[[length(panels) + 1L]] <- ggplot2::ggplot(eqtl, ggplot2::aes(y = .data$label, x = .data$nes)) +
      ggplot2::geom_vline(xintercept = 0, colour = "#A6BAC6", linetype = "dashed", linewidth = 0.4) +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$nes, yend = .data$label),
                           colour = "#B9CBD5", linewidth = 0.6) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$direction, shape = .data$direction), size = 3) +
      ggplot2::scale_colour_manual(values = c(Negative = "#AD501E", Positive = "#176681")) +
      ggplot2::scale_shape_manual(values = c(Negative = 17, Positive = 16)) +
      ggplot2::labs(title = "Expression effects by tissue", subtitle = "GTEx v8",
                    x = paste0("Normalized effect per ", effect_allele, " allele"), y = NULL) +
      evidencePanelTheme() + ggplot2::theme(legend.position = "none")
  }
  genes <- paste(unique(stats::na.omit(coloc$gene)), collapse = " / ")
  if (nchar(genes) > 45L || !nzchar(genes)) genes <- "Molecular QTL candidates"
  qtl_source <- if (length(unique(coloc$qtl_project)) == 1L) gsub("_", " ", unique(coloc$qtl_project))
  source <- if (length(unique(coloc$gwas_study)) == 1L) unique(coloc$gwas_study)
  last <- p + ggplot2::labs(title = "Colocalisation by candidate gene",
                            subtitle = paste(c(source, qtl_source, "Open Targets"), collapse = "  |  "))
  title <- paste0(genes, " at ", if (is.null(phewas)) key else rsids)
  evidencePanels(c(panels, list(last)), title,
                 subtitle = paste0("GRCh38 ", gsub("_", ":", key), "  |  Effect allele ", effect_allele))
}

checkEvidencePhenotype <- function(phewas, coloc, phenotype_map) {
  normalise <- function(x) tolower(gsub("[[:space:]]+", " ", trimws(x)))
  studies <- unique(coloc[c("gwas_study", "phenotype")])
  phenotype_columns <- c("cohort", "phenotype_id", "gwas_study")
  if (!is.null(phenotype_map)) {
    if (!is.data.frame(phenotype_map) || !all(phenotype_columns %in% names(phenotype_map))) {
      stop("Supply phenotype_map with cohort, phenotype_id and gwas_study columns.", call. = FALSE)
    }
    phenotype_map <- phenotype_map[phenotype_columns]
    if (anyNA(phenotype_map) || any(!nzchar(trimws(unlist(phenotype_map))))) {
      stop("Supply complete phenotype_map records.", call. = FALSE)
    }
  }
  for (i in seq_len(nrow(studies))) {
    trait <- normalise(studies$phenotype[i])
    matches <- !is.na(trait) & nzchar(trait) & normalise(phewas$trait) %in% trait
    if (!is.null(phenotype_map) && "phenotype_id" %in% names(phewas)) {
      rows <- phenotype_map$gwas_study %in% studies$gwas_study[i]
      keys <- paste(phenotype_map$cohort[rows], phenotype_map$phenotype_id[rows], sep = "\n")
      mapped <- stats::complete.cases(phewas[c("cohort", "phenotype_id")]) &
        paste(phewas$cohort, phewas$phenotype_id, sep = "\n") %in% keys
      matches <- matches | mapped
    }
    if (!all(matches)) {
      stop("PheWAS phenotype does not match GWAS study ", studies$gwas_study[i],
           ". Select the corresponding trait or supply a verified phenotype_map.", call. = FALSE)
    }
  }
}

checkEvidencePlacement <- function(phewas, key, rsid, placements, queries) {
  observed <- evidenceVariant(phewas$variant)
  build38 <- phewas$assembly %in% "GRCh38"
  allele_pair <- function(x) sub("^[^_]+_[^_]+_", "", x)
  if (anyNA(observed) || any(!phewas$assembly %in% c("GRCh37", "GRCh38")) ||
      any(observed[build38] != key) || any(allele_pair(observed) != allele_pair(key))) {
    stop("PheWAS variant coordinates or alleles do not match the colocalisation input.", call. = FALSE)
  }
  if (all(build38)) return(invisible(NULL))
  if (!NROW(placements) && is.data.frame(queries) &&
      all(c("rsid", "assembly", "variant") %in% names(queries))) {
    placements <- data.frame(rsid = queries$rsid, assembly = queries$assembly, key = queries$variant)
  }
  required <- unique(c(paste("GRCh38", key), paste(phewas$assembly, observed)))
  recorded <- function(x) {
    x <- x[x$rsid %in% rsid, , drop = FALSE]
    paste(x$assembly, evidenceVariant(x$key))
  }
  if (NROW(placements) && all(required %in% recorded(placements))) return(invisible(NULL))
  resolved <- tryCatch(phewasRefSnp(rsid), error = function(e) {
    stop("Could not verify the GRCh37-to-GRCh38 dbSNP placements for ", rsid,
         ". ", conditionMessage(e), call. = FALSE)
  })
  if (!NROW(resolved$variants) || !identical(resolved$rsid, rsid) ||
      !all(required %in% recorded(data.frame(rsid = resolved$rsid, resolved$variants)))) {
    stop("The PheWAS variant does not match the dbSNP cross-assembly placements for ", rsid, ".",
         call. = FALSE)
  }
  invisible(NULL)
}

drugEvidencePanels <- function(x, reports, outcomes, stages) {
  columns <- c("drug", "disease", "stage", "status", "nct")
  registry <- if (is.data.frame(reports) && all(columns %in% names(reports))) {
    keys <- intersect(c("drug_id", "disease_id", "ensembl", "drug", "disease"), names(x))
    keys <- intersect(keys, names(reports))
    matched <- dplyr::semi_join(reports, unique(x[keys]), by = keys)
    unique(matched[!is.na(matched$nct) & matched$stage %in% names(stages), columns])
  }
  if (!NROW(registry)) {
    if (!is.null(outcomes)) stop("Supply genDrug() output with matching trial records.", call. = FALSE)
    return(NULL)
  }
  groups <- unique(x[c("drug", "disease")])
  groups$row <- seq_len(nrow(groups))
  registry <- dplyr::left_join(registry, groups, by = c("drug", "disease"))
  status_labels <- c(COMPLETED = "Completed", ACTIVE_NOT_RECRUITING = "Active, closed",
                     RECRUITING = "Recruiting", NOT_YET_RECRUITING = "Planned",
                     TERMINATED = "Terminated", WITHDRAWN = "Withdrawn", SUSPENDED = "Suspended",
                     ENROLLING_BY_INVITATION = "By invitation")
  registry$study_status <- unname(status_labels[registry$status])
  registry$study_status[is.na(registry$study_status)] <- "Other / unknown"
  summary <- dplyr::summarise(registry, trials = dplyr::n_distinct(.data$nct),
                              .by = c("row", "stage", "study_status"))
  summary <- summary[order(summary$study_status), , drop = FALSE]
  cells <- dplyr::summarise(summary,
    detail = paste(paste(.data$trials, .data$study_status), collapse = "\n"),
    .by = c("row", "stage"))
  cells$phase <- factor(cells$stage, levels = names(stages))
  cells$label_row <- factor(cells$row, levels = rev(groups$row))
  labels <- vapply(groups$row, function(i) {
    drug <- x[x$drug %in% groups$drug[i] & x$disease %in% groups$disease[i], , drop = FALSE]
    action <- unique(stats::na.omit(drug$action))
    curation <- unique(stats::na.omit(drug$mechanism_source))
    detail <- c(tolower(gsub("_", " ", action)),
                if ("manual" %in% curation) "curated",
                if ("electronic" %in% curation) "inferred")
    title <- tools::toTitleCase(tolower(groups$drug[i]))
    if (length(unique(x$disease)) > 1L) title <- paste0(title, "\n", groups$disease[i])
    paste(c(title, if (length(detail)) paste(detail, collapse = " / ")), collapse = "\n")
  }, character(1))
  labels <- stats::setNames(labels, groups$row)
  p <- ggplot2::ggplot(cells, ggplot2::aes(x = .data$phase, y = .data$label_row)) +
    ggplot2::geom_tile(width = 0.88, height = 0.8, fill = "#E8F2F5") +
    ggplot2::geom_text(ggplot2::aes(label = .data$detail), size = 3.1, lineheight = 0.95, colour = "#19465A") +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::scale_x_discrete(labels = stages, position = "top") +
    ggplot2::labs(title = "Mechanisms and registered trials",
                  subtitle = paste0(length(unique(registry$nct)), " distinct NCT records  |  Open Targets / ClinicalTrials.gov"),
                  x = NULL, y = NULL) +
    evidencePanelTheme() +
    ggplot2::theme(axis.line.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(face = "bold", colour = "#19465A"),
                   panel.grid.major.y = ggplot2::element_blank())
  title <- if (length(unique(x$disease)) == 1L) tools::toTitleCase(unique(x$disease)) else "Drug indications"
  subtitle <- paste(unique(x$gene), collapse = " / ")
  if (is.null(outcomes)) return(p + ggplot2::labs(title = paste(subtitle, title, sep = "  |  ")))
  trial_info <- attr(outcomes, "trials")
  if (is.data.frame(outcomes) && !nrow(outcomes) && is.data.frame(trial_info) && nrow(trial_info) == 1L &&
      trial_info$nct %in% registry$nct && trial_info$results %in% c("not_posted", "no_posted_outcomes")) {
    status <- tools::toTitleCase(tolower(gsub("_", " ", trial_info$status)))
    caption <- paste(trial_info$nct, status, "Outcome measures not posted", sep = "  |  ")
    return(p + ggplot2::labs(title = paste(subtitle, title, sep = "  |  "), caption = caption))
  }
  evidencePanels(list(p, drugOutcomePanel(outcomes, registry)), title, subtitle = subtitle)
}

drugOutcomePanel <- function(outcomes, registry) {
  columns <- c("nct", "endpoint", "arm", "percent", "n")
  if (!is.data.frame(outcomes) || !all(columns %in% names(outcomes)) || !nrow(outcomes) ||
      !is.numeric(outcomes$percent) || !is.numeric(outcomes$n) ||
      anyNA(outcomes[columns]) || any(!is.finite(outcomes$percent) | outcomes$percent < 0 | outcomes$percent > 100) ||
      any(!is.finite(outcomes$n) | outcomes$n < 1 | outcomes$n != floor(outcomes$n)) ||
      length(unique(outcomes$nct)) != 1L || anyDuplicated(outcomes[c("endpoint", "arm")]) ||
      any(!nzchar(trimws(outcomes$endpoint)) | !nzchar(trimws(outcomes$arm)))) {
    stop("Supply one trial with endpoint, arm, percentage and denominator for each row.", call. = FALSE)
  }
  nct <- unique(toupper(outcomes$nct))
  trial <- registry[registry$nct %in% nct, , drop = FALSE]
  if (!nrow(trial)) stop("Outcome trial ID must match a displayed NCT record.", call. = FALSE)
  timepoints <- if ("timepoint" %in% names(outcomes)) unique(stats::na.omit(outcomes$timepoint))
  if (length(timepoints) > 1L) stop("Select measurements from one outcome time frame.", call. = FALSE)
  outcomes$arm_label <- paste0(outcomes$arm, " (n = ", outcomes$n, ")")
  outcomes$label <- paste0(stringr::str_wrap(outcomes$endpoint, 34), "\n",
                            stringr::str_wrap(outcomes$arm_label, 34))
  outcomes$label <- factor(outcomes$label, levels = rev(outcomes$label))
  outcomes$display <- sprintf("%.1f%%", outcomes$percent)
  outcomes$arm <- factor(outcomes$arm, levels = unique(outcomes$arm))
  fill <- stats::setNames(rep_len(c("#176681", "#9EBDCA", "#AD501E", "#556682"),
                                  nlevels(outcomes$arm)), levels(outcomes$arm))
  ggplot2::ggplot(outcomes, ggplot2::aes(x = .data$percent, y = .data$label)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$arm), width = 0.56, alpha = 0.88) +
    ggplot2::geom_text(ggplot2::aes(label = .data$display), hjust = -0.2, size = 3.2, colour = "#26343F") +
    ggplot2::scale_fill_manual(values = fill) +
    ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.22))) +
    ggplot2::labs(title = "Reported trial outcomes",
                  subtitle = paste(c(nct, timepoints, "ClinicalTrials.gov"), collapse = "  |  "),
                  x = "Participants (%)", y = NULL) +
    evidencePanelTheme() + ggplot2::theme(legend.position = "none",
                                          panel.grid.major.y = ggplot2::element_blank())
}
