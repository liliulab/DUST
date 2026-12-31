## DUST Analyzer and Explorer
##
## Analyzer: run dust() on a user-uploaded somatic mutation file.
## Explorer: browse the precomputed TCGA domain-selection results.

max_upload_mb <- suppressWarnings(as.numeric(Sys.getenv("DUST_MAX_UPLOAD_MB", unset = "200")))
if (!is.finite(max_upload_mb) || max_upload_mb <= 0) max_upload_mb <- 200
options(shiny.maxRequestSize = max_upload_mb * 1024^2)

required_packages <- c(
  "shiny", "DT", "dplyr", "readr", "stringr", "seqinr", "Biostrings",
  "pwalign", "later", "zip"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}

library(shiny)
library(DT)
library(dplyr)
library(readr)
library(stringr)
library(Biostrings)
library(pwalign)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ggplot2)

# utils::data(list=c(cdd.tax, cdtrack), package='DUST', envir = environment())
data_dir = '../data/'
if(!file.exists(file.path(data_dir, 'cdd.tax.rda'))) data_dir = 'data/'
load(file.path(data_dir, 'cdd.tax.rda'))
load(file.path(data_dir, 'cdtrack.rda'))

result_dir <- getOption("result_dir", default = "results")
result_dir <- path.expand(result_dir)
result_r_files <- c("bundled.RData", "sample.cnt.RData", "sel.all.RData")
for(f in result_r_files) {
	f_path = file.path(result_dir, f)
	if (!file.exists(f_path)) {
		stop("No Explorer results found at: ", f_path, "\nDownload the TCGA dataset or point DUST Explorer to an Analyzer-generated data folder.", call. = FALSE)
	} else {
		if(f != 'bundled.RData') load(f_path)
	}
}

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || is.na(x[1])) y else x
}

scalar_text <- function(x) {
  if (length(x) == 0 || is.na(x[1]) || !nzchar(as.character(x[1]))) "NA" else as.character(x[1])
}

ncbi_cdd_url <- function(x) {
  uid <- sub("^CDD:", "", scalar_text(x), ignore.case = TRUE)
  paste0("https://www.ncbi.nlm.nih.gov/Structure/cdd/cddsrv.cgi?uid=", URLencode(uid, reserved = TRUE))
}

ncbi_refseq_url <- function(x) {
  paste0("https://www.ncbi.nlm.nih.gov/protein/", URLencode(scalar_text(x), reserved = TRUE))
}

ncbi_gene_url <- function(symbol, gene_id = NULL) {
  id <- scalar_text(gene_id)
  if (!identical(id, "NA")) return(paste0("https://www.ncbi.nlm.nih.gov/gene/", URLencode(id, reserved = TRUE)))
  query <- paste0(scalar_text(symbol), "[Gene Name] AND Homo sapiens[Organism]")
  paste0("https://www.ncbi.nlm.nih.gov/gene/?term=", URLencode(query, reserved = TRUE))
}

html_link <- function(label, url) {
  value <- scalar_text(label)
  if (identical(value, "NA")) return(htmltools::htmlEscape(value))
  sprintf(
    paste0(
      '<a href="%s" target="_blank" rel="noopener noreferrer" ',
      'onclick="event.stopPropagation();">%s</a>'
    ),
    htmltools::htmlEscape(url, attribute = TRUE),
    htmltools::htmlEscape(value)
  )
}

left_align_dt_options <- function(options = list()) {
  existing_defs <- options$columnDefs
  if (is.null(existing_defs)) existing_defs <- list()
  options$columnDefs <- c(
    list(list(targets = "_all", className = "dt-left")),
    existing_defs
  )
  options
}

source(file.path("R", "analyzer-module.R"), local = FALSE)
source(file.path("R", "plot-script.R"), local = TRUE)

initialize_region_plot <- function(script_file, bundle_file, sel.all) {
  plot_env <- new.env(parent = globalenv())
  failed_setup <- function(message) {
    list(env = plot_env, domain_error = message, gene_error = message, alignment_error = message)
  }

  if (!file.exists(script_file)) {
    return(failed_setup(paste("Missing plotting script:", script_file)))
  }
  if (!file.exists(bundle_file)) {
    return(failed_setup(paste("Missing plotting data:", bundle_file)))
  }

  script_error <- tryCatch({
    sys.source(script_file, envir = plot_env)
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(script_error)) {
    return(failed_setup(paste("Could not load the plotting functions:", script_error)))
  }
  if (!exists("plot.one.region", envir = plot_env, inherits = FALSE)) {
    return(failed_setup("plot.one.region() was not found in the plotting script."))
  }

  loaded_objects <- tryCatch(
    load(bundle_file, envir = plot_env),
    error = function(e) e
  )
  if (inherits(loaded_objects, "error")) {
    return(failed_setup(paste("Could not load", bundle_file, ":", conditionMessage(loaded_objects))))
  }

  plot_env$sel.all <- sel.all

  alias_map <- c(
    "mut.filtered.list" = "mut.filtered",
    "mut.cdd.list" = "mut.cdd",
    "seq.gapped.list" = "seg.gapped.list"
  )
  for (target_name in names(alias_map)) {
    alias_name <- unname(alias_map[target_name])
    if (!exists(target_name, envir = plot_env, inherits = FALSE) &&
        exists(alias_name, envir = plot_env, inherits = FALSE)) {
      alias_value <- get(alias_name, envir = plot_env, inherits = FALSE)
      if (!target_name %in% c("mut.filtered.list", "mut.cdd.list") || !is.data.frame(alias_value)) {
        assign(target_name, alias_value, envir = plot_env)
      }
    }
  }

  domain_objects <- c(
    "mut.filtered.list", "mut.cdd.list", "uu", "sel.all",
    "seq.gapped.list", "cdd.region", "anno.length"
  )
  # gust.opt is optional because plot.one.gene() accepts gene.opt = NULL.
  gene_objects <- c("mut.agg.list.list")
  object_exists <- function(name) exists(name, envir = plot_env, inherits = FALSE)
  missing_domain <- domain_objects[!vapply(domain_objects, object_exists, logical(1))]
  missing_gene <- gene_objects[!vapply(gene_objects, object_exists, logical(1))]

  domain_error <- if (length(missing_domain)) {
    paste("Domain plotting data are missing objects:", paste(missing_domain, collapse = ", "))
  } else {
    NULL
  }
  gene_messages <- character(0)
  if (!exists("plot.one.gene", envir = plot_env, inherits = FALSE)) {
    gene_messages <- c(gene_messages, "plot.one.gene() was not found in the plotting script.")
  }
  if (length(missing_gene)) {
    gene_messages <- c(gene_messages, paste("Gene plotting data are missing objects:", paste(missing_gene, collapse = ", ")))
  }
  gene_error <- if (length(gene_messages)) paste(gene_messages, collapse = " ") else NULL

  alignment_error <- if (!exists("plot.alignment", envir = plot_env, inherits = FALSE)) {
    "plot.alignment() was not found in the plotting script."
  } else {
    NULL
  }

  list(env = plot_env, domain_error = domain_error, gene_error = gene_error, alignment_error = alignment_error)
}

# Load the plotting bundle on the first mutation plot request and reuse it
# across sessions handled by this R process.
plot_bundle_status <- reactiveVal("not_started")
region_plot_setup_state <- reactiveVal(NULL)

load_region_plot_data <- function() {
  if (!identical(isolate(plot_bundle_status()), "not_started")) return(invisible(NULL))
  plot_bundle_status("loading")

  setup <- tryCatch(
    initialize_region_plot(
      file.path("R", "plot-script.R"),
      file.path(result_dir, "bundled.RData"),
      sel.all
    ),
    error = function(e) {
      message <- paste("Could not initialize plotting data:", conditionMessage(e))
      list(
        env = new.env(parent = globalenv()),
        domain_error = message,
        gene_error = message,
        alignment_error = message
      )
    }
  )

  region_plot_setup_state(setup)
  plot_bundle_status("ready")
  invisible(NULL)
}

expected_columns <- c(
  "Cancer_Type", "CDD_XRef", "Cnt_Gene", "Cnt_Silent", "Cnt_Missense", "Cnt_Truncating",
  "Frac_Tumors", "Sel_Missense", "Sel_Truncating", "Sel_Both", "FPR_Missense",
  "FPR_Truncating", "FPR_Both", "CD_ID", "CD_Name", "Note", "Antiquity"
)

numeric_columns <- c(
  "Cnt_Gene", "Cnt_Silent", "Cnt_Missense", "Cnt_Truncating", "Frac_Tumors",
  "Sel_Missense", "Sel_Truncating", "Sel_Both", "FPR_Missense",
  "FPR_Truncating", "FPR_Both"
)

table_columns <- setdiff(expected_columns, c("Sel_Both", "FPR_Both"))

dust_display_labels <- function(columns) {
  labels <- c(Sel_Missense = "log(\u03C9)", Sel_Truncating = "log(\u03C6)")
  matched <- columns %in% names(labels)
  columns[matched] <- unname(labels[columns[matched]])
  columns
}

prepare_dust_results <- function(dat) {
  dat <- dat[, expected_columns, drop = FALSE]
  dat[numeric_columns] <- lapply(dat[numeric_columns], function(x) {
    if (is.factor(x)) x <- as.character(x)
    suppressWarnings(as.numeric(x))
  })
  dat
}

read_cdd_hierarchy_nodes <- function(path) {
  nodes <- readr::read_tsv(
    path,
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE,
    trim_ws = TRUE,
    show_col_types = FALSE
  )
  required <- c(
    "node_acc", "node_id", "node_cdd_xref", "is_superfamily",
    "direct_child_count", "member_family_count", "tcga_result_rows",
    "has_tcga_results"
  )
  missing <- setdiff(required, names(nodes))
  if (length(missing)) stop("Hierarchy node cache is missing: ", paste(missing, collapse = ", "))
  nodes <- as.data.frame(nodes[, required, drop = FALSE], stringsAsFactors = FALSE)
  numeric_fields <- c(
    "is_superfamily", "direct_child_count", "member_family_count",
    "tcga_result_rows", "has_tcga_results"
  )
  nodes[numeric_fields] <- lapply(nodes[numeric_fields], function(x) suppressWarnings(as.integer(x)))
  nodes
}

read_cdd_hierarchy_members <- function(path) {
  members <- readr::read_tsv(
    path,
    col_types = readr::cols(.default = readr::col_character()),
    progress = FALSE,
    trim_ws = TRUE,
    show_col_types = FALSE
  )
  required <- c("superfamily_acc", "family_cdd_xref")
  missing <- setdiff(required, names(members))
  if (length(missing)) stop("Hierarchy membership cache is missing: ", paste(missing, collapse = ", "))
  unique(as.data.frame(members[, required, drop = FALSE], stringsAsFactors = FALSE))
}

cdd_descendant_accessions <- function(root_acc, links, children_by_parent = NULL) {
  if (!nrow(links) || is.null(root_acc) || !nzchar(root_acc)) return(character(0))
  if (is.null(children_by_parent)) {
    children_by_parent <- split(links$family_acc, links$superfamily_acc)
  }
  visited <- character(0)
  pending <- as.character(root_acc)

  while (length(pending)) {
    current <- pending[[1]]
    pending <- pending[-1]
    if (current %in% visited) next
    visited <- c(visited, current)
    children <- unique(as.character(children_by_parent[[current]] %||% character(0)))
    pending <- c(pending, setdiff(children, visited))
  }

  visited
}

superfamily_family_xrefs <- function(superfamily_acc, links, children_by_parent = NULL) {
  descendants <- cdd_descendant_accessions(superfamily_acc, links, children_by_parent)
  accession_to_xref <- c(
    setNames(links$family_cdd_xref, links$family_acc),
    setNames(links$superfamily_cdd_xref, links$superfamily_acc)
  )
  unique(unname(accession_to_xref[descendants]))
}

Antiquity_for <- function(cdd_xref, taxonomy_data) {
  values <- taxonomy_data$Antiquity[taxonomy_data$CDD_XRef == cdd_xref]
  values <- unique(values[!is.na(values) & nzchar(values)])
  if (!length(values)) "Not available" else paste(values, collapse = "; ")
}

count_filter_max <- function(x) {
  value <- suppressWarnings(max(x, na.rm = TRUE))
  if (!is.finite(value)) 1 else max(1, ceiling(value))
}

dust_range_ids <- function(column) paste0(c("range_min_", "range_max_"), column)

dust_input_bounds <- function(input, column) {
  vapply(dust_range_ids(column), function(id) {
    value <- suppressWarnings(as.numeric(input[[id]]))
    if (length(value) == 1L && is.finite(value)) value else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
}

dust_range_enabled <- function(input, spec) {
  is.null(spec$toggle) || isTRUE(input[[spec$toggle]] %||% spec$enabled_by_default)
}

dust_filter_input_errors <- function(input) {
  errors <- character()
  for (column in names(dust_range_specs)) {
    spec <- dust_range_specs[[column]]
    if (!dust_range_enabled(input, spec)) next
    bounds <- dust_input_bounds(input, column)
    if (anyNA(bounds) || any(bounds < spec$limits[1L] | bounds > spec$limits[2L]) ||
        (spec$whole && any(bounds != floor(bounds)))) {
      errors <- c(errors, sprintf("%s: enter two %s between %s and %s.", dust_display_labels(column),
                                   if (spec$whole) "whole numbers" else "numbers",
                                   spec$limits[1L], spec$limits[2L]))
    } else if (bounds[1L] > bounds[2L]) {
      errors <- c(errors, paste0(dust_display_labels(column), ": Min must not exceed Max."))
    }
  }
  errors
}

dust_filter_settings <- function(input) {
  ranges <- lapply(names(dust_range_specs), function(column) {
    spec <- dust_range_specs[[column]]
    if (!dust_range_enabled(input, spec)) return(NULL)
    bounds <- dust_input_bounds(input, column)
    bounds[is.na(bounds)] <- spec$default[is.na(bounds)]
    if (is.null(spec$toggle) && all(bounds == spec$limits) && column != "Cnt_Silent") return(NULL)
    bounds
  })
  list(ranges = setNames(ranges, names(dust_range_specs)),
       mutation_group_operator = if (identical(input[["mutation_group_operator"]], "OR")) "OR" else "AND")
}

dust_filter_groups <- list(common = c("Cnt_Gene", "Cnt_Silent", "Frac_Tumors"),
                           missense = c("Sel_Missense", "FPR_Missense", "Cnt_Missense"),
                           truncating = c("Sel_Truncating", "FPR_Truncating", "Cnt_Truncating"))

dust_numeric_filter_mask <- function(dat, settings) {
  active <- lapply(dust_filter_groups, function(columns) {
    columns[!vapply(settings$ranges[columns], is.null, logical(1))]
  })
  passes <- function(columns) {
    Reduce(`&`, lapply(columns, function(column) {
      bounds <- settings$ranges[[column]]
      values <- dat[[column]]
      is.finite(values) & values >= bounds[1L] & values <= bounds[2L]
    }), init = rep(TRUE, nrow(dat)))
  }
  mutation_groups <- Filter(length, active[c("missense", "truncating")])
  mutation_pass <- if (length(mutation_groups)) {
    combine <- if (settings$mutation_group_operator == "OR") `|` else `&`
    Reduce(combine, lapply(mutation_groups, passes))
  } else rep(TRUE, nrow(dat))
  passes(active$common) & mutation_pass
}

dust_filter_expression <- function(settings) {
  describe <- function(columns) unlist(lapply(columns, function(column) {
    bounds <- settings$ranges[[column]]
    if (is.null(bounds)) return(NULL)
    value <- format(bounds, trim = TRUE, scientific = FALSE, digits = 15)
    paste0(dust_display_labels(column), " in [", value[1L], ", ", value[2L], "]")
  }), use.names = FALSE)
  mutations <- Filter(length, lapply(dust_filter_groups[c("missense", "truncating")], describe))
  mutation_term <- if (length(mutations)) {
    paste0("(", paste(vapply(mutations, function(terms) {
      paste0("(", paste(terms, collapse = " AND "), ")")
    }, character(1)), collapse = paste0(" ", settings$mutation_group_operator, " ")), ")")
  }
  terms <- c(describe(dust_filter_groups$common), mutation_term)
  if (length(terms)) paste(terms, collapse = " AND ") else "No numeric restrictions."
}

antiquity_levels <- c("Root", "Cellular organisms", "Eukaryota", "Metazoa", "Vertebrata", "Mammalia", "Primates")
results <- prepare_dust_results(sel.all)

antiquity_heatmap_rows <- function(dat, mode) {
  group <- if (identical(mode, "frequency")) {
    cut(dat$Frac_Tumors, breaks = c(0, .05, .1, .2, 1))
  } else if (identical(mode, "overall")) {
    factor(rep("Results", nrow(dat)), levels = "Results")
  } else {
    types <- trimws(as.character(dat$Cancer_Type))
    types[!nzchar(types)] <- NA_character_
    factor(types)
  }
  out <- data.frame(record_id = dat$record_id, Antiquity = trimws(as.character(dat$Antiquity)), Group = group)
  out$Antiquity = factor(out$Antiquity, levels=antiquity_levels)
  out[!is.na(out$Group), , drop = FALSE]
}

nodes <- cdtrack
nodes <- nodes[!duplicated(nodes$Acc), , drop = FALSE]
parent_index <- match(nodes$Parent, nodes$Acc)
has_parent <- !is.na(parent_index) & nzchar(nodes$Parent) & nodes$Parent != "N/A"
cdd_hierarchy_links <- data.frame(
	family_id = nodes$ShortName[has_parent],
	family_acc = nodes$Acc[has_parent],
	superfamily_id = nodes$ShortName[parent_index[has_parent]],
	superfamily_acc = nodes$Parent[has_parent],
	family_cdd_xref = paste0("CDD:", nodes$PssmId[has_parent]),
	superfamily_cdd_xref = paste0("CDD:", nodes$PssmId[parent_index[has_parent]]),
	stringsAsFactors = FALSE
)
cdd_hierarchy_links <- unique(cdd_hierarchy_links)
cdd_hierarchy_links[order(cdd_hierarchy_links$superfamily_id, cdd_hierarchy_links$family_id), , drop = FALSE]
cdd_hierarchy_children_by_parent <- lapply(
  split(cdd_hierarchy_links$family_acc, cdd_hierarchy_links$superfamily_acc),
  function(x) unique(as.character(x))
)
cdd_hierarchy_parents_by_child <- lapply(
  split(cdd_hierarchy_links$superfamily_acc, cdd_hierarchy_links$family_acc),
  function(x) unique(as.character(x))
)

hierarchy_node_cache_file <- file.path(result_dir, "cdd_hierarchy_nodes.tsv.gz")
hierarchy_member_cache_file <- file.path(result_dir, "cdd_hierarchy_members.tsv.gz")
hierarchy_cache_available <- file.exists(hierarchy_node_cache_file) && file.exists(hierarchy_member_cache_file)
if (hierarchy_cache_available) {
  hierarchy_node_summary <- tryCatch(
    read_cdd_hierarchy_nodes(hierarchy_node_cache_file),
    error = function(e) {
      warning("Could not read the hierarchy node cache: ", conditionMessage(e))
      data.frame()
    }
  )
  hierarchy_membership <- tryCatch(
    read_cdd_hierarchy_members(hierarchy_member_cache_file),
    error = function(e) {
      warning("Could not read the hierarchy membership cache: ", conditionMessage(e))
      data.frame()
    }
  )
  hierarchy_cache_available <- nrow(hierarchy_node_summary) > 0L &&
    nrow(hierarchy_membership) > 0L
} else {
  hierarchy_node_summary <- data.frame()
  hierarchy_membership <- data.frame()
}
hierarchy_members_by_superfamily <- if (hierarchy_cache_available) {
  lapply(
    split(hierarchy_membership$family_cdd_xref, hierarchy_membership$superfamily_acc),
    function(x) unique(as.character(x))
  )
} else {
  list()
}
hierarchy_node_id <- if (hierarchy_cache_available) {
  setNames(hierarchy_node_summary$node_id, hierarchy_node_summary$node_acc)
} else {
  all_hierarchy_nodes <- unique(c(
    cdd_hierarchy_links$family_acc,
    cdd_hierarchy_links$superfamily_acc
  ))
  node_ids <- setNames(all_hierarchy_nodes, all_hierarchy_nodes)
  node_ids[cdd_hierarchy_links$family_acc] <- cdd_hierarchy_links$family_id
  node_ids[cdd_hierarchy_links$superfamily_acc] <- cdd_hierarchy_links$superfamily_id
  node_ids
}
hierarchy_node_cdd_xref <- if (hierarchy_cache_available) {
  setNames(hierarchy_node_summary$node_cdd_xref, hierarchy_node_summary$node_acc)
} else {
  c(
    setNames(cdd_hierarchy_links$family_cdd_xref, cdd_hierarchy_links$family_acc),
    setNames(cdd_hierarchy_links$superfamily_cdd_xref, cdd_hierarchy_links$superfamily_acc)
  )
}
hierarchy_all_nodes <- names(hierarchy_node_id)
hierarchy_node_row_index <- if (hierarchy_cache_available) {
  setNames(seq_len(nrow(hierarchy_node_summary)), hierarchy_node_summary$node_acc)
} else {
  setNames(rep(NA_integer_, length(hierarchy_all_nodes)), hierarchy_all_nodes)
}
hierarchy_node_search_text <- setNames(
  tolower(paste(
    hierarchy_node_id[hierarchy_all_nodes],
    hierarchy_all_nodes,
    hierarchy_node_cdd_xref[hierarchy_all_nodes]
  )),
  hierarchy_all_nodes
)
hierarchy_result_xrefs <- function(node_acc) {
  xrefs <- hierarchy_members_by_superfamily[[node_acc]]
  if (is.null(xrefs)) {
    xrefs <- superfamily_family_xrefs(
      node_acc,
      cdd_hierarchy_links,
      cdd_hierarchy_children_by_parent
    )
  }
  own_xref <- hierarchy_node_cdd_xref[[node_acc]] %||% character(0)
  all_xrefs <- c(own_xref, xrefs)
  unique(all_xrefs[!is.na(all_xrefs) & nzchar(all_xrefs)])
}
results$record_id <- seq_len(nrow(results))
cdd_domain_choices <- sort(unique(as.character(na.omit(results$CD_Name))))
cdd_domain_choices <- cdd_domain_choices[nzchar(trimws(cdd_domain_choices))]
dust_range_specs <- setNames(lapply(numeric_columns, function(column) {
  whole <- startsWith(column, "Cnt_")
  toggle <- if (grepl("^(Sel|FPR)_", column) || column %in% c("Cnt_Missense", "Cnt_Truncating")) {
    paste0("apply_", tolower(column))
  } else NULL
  limits <- if (whole) c(0, count_filter_max(results[[column]])) else
    if (startsWith(column, "Sel_")) c(-5, 5) else c(0, 1)
  default <- if (startsWith(column, "Sel_")) c(0, 5) else
    if (startsWith(column, "FPR_")) c(0, 0.05) else limits
  list(limits = limits, default = default, whole = whole, toggle = toggle,
       enabled_by_default = FALSE)
}), numeric_columns)

dust_range_ui <- function(column) {
  spec <- dust_range_specs[[column]]
  ids <- dust_range_ids(column)
  label <- dust_display_labels(column)
  headings <- c(Sel_Missense = "Selection coefficient",
                Sel_Truncating = "Selection coefficient",
                Cnt_Missense = "# of missense mutations",
                Cnt_Truncating = "# of truncating mutations",
                Cnt_Gene = "# of genes affected",
                Cnt_Silent = "# of silent mutations",
                Frac_Tumors = "% of tumor affected.")
  heading_label <- if (column %in% names(headings)) headings[[column]] else label
  inline_label <- if (column %in% c("FPR_Missense", "FPR_Truncating")) "FPR" else label
  limits <- format(spec$limits, trim = TRUE, scientific = FALSE)
  heading <- tagList(strong(heading_label),
                     span(class = "dust-range-limits",
                          paste0(" [", limits[1L], ", ", limits[2L], "]")))
  endpoint <- function(i, direction) {
    field <- numericInput(ids[i], label = NULL, value = spec$default[i],
                          min = spec$limits[1L], max = spec$limits[2L],
                          step = if (spec$whole) 1 else "any")
    htmltools::tagQuery(field)$find("input")$addAttrs(
      `aria-label` = paste(direction, if (column %in% c("Sel_Missense", "Sel_Truncating")) label else heading_label)
    )$allTags()
  }
  fields <- div(class = "dust-range-fields",
                endpoint(1L, "Minimum"),
                span(class = "dust-range-inequality", `aria-hidden` = "true",
                     "\u2A7D", tags$wbr(), paste0(" ", inline_label, " "), tags$wbr(), "\u2A7D"),
                endpoint(2L, "Maximum"))
  if (is.null(spec$toggle)) return(div(class = "dust-range-filter", div(heading), fields))
  div(class = "dust-range-filter", checkboxInput(spec$toggle, heading, value = spec$enabled_by_default),
      conditionalPanel(paste0("input.", spec$toggle), fields))
}

dust_loading_status <- function(message) {
  div(class = "dust-loading-status", role = "status",
      span(class = "dust-loading-wheel", `aria-hidden` = "true"),
      span(message))
}

dust_loading_output <- function(output_tag, message) {
  div(class = "dust-loading-output", output_tag, dust_loading_status(message))
}

explorer_ui <- tagList(
  tags$head(
	tags$script(id = "dust-enter-search", HTML("
	(function () {
	  document.addEventListener('keydown', function (event) {
		if (event.key !== 'Enter' || event.defaultPrevented || event.isComposing ||
			event.keyCode === 229 || event.repeat || event.altKey || event.ctrlKey ||
			event.metaKey || event.shiftKey) return;

		var field = event.target;
		if (!field.matches || !field.matches(
			'#explorer_filter_menu input#search, #explorer_filter_menu .dust-range-fields input[type=number]'
		)) return;

		var search = document.getElementById('apply_explorer_search');
		if (!search || search.disabled) return;

		event.preventDefault();
		// Send the latest field value before firing the Shiny action button.
		field.dispatchEvent(new Event('change', { bubbles: true }));
		search.click();
	  });
	})();
    ")),
    tags$script(id = "dust-numeric-validation", HTML("
(function (root, factory) {
  var api = factory();
  if (typeof module === \"object\" && module.exports) module.exports = api;
  if (root && root.document) api.install(root);
})(typeof window === \"undefined\" ? null : window, function () {
  \"use strict\";
  var selector = \"#explorer_filter_menu .dust-numeric-filters input[type=number]\";
  function ruleFor(el) {
    function bound(name, fallback) {
      var raw = el.getAttribute(name);
      return raw === null || raw.trim() === \"\" ? fallback : Number(raw);
    }
    return { min: bound(\"min\", -Infinity), max: bound(\"max\", Infinity),
      whole: el.getAttribute(\"step\") === \"1\" };
  }
  function validValue(value, rule) {
    return typeof value === \"number\" && Number.isFinite(value) &&
      value >= rule.min && value <= rule.max && (!rule.whole || Number.isInteger(value));
  }
  function install(root) {
    var doc = root.document, $ = root.jQuery;
    if (!$ || doc.__dustNumericGuard) return;
    doc.__dustNumericGuard = true;
    var states = new WeakMap();
    function fieldFor(event) {
      var el = event.el || event.target || doc.getElementById(event.name || \"\");
      if (!el || !el.matches || !el.matches(selector)) el = doc.getElementById(event.name || \"\");
      return el && el.matches && el.matches(selector) ? el : null;
    }
    function nativeValue(el) {
      return el.value.trim() === \"\" || (el.validity && el.validity.badInput) ? NaN : Number(el.value);
    }
    function fallback(el) {
      var rule = ruleFor(el), value = Number(el.defaultValue);
      if (el.defaultValue.trim() !== \"\" && validValue(value, rule)) return value;
      value = nativeValue(el);
      if (validValue(value, rule)) return value;
      return rule.whole ? Math.ceil(rule.min) : rule.min;
    }
    function stateFor(el) {
      if (states.has(el)) return states.get(el);
      var note = doc.createElement(\"div\"), id = el.id + \"-dust-validation\";
      note.id = id; note.className = \"dust-numeric-feedback\"; note.hidden = true;
      note.setAttribute(\"role\", \"status\"); note.setAttribute(\"aria-live\", \"polite\");
      note.style.cssText = \"font-size:12px;color:#a94442;margin-top:4px;\";
      el.insertAdjacentElement(\"afterend\", note);
      var describedBy = (el.getAttribute(\"aria-describedby\") || \"\").split(/\\s+/).filter(Boolean);
      if (describedBy.indexOf(id) < 0) describedBy.push(id);
      el.setAttribute(\"aria-describedby\", describedBy.join(\" \")); el.required = true;
      var state = { last: fallback(el), note: note, restored: false };
      states.set(el, state); return state;
    }
    function message(el) {
      var rule = ruleFor(el);
      return \"Enter \" + (rule.whole ? \"a whole number\" : \"a number\") +
        \" from \" + rule.min + \" to \" + rule.max + \".\";
    }
    function feedback(el, text, invalid) {
      var state = stateFor(el);
      state.note.textContent = text; state.note.hidden = !text;
      el.setAttribute(\"aria-invalid\", invalid ? \"true\" : \"false\");
      el.setCustomValidity(invalid ? text : \"\");
    }
    function commit(el, notify) {
      var state = stateFor(el), value = nativeValue(el), rule = ruleFor(el);
      if (validValue(value, rule)) {
        state.last = value;
        if (!state.restored) feedback(el, \"\", false);
        return;
      }
      if (!validValue(state.last, rule)) state.last = fallback(el);
      el.value = String(state.last); state.restored = true;
      feedback(el, message(el) + \" The previous valid value was restored.\", false);
      if (notify) $(el).trigger(\"change\");
    }
    $(doc).on(\"shiny:inputchanged.dustNumeric\", function (event) {
      var el = fieldFor(event);
      if (!el) return;
      var state = stateFor(el);
      // Inspect the emitted value: debounced events may differ from current text.
      if (!validValue(event.value, ruleFor(el))) {
        event.preventDefault();
        if (!validValue(nativeValue(el), ruleFor(el))) feedback(el, message(el), true);
        return;
      }
      var current = nativeValue(el);
      // A delayed snapshot must not replace a newer native/committed value.
      // Server updates set the DOM first, so matching values still synchronize.
      if (validValue(current, ruleFor(el)) && current === event.value) state.last = current;
      if (!state.restored && validValue(current, ruleFor(el))) feedback(el, \"\", false);
    });
    $(doc).on(\"shiny:updateinput.dustNumeric\", function (event) {
      var el = fieldFor(event);
      if (el) { stateFor(el).restored = false; feedback(el, \"\", false); }
    });
    doc.addEventListener(\"input\", function (event) {
      var el = fieldFor(event);
      if (!el) return;
      var state = stateFor(el), value = nativeValue(el);
      state.restored = false;
      if (validValue(value, ruleFor(el))) { state.last = value; feedback(el, \"\", false); }
      else feedback(el, message(el), true);
    }, true);
    doc.addEventListener(\"change\", function (event) {
      var el = fieldFor(event); if (el) commit(el, false);
    }, true);
    doc.addEventListener(\"blur\", function (event) {
      var el = fieldFor(event); if (el) commit(el, true);
    }, true);
    function initialize() { Array.prototype.forEach.call(doc.querySelectorAll(selector), stateFor); }
    if (doc.readyState === \"loading\") doc.addEventListener(\"DOMContentLoaded\", initialize, { once: true });
    else initialize();
  }
  return { validValue: validValue, ruleFor: ruleFor, install: install };
});
    ")),
    tags$title("DUST Analyzer and Explorer"),
    tags$link(rel = "icon", type = "image/png", href = "dust-icon.png"),
    tags$style(HTML("
      .dust-loading-output { position: relative; }
      .dust-loading-status { display: flex; align-items: center; gap: 9px;
        padding: 10px 12px; color: #173b57; background: #f5f7fb; border-radius: 6px; }
      .dust-loading-output > .dust-loading-status { display: none; position: absolute;
        top: 0; left: 0; z-index: 2; pointer-events: none; }
      .dust-loading-output > .recalculating + .dust-loading-status { display: flex; }
	  .dust-results-loading > .dust-loading-status { display: none;  position: static; margin-bottom: 8px; }
	  .dust-results-loading:has(> #results_table.recalculating) > .dust-loading-status { display: flex; }
      .dust-loading-wheel { width: 16px; height: 16px; flex: 0 0 16px;
        border: 2px solid #ccdbe9; border-top-color: #326a94; border-radius: 50%;
        animation: dust-loading-spin 0.8s linear infinite; }
      @keyframes dust-loading-spin { to { transform: rotate(360deg); } }
      @media (prefers-reduced-motion: reduce) { .dust-loading-wheel { animation: none; } }
    ")),
    tags$style(HTML("\
      body { background:#f5f7fb; color:#24344d; font-family: Inter, -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; }\
      .app-title { margin:28px 0 4px; color:#173b57; font-weight:700; }\
      .app-subtitle { margin-bottom:24px; color:#60738b; }\
      .metric-card, .section-card { background:white; border:1px solid #e4e9f1; border-radius:12px; box-shadow:0 2px 8px rgba(27,55,87,.05); }\
      .metric-card { padding:8px 16px; min-height:80px; }\
      .metric-card h4 { color:#718199; font-size:12px; letter-spacing:.08em; text-transform:uppercase; margin:0 0 8px; }\
      .metric-card h2 { margin:0; color:#173b57; font-weight:700; }\
      .section-card { padding:8px; margin-bottom:8px; }\
      .section-card h3 { margin-top:0; color:#173b57; }\
      .help-text { color:#718199; font-size:12px; }\
      #explorer_filter_menu { padding:12px 10px; }\
      #explorer_filter_menu h3 { margin-top:0; font-size:18px; }\
      #explorer_filter_menu .shiny-input-container { width:100%; min-width:0; }\
      #explorer_filter_menu label { overflow-wrap:anywhere; margin-bottom:1px; }\
      #explorer_filter_menu input[type=number] { -moz-appearance:textfield; appearance:textfield; }\
      #explorer_filter_menu input[type=number]::-webkit-inner-spin-button,\
      #explorer_filter_menu input[type=number]::-webkit-outer-spin-button { -webkit-appearance:none; margin:0; }\
      .dust-numeric-filters { padding:0; margin-bottom:18px; }\
      .dust-numeric-filters h4 { margin:0 0 12px; color:#173b57; }\
      .dust-common-filters { display:grid; grid-template-columns:minmax(0,1fr); gap:0; margin-bottom:6px; }\
      .dust-common-filters h5 { margin:0 0 8px; font-weight:600; }\
      .dust-filter-divider { border:0; border-top:3px solid #337ab7; }\
      .dust-mutation-filters { display:grid; grid-template-columns:minmax(0,1fr); gap:4px; align-items:stretch; }\
      .dust-filter-group { min-width:0; padding:4px 10px 8px; border:1px solid #a6bfd3; border-radius:8px; background:#fbfdff; }\
      .dust-filter-group legend { width:auto; max-width:100%; margin:0; padding:0 6px; border:0; color:#173b57; font-size:15px; font-weight:600; overflow-wrap:anywhere; }\
      .dust-numeric-filters .shiny-input-container { width:100%; min-width:0; }\
      .dust-numeric-filters .form-group { margin-bottom:12px; }\
      .dust-numeric-filters label { overflow-wrap:anywhere; font-size:13px; }\
      .dust-range-limits { font-weight:400; }\
	  .dust-range-fields { display:grid; grid-template-columns:minmax(0, 1fr) max-content minmax(0, 1fr); align-items:start; gap:2px; margin:0px 0 8px; }\
      #explorer_filter_menu .dust-range-fields > .shiny-input-container { width:45px; }\
      #explorer_filter_menu .dust-range-fields > .shiny-input-container:first-child { justify-self:end; }\
	  #explorer_filter_menu .dust-range-filter .checkbox { margin-bottom:0; }\
      .dust-range-inequality { align-self:start; padding-top:5px; text-align:center; font-size:14px; line-height:1.2; overflow-wrap:anywhere; }\
	  .dust-numeric-filters .dust-range-fields .form-group { margin-bottom:0; }\
	  .dust-numeric-filters .dust-range-filter > .form-group { margin-bottom:0px; }\
      .dust-range-fields input.form-control { padding:4px 3px; height:28px; font-size:12px; }\
      .dust-filter-operator { align-self:center; justify-self:center; width:100px; text-align:center; }\
      .dust-numeric-filters .dust-filter-operator .form-group { margin:0; }\
      .dust-filter-operator label { display:none; }\
      .dust-filter-operator select { padding-left:8px; padding-right:4px; font-weight:600; }\
      .dust-filter-help { margin:12px 0 0; }\
      .dust-filter-summary { margin-top:10px; overflow-wrap:anywhere; }\
      .dust-filter-summary p { margin-bottom:0; }\
      .dust-filter-errors { margin-top:10px; padding:10px 12px; border-left:3px solid #a94442; background:#fff4f3; color:#a94442; font-size:13px; }\
      .dust-filter-errors ul { margin:6px 0 0; padding-left:20px; }\
      #explorer_filter_menu input[aria-invalid='true'] { border-color:#a94442; }\
      .dust-numeric-feedback { margin:5px 0 0; color:#a94442; font-size:12px; overflow-wrap:anywhere; }\
      .nav-tabs > li > a, .navbar-nav > li > a { font-size:16px; font-weight:600; }\
      .navbar-brand { font-size:20px; font-weight:700; }\
      .navbar { margin-bottom:0; border-radius:0; }\
      .landing-page { min-height:calc(100vh - 52px); display:flex; align-items:center; justify-content:center; padding:36px 18px; }\
      .landing-content { width:100%; max-width:960px; text-align:center; }\
      .landing-icon { width:360px; object-fit:contain; display:block; margin:0 auto 14px; }\
      .landing-title { color:#173b57; font-size:46px; font-weight:700; margin:0 0 10px; }\
      .landing-subtitle { color:#60738b; font-size:18px; margin-bottom:36px; }\
      .landing-actions { display:flex; flex-wrap:wrap; justify-content:center; gap:28px; }\
      .landing-button { width:460px; max-width:100%; min-height:100px; border:0; border-radius:16px; color:white; display:flex; flex-direction:column; align-items:center; justify-content:center; white-space:normal; box-shadow:0 8px 22px rgba(27,55,87,.18); transition:transform .15s ease, box-shadow .15s ease; }\
      .landing-button:hover, .landing-button:focus { color:black; transform:translateY(-2px); box-shadow:0 12px 28px rgba(27,55,87,.24); }\
      .landing-button-title { display:block; font-size:27px; line-height:1.2; font-weight:700; }\
      .landing-button-subtitle { display:block; margin-top:10px; font-size:26px; line-height:1.3; font-weight:400; opacity:.92; }\
      .landing-analyzer { background:#1e7691; }\
      .landing-explorer { background:#297b64; }\
      .analyzer-page { padding-top:8px; }\
      .analyzer-controls .form-group { margin-bottom:15px; }\
      .analyzer-line-limit { margin:14px 0; }\
      .analyzer-summary { margin-bottom:18px; }\
      .about-analyzer { font-size:16px; line-height:1.65; margin-top:18px; }\
      .about-analyzer h3 { margin-top:24px; }\
      .about-analyzer h3:first-child { margin-top:0; }\
      .required-columns { max-height:180px; overflow:auto; white-space:pre-wrap; word-break:break-word; }\
      .details-heading { display:inline; font-size:18px; }\
      html body table.dataTable thead tr > th, html body table.dataTable thead tr > td { white-space:normal; line-height:1.1; text-align:left !important; vertical-align:bottom; }\
      html body table.dataTable tbody tr > th, html body table.dataTable tbody tr > td { text-align:left !important; }\
	  #results_table .dt-processing > div:last-child > div,
	  #results_table .dataTables_processing > div:last-child > div { background-color: #4682B4 !important;  top: 80px !important;  margin-top: 0 !important; }
      #results_table table.dataTable th, #results_table table.dataTable td, #region_result_table table.dataTable th, #region_result_table table.dataTable td { text-align:left !important; }\
      #results_table .dt-left, #region_result_table .dt-left { text-align:left !important; }\
      #results_table .dt-column-header, #region_result_table .dt-column-header { justify-content:flex-start !important; text-align:left !important; }\
      table.dataTable thead th .dt-column-header, table.dataTable thead td .dt-column-header { justify-content:flex-start !important; }\
      table.dataTable thead th .dt-column-title, table.dataTable thead td .dt-column-title { width:100%; text-align:left !important; }\
      .dataTables_wrapper table.dataTable, .dt-container table.dataTable { margin-left:0 !important; margin-right:auto !important; }\
      #results_table, #region_result_table, #results_table .dataTables_wrapper, #region_result_table .dataTables_wrapper, #results_table .dt-container, #region_result_table .dt-container { text-align:left !important; }\
      .dataTables_wrapper .dataTables_scrollHeadInner, .dt-container .dt-scroll-headInner { margin-left:0 !important; margin-right:auto !important; }\
      .dataTables_wrapper .dataTables_scrollHeadInner table.dataTable, .dataTables_wrapper .dataTables_scrollBody table.dataTable, .dt-container .dt-scroll-headInner table.dataTable, .dt-container .dt-scroll-body table.dataTable { margin-left:0 !important; margin-right:auto !important; }\
      .note-preview-cell { max-width:360px; white-space:normal; line-height:1.25; }\
      .note-preview-text { display:inline; }\
      .note-more { color:#60738b; cursor:help; display:inline-block; font-weight:700; padding-left:2px; }\
      .tooltip-inner { max-width:260px; text-align:left; white-space:normal; }\
      .table-control-row { margin:10px 0 14px; max-width:180px; }\
      .mutation-legend { display:flex; flex-wrap:wrap; gap:12px 24px; margin:8px 0 18px; color:#4f6075; font-size:13px; }\
      .mutation-legend-item { display:flex; align-items:center; gap:7px; }\
      .mutation-marker { position:relative; display:inline-block; width:18px; height:28px; flex:0 0 18px; }\
      .mutation-marker::after { content:''; position:absolute; left:8px; top:8px; bottom:0; border-left:2px solid currentColor; }\
      .mutation-marker-top { position:absolute; top:-7px; left:1px; z-index:1; font-size:19px; line-height:20px; font-weight:700; }\
      .marker-missense { color:#0000ff; }\
      .marker-missense .mutation-marker-top { left:2px; font-size:17px; }\
      .marker-silent { color:#008000; }\
      .marker-truncating { color:#ff0000; }\
      .alignment-plot-scroll { overflow:auto; max-height:1200px; text-align:left; background:#fff; }\
      .alignment-plot-canvas { min-width:1100px; text-align:left; color:#000; }\
      .alignment-plot-canvas .shiny-plot-output { margin:0 !important; text-align:left; }\
      .alignment-plot-canvas .shiny-plot-output img { display:block; margin:0 auto 0 0 !important; }\
      .worker-availability-notice { margin:0 0 18px; color:#4f6075; }\
      .superfamily-filter-status { display:flex; flex-wrap:wrap; align-items:center; gap:10px; margin:8px 0 14px; padding:10px 12px; background:#eef6f3; border-left:4px solid #297b64; }\
      .hierarchy-controls { display:flex; flex-wrap:wrap; gap:8px; margin:12px 0 16px; }\
      .cdd-hierarchy-tree ul { list-style:none; margin:0; padding-left:24px; }\
      .cdd-hierarchy-tree > ul { padding-left:0; }\
      .cdd-hierarchy-tree li { position:relative; margin:4px 0; padding-left:16px; }\
      .cdd-hierarchy-tree li::before { content:''; position:absolute; left:-8px; top:12px; width:18px; border-top:1px solid #bcc8d6; }\
      .cdd-hierarchy-tree li::after { content:''; position:absolute; left:-8px; top:-7px; bottom:-7px; border-left:1px solid #bcc8d6; }\
      .cdd-hierarchy-tree li:last-child::after { bottom:auto; height:20px; }\
      .cdd-hierarchy-tree > ul > li::before, .cdd-hierarchy-tree > ul > li::after { display:none; }\
      .hierarchy-node-row { display:flex; flex-wrap:wrap; align-items:center; gap:4px; min-height:25px; }\
      .hierarchy-toggle { width:22px; height:22px; padding:0; border:1px solid #bcc8d6; border-radius:4px; background:#fff; color:#173b57; font-weight:700; line-height:18px; }\
      .hierarchy-toggle:hover, .hierarchy-toggle:focus { background:#eef3f7; }\
      .hierarchy-toggle-spacer { display:inline-block; width:22px; }\
      .hierarchy-node-label { color:#173b57; }\
      .hierarchy-search-match { background:#fff0a8; color:inherit; padding:0 1px; border-radius:2px; }\
      .hierarchy-leaf { color:#24344d; }\
      .hierarchy-cycle { color:#a94442; font-style:italic; }\
      .hierarchy-count { color:#718199; font-weight:400; margin-left:6px; }\
      .hierarchy-result-link { color:#1e7691; text-decoration:underline; cursor:pointer; }\
      .hierarchy-result-link:hover, .hierarchy-result-link:focus { color:#14566b; }\
      .dataTables_wrapper .dataTables_filter input { border:1px solid #ccd5e2; border-radius:6px; padding:4px 8px; }\
      .btn-primary { background:#1e7691; border-color:#1e7691; }\
      .btn-success { background:#297b64; border-color:#297b64; }\
    "))
  ),
  div(class = "container-fluid",
    h1(class = "app-title", "DUST Explorer"),
    p(class = "app-subtitle", "Domains Under Selection in Tumors · TCGA analysis results"),
    p(
      class = "worker-availability-notice",
      strong("Availability notice: "),
      "If DUST Analyzer is running on the same server worker, DUST Explorer may ",
      "temporarily stop responding. Please wait for the analysis to finish and try again."
    ),
    sidebarLayout(
      sidebarPanel(
        width = 2,
        id = "explorer_filter_menu",
        textInput("search", "Search CDD, domain name, or note", placeholder = "e.g., CDD:133338, Ras, zinc"),
        selectizeInput(
          "cancer_type",
          "Cancer type",
          choices = c("All cancer types" = "__all__", sort(unique(na.omit(results$Cancer_Type)))),
          selected = "__all__",
          multiple = TRUE,
          options = list(plugins = list("remove_button"), placeholder = "Choose cancer type")
        ),
        selectizeInput(
          "cdd_name", "CDD domain name", choices = NULL, multiple = TRUE,
          options = list(
            placeholder = "Type to find a domain name",
            maxItems = 1, maxOptions = 50, preload = FALSE,
            plugins = list("remove_button")
          )
        ),
        selectInput(
          "antiquity_filter", "Antiquity",
          choices = c("All antiquity groups" = "__all__", antiquity_levels),
          selected = "__all__", selectize = FALSE
        ),
        div(class = "dust-numeric-filters",
          div(class = "dust-mutation-filters",
            tags$fieldset(class = "dust-filter-group", id = "missense_filters",
              tags$legend("Missense mutations"),
              lapply(dust_filter_groups$missense, dust_range_ui)
            ),
            div(class = "dust-filter-operator",
              htmltools::tagQuery(selectInput(
                "mutation_group_operator", label = "",
                choices = c("AND" = "AND", "OR" = "OR"), selected = "AND",
                width = "100%", selectize = FALSE
              ))$find("select")$addAttrs(
                `aria-label` = "Combine missense and truncating filters"
              )$allTags()
            ),
            tags$fieldset(class = "dust-filter-group", id = "truncating_filters",
              tags$legend("Truncating mutations"),
              lapply(dust_filter_groups$truncating, dust_range_ui)
            )
          ),
          tags$hr(class = "dust-filter-divider"),
          div(class = "dust-common-filters", id = "common_numeric_filters",
            lapply(dust_filter_groups$common, dust_range_ui)
          )
        ),
        actionButton("apply_explorer_search", "Search", class = "btn-primary"),
        actionButton("reset", "Reset filters", class = "btn-default"),
        br(),
		p(class = "help-text dust-filter-help",
		"Range endpoints are inclusive. The filters below the mutation groups always use AND. ",
		"Enabled filters within each group use AND; unrestricted groups are ignored."),
        uiOutput("numeric_filter_summary"),
		br()
     ),
      mainPanel(
        width = 10,
        tabsetPanel(
          id = "main_tabs",
          tabPanel(
            "Results table", value = "results_table_tab", br(), uiOutput("summary_cards"), br(),
            fluidRow(
              column(6, div(class = "section-card",
                h4("Domains by cancer type"),
                dust_loading_output(plotOutput("domains_by_cancer", height = "400"),
                                    "Drawing domains by cancer type…")
              )),
              column(6, div(class = "section-card",
                h4("Upset plot (top 20 domains with the largest overlaps across cancer types)"),
                dust_loading_output(plotOutput("domain_upset", height = "400"),
                                    "Drawing UpSet plot…")
              ))
            ),
            div(class = "section-card", h4("DUST results"),
              uiOutput("superfamily_filter_status"),
              uiOutput("antiquity_cell_status"),
              p(
                class = "help-text",
                "Select a row to open its mutation distribution plot."
              ),
              div(class = "dust-results-loading", dust_loading_status(""), DTOutput("results_table")),
              div(class = "table-control-row",
                selectInput("page_length", "Rows per page", choices = c(10, 20, 50, 100), selected = 10, width = "160px")
              ),
              downloadButton("download_visible", "Download displayed columns", class = "btn-success"),
              downloadButton("download_all", "Download all columns", class = "btn-default")
            )
          ),
          tabPanel(
            "Mutation distribution plot", value = "mutation_distribution_plot_tab", br(),
            div(class = "section-card", h3("Distribution of mutations."),
              uiOutput("selection_plot_message"),
              div(class = "mutation-legend",
                div(class = "mutation-legend-item",
                  span(class = "mutation-marker marker-missense", span(class = "mutation-marker-top", "●")),
                  span("Missense mutations")
                ),
                div(class = "mutation-legend-item",
                  span(class = "mutation-marker marker-silent", span(class = "mutation-marker-top", "+")),
                  span("Silent mutations (synonymous & inframe indels)")
                ),
                div(class = "mutation-legend-item",
                  span(class = "mutation-marker marker-truncating", span(class = "mutation-marker-top", "×")),
                  span("Truncating mutations (nonsense & frameshifting indels)")
                )
              ),
              h4("Domain-level distribution"),
              dust_loading_output(plotOutput("selection_plot", height = "520px"),
                                  "Preparing mutation distribution…"),
              tags$hr(),
              h4("Gene-level distributions"),
              p(class = "help-text", "The shaded area represents the selected protein domain."),
              dust_loading_output(uiOutput("gene_plot_ui"), "Preparing gene-level distributions…")
            )
          ),
          tabPanel(
            "Domain detail", br(),
            dust_loading_output(uiOutput("domain_header"), "Loading domain details…"),
            div(class = "section-card", h3("Domain-level summary"),
                dust_loading_output(DTOutput("domain_table"), "Loading domain summary…")),
            div(class = "section-card", h3("Domain alignment"), uiOutput("alignment_plot_message"),
                dust_loading_output(uiOutput("alignment_plot_ui"), "Preparing domain alignment…")),
            div(class = "section-card", h3("Gene and RefSeq summary"),
                dust_loading_output(DTOutput("region_result_table"), "Loading gene and RefSeq summary…"))
          ),
          tabPanel(
            "CDD Hierarchy", value = "cdd_hierarchy_tab", br(),
            div(
              class = "section-card",
              h3("CDD model hierarchy"),
              p("Expand a branch to follow parent-child relationships among CDD models. Select a TCGA result-row count to filter the Results table to the selected model and all of its descendants."),
              textInput("hierarchy_search", "Search CDD hierarchy", placeholder = "e.g., cd06943, RXR_like, 133338"),
              checkboxInput("hierarchy_results_only", "Show only hierarchy branches containing TCGA results", value = TRUE),
              div(
                class = "hierarchy-controls",
                actionButton("hierarchy_expand_all", "Expand all", class = "btn btn-default btn-sm"),
                actionButton("hierarchy_collapse_all", "Collapse all", class = "btn btn-default btn-sm")
              ),
              dust_loading_output(uiOutput("cdd_hierarchy_tree"), "Loading CDD hierarchy…")
            )
          ),
          tabPanel(
            "Evolutionary Antiquity", value = "evolutionary_antiquity_tab", br(),
            div(class = "section-card", h3("Overall taxonomy distribution"), style = "width: 70%;",
                p(class = "help-text", "Each cell shows its count and percentage of all records matching the applied search and hierarchy filters. Click a nonzero cell to open its records in the Results table."),
                dust_loading_output(plotOutput("antiquity_overall_heatmap", height = "185px",
                                               click = clickOpts("antiquity_overall_click", clip = TRUE)),
                                    "Drawing overall taxonomy heatmap…")),
            div(class = "section-card", style = "width: 70%;",
                h3("Taxonomy groups by mutation frequency"),
                p("The heatmaps use the applied search and hierarchy filters, not the current table page or a previous heatmap selection. CDD taxonomy is a proxy for evolutionary antiquity."),
                p(class = "help-text", "Each cell shows the count and its percentage of the row total. Click a nonzero cell to open its records in the Results table."),
                dust_loading_output(plotOutput("antiquity_frequency_heatmap", height = "340px",
                                               click = clickOpts("antiquity_frequency_click", clip = TRUE)),
                                    "Drawing taxonomy-by-frequency heatmap…")),
            div(class = "section-card", style = "width: 70%;",
                h3("Taxonomy groups by cancer type"),
                p(class = "help-text", "Each cell shows the count and its percentage of the row total. Click a nonzero cell to open its records in the Results table."),
                dust_loading_output(plotOutput("antiquity_type_heatmap", height = "auto",
                                               click = clickOpts("antiquity_type_click", clip = TRUE)),
                                    "Drawing taxonomy-by-cancer-type heatmap…"))
          ),
          tabPanel(
            "Download", value = "download_tab", br(),
            div(class = "section-card",
              h3("Download DUST TCGA results"),
              p("Download the complete TCGA domain-selection results with all columns."),
              downloadButton("download_tcga_file", "Download dust_tcga_sel_all.txt", class = "btn-success")
            )
          ),
          tabPanel(
            "About DUST Explorer", br(),
            div(class = "section-card", h3("About DUST"),
              p("Tumor evolution is shaped by selective pressures that favor similar functional outcomes across genetically distinct cancers. Domains Under Selection in Tumors (DUST) is a computational method for identifying protein domains under positive selection in cancer. Unlike residue-centric or gene-centric approaches, DUST analyzes protein domains—conserved structural and functional units—to detect convergent positive selection acting on shared molecular functions. By aggregating mutation signals across genes that contain the same domain, DUST increases statistical power while reducing noise from mutations occurring in functionally unrelated regions of individual genes. The method quantifies somatic selection at the protein-domain level while accounting for sequence context and variation in background mutation rates. DUST is implemented in R and is available for download from its GitHub repository."),
              p(a("DUST manuscript", href = "https://pubmed.ncbi.nlm.nih.gov/42282841/", target = "_blank"))
            ), 
			div(class = "section-card", h3("Precomputed TCGA results"),
				p("DUST Explorer provides precomputed analysis results of >9,500 primary tumor exomes from The Cancer Genome Atlas (TCGA) project. Genomic coordinates, protein coordinates, and concensus sequences of protein domains are based on the human reference genome hg38, NCBI RefSeq database, and NCBI Conserved Domain Database (CDD) annotations. Protein domains with more than 5 protein-altering mutations, estimated selection coefficient >1, and estimated false positive rate (FPR) <0.1, are displayed."),
				p("The searchable Results table contains the following columns:"),
				tags$ul(
				  tags$li(strong("Cancer Type: "), "four-letter TCGA code."), 
				  tags$li(strong("CDD XRef: "), "NCBI CDD Cross-reference ID."), 
				  tags$li(strong("Cnt Gene: "), "number of genes harboring mutations in this domains."),
				  tags$li(strong("Cnt Silent: "), "observed number of synonymous and inframe insertion/deletion mutations."),
				  tags$li(strong("Cnt Missense: "), "observed number of nonsynonymous mutations."),
				  tags$li(strong("Cnt Truncating: "), "observed number of nonsense and frameshifting insertion/deletion mutations."),
				  tags$li(strong("Frac Tumors: "), "fraction of tumors harboring protein-altering mutations."),
				  tags$li(strong("log(ω): "), "estimated selection coefficient of missense mutations."),
				  tags$li(strong("log(φ): "), "estimated selection coefficient of truncating mutations."),
				  # tags$li(strong("Sel Both: "), "estimated selection coefficient of both missense and truncating mutations (available in the all-columns download)."),
				  tags$li(strong("FPR_Missense: "), "empirical P value of the positive selection signal of missense mutations."),
				  tags$li(strong("FPR_Truncating: "), "empirical P value of the positive selection signal of truncating mutations."),
				  # tags$li(strong("FPR_Both: "),	"empirical P value the positive selection signal of both missense and truncating mutations (available in the all-columns download)."),
				  tags$li(strong("CD ID: "), "domain ID from CDD or other databases, e.g., Pfam, TIGR, etc."),
				  tags$li(strong("CD Name: "), "domain name abbreviation."),
				  tags$li(strong("Note: "), "domain description."),
				  tags$li(strong("Antiquity: "), "inferred evolutionary age.")
				),
				p("Use the search fields and numeric filters in the left-side menu to refine your query.")
			),
			div(class = "section-card", h3("Mutation distribution plot"),
				p("Clicking on a row in the Results table will generate distribution plots for the selected domain in the selected cancer type."),
				p("The plots show the frequency of silent, missense, or truncating mutations observed at specific positions at the domain level or at the gene level.")
			),
			div(class = "section-card", h3("Domain detail"),
				p("Clicking on a row in the Results table will generate summary tables for the selected domain in the selected cancer type."),
				p("the Gene and RefSeq summary table provides the start and end positions of the region corresponding to the selected domain, and the number of mutations within the region.")
			),
			div(class = "section-card", h3("CDD Hierarchy"),
				p("Domains are organized into a hierarchical tree structure based on CDD annotations."),
				p("The count next to each node shows how many TCGA result rows are associated with that node before any filters are applied."),
				p("Clicking a linked count opens the \"Results table\" tab and adds the selected CDD node to your current filters. The table may show fewer rows than the linked count because your existing filters still apply.")
			),
			div(class = "section-card", h3("Evolutionary Antiquity"),
				p("Heatmaps show the proporation of domains displayed in the \"Results table\" across seven evolutionary age groups. Darker cells represent larger proportions, and the proportions in each row sum to 1."),
				tags$ul(
				  tags$li(strong("Overall taxonomy distribution: "), "All domains passing the current filters"), 
				  tags$li(strong("Taxonomy groups by mutation frequency"), "All domains passing the current filters stratified by fraction of tumors affected. "), 
				  tags$li(strong("Taxonomy groups by cancer type: "), "All domains passing the current filters stratified by cancer types."),
				),
				p("Clicking on an entry in a heatmap opens the \"Results table\" tab and add the selected evolutionary age group to your current filters, along with the tumor fraction range or cancer type if applicable..")
			),
			div(class = "section-card", h3("Download"),
				p("The full result table can be downloaded on this page"),
				p('Query results can be downloaded from the "Results table" page.')
			),
		  )
        )
      )
    )
  )
)

ui <- navbarPage(
  title = "DUST",
  id = "top_nav",
  selected = "home_tab",
  inverse = FALSE,
  collapsible = TRUE,
  tabPanel(
    "Home",
    value = "home_tab",
    div(
      class = "landing-page",
      div(
        class = "landing-content",
        tags$img(
          src = "dust-icon.png",
          class = "landing-icon",
          alt = "DUST protein-domain selection icon"
        ),
        h1(class = "landing-title", "DUST"),
        p(
          class = "landing-subtitle",
          "Domains Under Selection in Tumors"
        ),
        div(
          class = "landing-actions",
          actionButton(
            "open_analyzer",
            tagList(
              span(class = "landing-button-title", "DUST Analyzer"),
              span(class = "landing-button-subtitle", "Analyze your mutation data")
            ),
            class = "landing-button landing-analyzer"
          ),
          actionButton(
            "open_explorer",
            tagList(
              span(class = "landing-button-title", "DUST Explorer"),
              span(class = "landing-button-subtitle", "Explore precomputed TCGA results")
            ),
            class = "landing-button landing-explorer"
          )
        )
      )
    )
  ),
  tabPanel(
    "DUST Analyzer",
    value = "analyzer_tab",
    div(
      class = "container-fluid analyzer-page",
      h1(class = "app-title", "DUST Analyzer"),
      p(
        class = "app-subtitle",
        "Upload a somatic mutation file, run DUST, inspect significant domains, and download the complete analysis output."
      ),
      tabsetPanel(
        id = "analyzer_tabs",
        selected = "run_dust_tab",
        tabPanel(
          "Run DUST",
          value = "run_dust_tab",
          br(),
          p(
            class = "worker-availability-notice",
            strong("Availability notice: "),
            "DUST analysis runs synchronously. While an analysis is running, ",
            "DUST Explorer sessions assigned to the same server worker may ",
            "temporarily stop responding. Please wait for the analysis to finish."
          ),
          analyzer_ui()
        ),
        tabPanel(
          "About DUST Analyzer",
          value = "about_dust_analyzer_tab",
          br(),
          analyzer_about_ui()
        )
      )
    )
  ),
  tabPanel(
    "DUST Explorer",
    value = "explorer_tab",
    explorer_ui
  )
)

server <- function(input, output, session) {
  analyzer_server(input, output, session)
  updateSelectizeInput(session, "cdd_name", choices = cdd_domain_choices,
                       selected = character(0), server = TRUE)

  observeEvent(input$open_analyzer, {
    updateNavbarPage(session, "top_nav", selected = "analyzer_tab")
  })

  observeEvent(input$open_explorer, {
    updateNavbarPage(session, "top_nav", selected = "explorer_tab")
  })

  default_filters <- list(
    query = "",
    cancer_types = character(0),
    domain_names = character(0),
    antiquity = "__all__",
    numeric = dust_filter_settings(list())
  )
  applied_filters <- reactiveVal(default_filters)
  selected_antiquity_cell <- reactiveVal(NULL)
  search_errors <- reactiveVal(character(0))

  observeEvent(input$apply_explorer_search, {
    errors <- dust_filter_input_errors(input)
    search_errors(errors)
    if (length(errors)) return(invisible(NULL))
    selected_antiquity_cell(NULL)

    applied_filters(list(
      query = str_trim(input$search %||% ""),
      cancer_types = setdiff(input$cancer_type %||% character(0), "__all__"),
      domain_names = input$cdd_name %||% character(0),
      antiquity = input$antiquity_filter %||% "__all__",
      numeric = dust_filter_settings(input)
    ))
  }, ignoreInit = TRUE)

  output$numeric_filter_summary <- renderUI({
    errors <- search_errors()
    div(class = "help-text dust-filter-summary",
        if (length(errors)) div(class = "dust-filter-errors", role = "alert",
          strong("Results unchanged. Correct these values and click Search again:"),
          tags$ul(lapply(errors, tags$li))),
        strong("Active numeric search"),
        tags$p(dust_filter_expression(applied_filters()$numeric)))
  })
  domain_plot_runtime_error <- reactiveVal(NULL)
  gene_plot_runtime_error <- reactiveVal(NULL)
  alignment_plot_runtime_error <- reactiveVal(NULL)
  selected_superfamily_acc <- reactiveVal(NULL)
  selected_record_id <- reactiveVal(NULL)
  selected_record_version <- reactiveVal(0L)
  expanded_hierarchy_nodes <- reactiveVal(character(0))
  hierarchy_search_value <- debounce(reactive(input$hierarchy_search %||% ""), 300)

  plot_resources <- reactive({
    status <- plot_bundle_status()
    setup <- region_plot_setup_state()

    if (!identical(status, "ready") || is.null(setup)) {
      message <- if (identical(status, "not_started")) {
        "Open the mutation distribution plot for a selected domain to load the plotting data."
      } else {
        "Plotting data are loading."
      }
      return(list(
        status = status,
        env = NULL,
        domain_error = message,
        gene_error = NULL,
        alignment_error = message
      ))
    }

    list(
      status = status,
      env = setup$env,
      domain_error = setup$domain_error,
      gene_error = setup$gene_error,
      alignment_error = setup$alignment_error
    )
  })

  observeEvent(input$hierarchy_superfamily, {
    superfamily_acc <- as.character(input$hierarchy_superfamily %||% "")
    req(nzchar(superfamily_acc), superfamily_acc %in% hierarchy_all_nodes)
    selected_superfamily_acc(superfamily_acc)
    selected_antiquity_cell(NULL)
    updateTabsetPanel(session, "main_tabs", selected = "results_table_tab")
  }, ignoreInit = TRUE)

  observeEvent(input$hierarchy_toggle_node, {
    node_acc <- as.character(input$hierarchy_toggle_node %||% "")
    valid_nodes <- unique(cdd_hierarchy_links$superfamily_acc)
    req(nzchar(node_acc), node_acc %in% valid_nodes)
    expanded <- isolate(expanded_hierarchy_nodes())
    if (node_acc %in% expanded) {
      expanded_hierarchy_nodes(setdiff(expanded, node_acc))
    } else {
      expanded_hierarchy_nodes(unique(c(expanded, node_acc)))
    }
  }, ignoreInit = TRUE)

  observeEvent(input$hierarchy_expand_all, {
    expanded_hierarchy_nodes(unique(cdd_hierarchy_links$superfamily_acc))
  }, ignoreInit = TRUE)

  observeEvent(input$hierarchy_collapse_all, {
    expanded_hierarchy_nodes(character(0))
  }, ignoreInit = TRUE)

  observeEvent(input$clear_superfamily_filter, {
    selected_superfamily_acc(NULL)
  }, ignoreInit = TRUE)

  observeEvent(input$reset, {
    updateTextInput(session, "search", value = "")
    updateSelectizeInput(session, "cancer_type", selected = "__all__")
    updateSelectizeInput(session, "cdd_name", selected = character(0))
    updateSelectInput(session, "antiquity_filter", selected = "__all__")
    for (column in names(dust_range_specs)) {
      spec <- dust_range_specs[[column]]
      ids <- dust_range_ids(column)
      for (i in seq_along(ids)) updateNumericInput(session, ids[i], value = spec$default[i])
      if (!is.null(spec$toggle)) updateCheckboxInput(session, spec$toggle, value = spec$enabled_by_default)
    }
    updateSelectInput(session, "mutation_group_operator", selected = "AND")
    updateSelectInput(session, "page_length", selected = 10)
    applied_filters(default_filters)
    selected_antiquity_cell(NULL)
    search_errors(character(0))
    selected_superfamily_acc(NULL)
  })

  base_filtered_results <- reactive({
    filters <- applied_filters()
    dat <- results
    superfamily_acc <- selected_superfamily_acc()
    if (!is.null(superfamily_acc)) {
      family_xrefs <- hierarchy_result_xrefs(superfamily_acc)
      dat <- dat[dat$CDD_XRef %in% family_xrefs, , drop = FALSE]
    }
    query <- filters$query
    if (nzchar(query)) {
      searchable <- paste(dat$Cancer_Type, dat$CDD_XRef, dat$CD_ID, dat$CD_Name, dat$Note)
      keep <- str_detect(str_to_lower(searchable), fixed(str_to_lower(query)))
      dat <- dat[keep, , drop = FALSE]
    }
    chosen_cancer_types <- filters$cancer_types
    if (length(chosen_cancer_types)) {
      dat <- dat[dat$Cancer_Type %in% chosen_cancer_types, , drop = FALSE]
    }
    chosen_domain <- filters$domain_names
    if (length(chosen_domain) && nzchar(chosen_domain[[1]])) {
      dat <- dat[dat$CD_Name %in% chosen_domain, , drop = FALSE]
    }
    if (filters$antiquity %in% antiquity_levels) {
      antiquity <- tolower(trimws(as.character(dat$Antiquity)))
      dat <- dat[antiquity %in% tolower(filters$antiquity), , drop = FALSE]
    }
    dat <- dat[dust_numeric_filter_mask(dat, filters$numeric), , drop = FALSE]
    dat[order(-ifelse(is.na(dat$Sel_Missense), -Inf, dat$Sel_Missense)), , drop = FALSE]
  })

  filtered_results <- reactive({
    dat <- base_filtered_results()
    cell <- selected_antiquity_cell()
    if (is.null(cell)) return(dat)
    dat[dat$record_id %in% cell$record_ids, , drop = FALSE]
  })

  output$antiquity_cell_status <- renderUI({
    cell <- selected_antiquity_cell()
    if (is.null(cell)) return(NULL)
    div(class = "superfamily-filter-status",
        span(strong("Heatmap filter: "), paste(cell$antiquity, cell$group, sep = " — ")),
        actionButton("clear_antiquity_cell", "Clear heatmap filter", class = "btn btn-default btn-sm"))
  })

  observeEvent(input$clear_antiquity_cell, selected_antiquity_cell(NULL))

  observeEvent(input$results_table_record_id, {
    record_id <- suppressWarnings(as.integer(input$results_table_record_id))
    req(length(record_id) == 1, !is.na(record_id), record_id %in% results$record_id)
    selected_record_id(record_id)
    selected_record_version(isolate(selected_record_version()) + 1L)
    domain_plot_runtime_error(NULL)
    gene_plot_runtime_error(NULL)
    alignment_plot_runtime_error(NULL)
    updateTabsetPanel(session, "main_tabs", selected = "mutation_distribution_plot_tab")
  }, ignoreInit = TRUE)

  selected_domain <- reactive({
    selected_record_version()
    record_id <- selected_record_id()
    if (is.null(record_id)) return(NULL)
    record_index <- match(record_id, results$record_id)
    if (is.na(record_index)) return(NULL)
    results[record_index, , drop = FALSE]
  })

  observe({
    req(identical(input$top_nav, "explorer_tab"),
        identical(input$main_tabs, "mutation_distribution_plot_tab"),
        !is.null(selected_domain()),
        identical(plot_bundle_status(), "not_started"))
    # Let Shiny send the plot tab's loading indicator before the blocking read.
    session$onFlushed(function() {
      later::later(load_region_plot_data, delay = 0)
    }, once = TRUE)
  })

  region_analysis <- reactive({
    selected <- selected_domain()
    if (is.null(selected)) {
      return(list(data = NULL, plot_data = NULL, error = "Select a row in the results table to analyze its mutation distribution."))
    }
    resources <- plot_resources()
    if (!is.null(resources$domain_error)) {
      return(list(data = NULL, plot_data = NULL, error = resources$domain_error))
    }
    plot_env <- resources$env

    tumor <- scalar_text(selected$Cancer_Type[[1]])
    cdd_xref <- scalar_text(selected$CDD_XRef[[1]])
    if (identical(tumor, "NA")) return(list(data = NULL, plot_data = NULL, error = "The selected row has no Cancer_Type value."))
    if (identical(cdd_xref, "NA")) return(list(data = NULL, plot_data = NULL, error = "The selected row has no CDD_XRef value."))

    temporary_plot <- tempfile(fileext = ".png")
    device_open <- FALSE
    on.exit({
      if (device_open) try(grDevices::dev.off(), silent = TRUE)
      unlink(temporary_plot)
    }, add = TRUE)

    result <- tryCatch({
      grDevices::png(temporary_plot, width = 1200, height = 700, res = 120)
      device_open <- TRUE
      returned <- plot_env$plot.one.region(tumor, cdd_xref, main = tumor)
      grDevices::dev.off()
      device_open <- FALSE
      returned
    }, error = function(e) e)

    if (inherits(result, "error")) {
      return(list(data = NULL, plot_data = NULL, error = paste("Domain-analysis error:", conditionMessage(result))))
    }

    gene_data <- if (is.list(result) && !is.data.frame(result) && length(result) >= 1L) {
      result[[1]]
    } else {
      result
    }
    gene_data <- tryCatch(
      as.data.frame(gene_data, stringsAsFactors = FALSE),
      error = function(e) e
    )
    if (inherits(gene_data, "error")) {
      return(list(
        data = NULL,
        plot_data = result,
        error = paste("Could not prepare the Gene and RefSeq summary:", conditionMessage(gene_data))
      ))
    }

    list(data = gene_data, plot_data = result, error = NULL)
  })

  output$summary_cards <- renderUI({
    dat <- filtered_results()
    div(class = "row",
      div(class = "col-sm-4", div(class = "metric-card", h4("Rows shown"), h2(format(nrow(dat), big.mark = ",")))),
      div(class = "col-sm-4", div(class = "metric-card", h4("Cancer types"), h2(dplyr::n_distinct(dat$Cancer_Type)))),
      div(class = "col-sm-4", div(class = "metric-card", h4("CDD accessions"), h2(format(dplyr::n_distinct(dat$CDD_XRef), big.mark = ","))))
    )
  })

  output$domains_by_cancer <- renderPlot({
    dat <- as.data.frame(filtered_results())
    validate(need(any(!is.na(dat$Cancer_Type) & nzchar(dat$Cancer_Type)),
                  "No cancer types match the current filters."))
    plot.stacked.bar(x.df = dat, sample.cnt.df = sample.cnt.df)
  }, res = 96)

  output$domain_upset <- renderPlot({
    dat <- filtered_results()
    validate(need(any(complete.cases(dat[, c("Cancer_Type", "CDD_XRef")]) &
                        nzchar(dat$Cancer_Type) & nzchar(dat$CDD_XRef)),
                  "No domains match the current filters."))
    validate(need(requireNamespace("ComplexHeatmap", quietly = TRUE),
                  "Install the Bioconductor package ComplexHeatmap to display this plot."))
    invisible(plot.upset(x.df = as.data.frame(dat), n=20))
  }, res = 96)

  # Keep the source heatmaps intact after a drill-down, so another cell
  # can be selected without first clearing the previous selection.
  frequency_heatmap_rows <- reactive(antiquity_heatmap_rows(base_filtered_results(), "frequency"))
  type_heatmap_rows <- reactive(antiquity_heatmap_rows(base_filtered_results(), "type"))
  overall_heatmap_rows <- reactive({
    rows <- antiquity_heatmap_rows(base_filtered_results(), "overall")
    taxa <- as.character(rows$Antiquity)
    taxa[!taxa %in% antiquity_levels] <- "Unannotated"
    rows$Antiquity <- factor(taxa, levels = c(antiquity_levels, intersect("Unannotated", taxa)))
    rows
  })

  open_antiquity_cell <- function(click, rows) {
    req(nrow(rows) > 0L, is.finite(click$x), is.finite(click$y))
    x_labels <- levels(rows$Antiquity)
    y_labels <- rev(levels(rows$Group))
    col <- floor(click$x + 0.5)
    row <- floor(click$y + 0.5)
    if (!(col %in% seq_along(x_labels)) || !(row %in% seq_along(y_labels))) return()
    antiquity <- x_labels[col]
    group <- y_labels[row]
    record_ids <- rows$record_id[rows$Antiquity == antiquity & rows$Group == group]
    if (!length(record_ids)) {
      showNotification("This heatmap cell contains no records.", type = "message")
      return()
    }
    selected_antiquity_cell(list(antiquity = antiquity, group = group, record_ids = record_ids))
    updateTabsetPanel(session, "main_tabs", selected = "results_table_tab")
  }

  observeEvent(input$antiquity_overall_click,
               open_antiquity_cell(input$antiquity_overall_click, overall_heatmap_rows()))
  observeEvent(input$antiquity_frequency_click,
               open_antiquity_cell(input$antiquity_frequency_click, frequency_heatmap_rows()))
  observeEvent(input$antiquity_type_click,
               open_antiquity_cell(input$antiquity_type_click, type_heatmap_rows()))

  output$antiquity_overall_heatmap <- renderPlot({
    plot.heatmap.overall(overall_heatmap_rows())
  }, res = 96)

  output$antiquity_frequency_heatmap <- renderPlot({
    plot.heatmap.by.freq(frequency_heatmap_rows())
  }, res = 96)

  output$antiquity_type_heatmap <- renderPlot({
    plot.heatmap.by.type(type_heatmap_rows())
  }, height = function() {
    max(290, 115 + 32 * nlevels(type_heatmap_rows()$Group))
  }, res = 96)

  output$superfamily_filter_status <- renderUI({
    superfamily_acc <- selected_superfamily_acc()
    if (is.null(superfamily_acc)) return(NULL)

    superfamily_id <- hierarchy_node_id[[superfamily_acc]] %||% superfamily_acc
    superfamily_cdd <- hierarchy_node_cdd_xref[[superfamily_acc]] %||% ""
    descendant_xrefs <- hierarchy_result_xrefs(superfamily_acc)
    div(
      class = "superfamily-filter-status",
      span(
        strong("CDD hierarchy filter: "),
        superfamily_id,
        " [",
        superfamily_acc,
        "] (",
        a(
          superfamily_cdd,
          href = ncbi_cdd_url(superfamily_cdd),
          target = "_blank",
          rel = "noopener noreferrer"
        ),
        ") — ",
        length(descendant_xrefs),
        " models in branch"
      ),
      actionButton("clear_superfamily_filter", "Clear hierarchy filter", class = "btn btn-default btn-sm")
    )
  })

  output$cdd_hierarchy_tree <- renderUI({
    links <- cdd_hierarchy_links
    all_nodes <- hierarchy_all_nodes
    children_by_parent <- cdd_hierarchy_children_by_parent
    parents_by_child <- cdd_hierarchy_parents_by_child
    node_id <- hierarchy_node_id
    node_cdd_xref <- hierarchy_node_cdd_xref

    collect_ancestors <- function(start_nodes) {
      visited <- character(0)
      pending <- unique(as.character(start_nodes))
      while (length(pending)) {
        current <- pending[[1]]
        pending <- pending[-1]
        if (current %in% visited) next
        visited <- c(visited, current)
        parents <- unique(as.character(parents_by_child[[current]] %||% character(0)))
        pending <- c(pending, setdiff(parents, visited))
      }
      visited
    }

    visible_nodes <- all_nodes
    if (isTRUE(input$hierarchy_results_only)) {
      if (hierarchy_cache_available) {
        visible_nodes <- hierarchy_node_summary$node_acc[
          hierarchy_node_summary$has_tcga_results > 0L
        ]
      } else {
        result_families <- unique(
          links$family_acc[links$family_cdd_xref %in% results$CDD_XRef]
        )
        visible_nodes <- collect_ancestors(result_families)
      }
    }

    query <- tolower(trimws(hierarchy_search_value()))
    if (nzchar(query)) {
      matching_nodes <- names(hierarchy_node_search_text)[
        grepl(query, hierarchy_node_search_text, fixed = TRUE)
      ]
      matching_nodes <- intersect(matching_nodes, visible_nodes)
      query_context <- collect_ancestors(matching_nodes)
      visible_nodes <- intersect(visible_nodes, query_context)
    }

    if (!length(visible_nodes)) {
      return(div(class = "help-text", "No hierarchy nodes match the current options."))
    }
    if (length(visible_nodes) > 10000L) {
      return(div(
        class = "help-text",
        "This selection contains ", format(length(visible_nodes), big.mark = ","),
        " hierarchy nodes. Enter a CDD accession, short name, or PSSM ID to display a smaller tree."
      ))
    }

    visible_links <- links[
      links$family_acc %in% visible_nodes &
        links$superfamily_acc %in% visible_nodes,
      ,
      drop = FALSE
    ]
    visible_children <- lapply(
      split(visible_links$family_acc, visible_links$superfamily_acc),
      function(x) sort(unique(as.character(x)))
    )
    child_nodes <- unique(visible_links$family_acc)
    parent_nodes <- unique(visible_links$superfamily_acc)
    root_nodes <- sort(unique(c(
      setdiff(parent_nodes, child_nodes),
      setdiff(visible_nodes, child_nodes)
    )))

    expanded_nodes <- expanded_hierarchy_nodes()
    highlight_query <- function(text) {
      text <- as.character(text %||% "")
      if (!nzchar(query) || !nzchar(text)) return(text)
      # Search the lower-case strings so fixed matching remains case-insensitive.
      # gregexpr returns every occurrence, including matches within longer words.
      starts <- gregexpr(tolower(query), tolower(text), fixed = TRUE)[[1]]
      if (!length(starts) || starts[[1]] < 0L) return(text)

      match_lengths <- attr(starts, "match.length")
      pieces <- list()
      cursor <- 1L
      for (i in seq_along(starts)) {
        start <- starts[[i]]
        if (start > cursor) {
          pieces <- append(pieces, list(substr(text, cursor, start - 1L)))
        }
        finish <- start + match_lengths[[i]] - 1L
        pieces <- append(pieces, list(
          tags$mark(
            class = "hierarchy-search-match",
            substr(text, start, finish)
          )
        ))
        cursor <- finish + 1L
      }
      if (cursor <= nchar(text)) {
        pieces <- append(pieces, list(substr(text, cursor, nchar(text))))
      }
      do.call(tagList, pieces)
    }

    node_label_tag <- function(label, node_acc, cdd_xref) {
      span(
        class = "hierarchy-node-label",
        strong(highlight_query(label)),
        " [", highlight_query(node_acc), "] (", highlight_query(cdd_xref), ")"
      )
    }

    render_tree_node <- function(node_acc, path = character(0)) {
      label <- node_id[[node_acc]] %||% paste0("CDD:", node_acc)
      cdd_xref <- node_cdd_xref[[node_acc]] %||% ""
      if (node_acc %in% path) {
        return(tags$li(class = "hierarchy-cycle", node_label_tag(label, node_acc, cdd_xref), " — cycle detected"))
      }

      children <- unique(as.character(visible_children[[node_acc]] %||% character(0)))
      hierarchy_children <- unique(as.character(children_by_parent[[node_acc]] %||% character(0)))
      safe_key <- gsub("[^A-Za-z0-9_.:-]", "", node_acc)
      filter_js <- sprintf(
        "Shiny.setInputValue('hierarchy_superfamily', '%s', {priority:'event'}); return false;",
        safe_key
      )

      if (!length(hierarchy_children)) {
        cache_index <- if (hierarchy_cache_available) {
          hierarchy_node_row_index[[node_acc]]
        } else {
          NA_integer_
        }
        result_rows <- if (!is.na(cache_index)) {
          hierarchy_node_summary$tcga_result_rows[[cache_index]]
        } else {
          sum(results$CDD_XRef == cdd_xref, na.rm = TRUE)
        }
        return(tags$li(
          class = "hierarchy-leaf",
          div(
            class = "hierarchy-node-row",
            span(class = "hierarchy-toggle-spacer"),
            node_label_tag(label, node_acc, cdd_xref),
            if (result_rows > 0L) {
              tags$a(
                href = "#",
                class = "hierarchy-count hierarchy-result-link",
                onclick = filter_js,
                paste0(result_rows, " TCGA result rows")
              )
            }
          )
        ))
      }

      cache_index <- if (hierarchy_cache_available) {
        hierarchy_node_row_index[[node_acc]]
      } else {
        NA_integer_
      }
      if (!is.na(cache_index)) {
        direct_child_count <- hierarchy_node_summary$direct_child_count[[cache_index]]
        member_family_count <- hierarchy_node_summary$member_family_count[[cache_index]]
        result_rows <- hierarchy_node_summary$tcga_result_rows[[cache_index]]
      } else {
        family_xrefs <- superfamily_family_xrefs(
          node_acc,
          links,
          cdd_hierarchy_children_by_parent
        )
        direct_child_count <- length(children_by_parent[[node_acc]] %||% character(0))
        member_family_count <- length(family_xrefs)
        result_rows <- sum(results$CDD_XRef %in% family_xrefs)
      }

      toggle_js <- sprintf(
        "Shiny.setInputValue('hierarchy_toggle_node', '%s', {priority:'event'}); return false;",
        safe_key
      )
      is_expanded <- node_acc %in% expanded_nodes || nzchar(query)

      tags$li(
        class = "hierarchy-tree-node",
        div(
          class = "hierarchy-node-row",
          if (length(children)) {
            tags$button(
              type = "button",
              class = "hierarchy-toggle",
              onclick = toggle_js,
              title = if (is_expanded) "Collapse branch" else "Expand branch",
              if (is_expanded) "−" else "+"
            )
          } else {
            span(class = "hierarchy-toggle-spacer")
          },
          node_label_tag(label, node_acc, cdd_xref),
          span(
            class = "hierarchy-count",
            paste0(
              direct_child_count, " direct children · ",
              member_family_count, " models in branch · "
            ),
            if (result_rows > 0L) {
              tags$a(
                href = "#",
                class = "hierarchy-result-link",
                onclick = filter_js,
                paste0(result_rows, " TCGA result rows")
              )
            } else {
              paste0(result_rows, " TCGA result rows")
            }
          )
        ),
        if (is_expanded) tags$ul(lapply(children, render_tree_node, path = c(path, node_acc)))
      )
    }

    tree_nodes <- lapply(root_nodes, render_tree_node)
    div(
      class = "cdd-hierarchy-tree",
      p(class = "help-text", format(length(visible_nodes), big.mark = ","), " hierarchy nodes shown."),
      tags$ul(class = "cdd-tree-root", tree_nodes)
    )
  })

  output$results_table <- renderDT({
    dat <- filtered_results()
    settings <- applied_filters()$numeric
    cols <- table_columns
    if (!nrow(dat)) return(datatable(data.frame(Message = "No results match the current filters."),
      options = left_align_dt_options(list(dom = "t"))))
    options <- left_align_dt_options(list(pageLength = as.integer(input$page_length %||% 10),
      scrollX = TRUE, autoWidth = TRUE, dom = "rtip", processing = TRUE,
      language = list(processing = "")))
    options$columnDefs <- c(
      options$columnDefs,
      list(list(targets = 0, visible = FALSE, searchable = FALSE))
    )
    display_data <- dat[, c("record_id", cols), drop = FALSE]
    escape_cols <- TRUE
    if ("Note" %in% cols) {
      note_index <- match("Note", cols) + 1L
      escape_cols <- setdiff(seq_along(display_data), note_index)
      options$columnDefs <- c(options$columnDefs, list(list(
        targets = note_index - 1,
        className = "note-column",
        render = JS(
          "function(data, type, row, meta) {",
          "  if (type !== 'display') return data;",
          "  if (data === null || data === undefined) return '';",
          "  var text = String(data);",
          "  var escapeHtml = function(value) {",
          "    return value.replace(/[&<>\"']/g, function(ch) {",
          "      return {'&':'&amp;','<':'&lt;','>':'&gt;','\"':'&quot;',\"'\":'&#39;'}[ch];",
          "    });",
          "  };",
          "  var lines = text.split(/\\r?\\n/);",
          "  var previewLimit = 110;",
          "  var isLong = lines.length > 2 || text.length > previewLimit;",
          "  var preview = lines.slice(0, 2).join('\\n');",
          "  if (preview.length > previewLimit) preview = preview.slice(0, previewLimit);",
          "  var previewHtml = escapeHtml(preview).replace(/\\n/g, '<br>');",
          "  var titleText = escapeHtml(text.replace(/\\s+/g, ' '));",
          "  var html = '<span class=\"note-preview-text\">' + previewHtml + '</span>';",
          "  if (isLong) html += ' <span class=\"note-more\" data-toggle=\"tooltip\" data-container=\"body\" data-placement=\"top\" title=\"' + titleText + '\">...</span>';",
          "  return '<div class=\"note-preview-cell\">' + html + '</div>';",
          "}"
        )
      )))
    }
    table <- datatable(
      display_data,
      colnames = dust_display_labels(names(display_data)),
      rownames = FALSE,
      selection = "single",
      escape = escape_cols,
      options = options,
      callback = JS(
        "table.columns().every(function() {",
        "  var header = $(this.header());",
        "  var title = header.find('.dt-column-title');",
        "  if (title.length) {",
        "    title.html(title.text().replace(/_/g, '<br>'));",
        "  } else {",
        "    header.html(header.text().replace(/_/g, '<br>'));",
        "  }",
        "  header.css('text-align', 'left');",
        "});",
        "var initTooltips = function() {",
        "  $('[data-toggle=\"tooltip\"]', table.table().body()).tooltip('destroy').tooltip({container:'body', placement:'top'});",
        "};",
        "var bindDustRowClicks = function() {",
        "  $(table.table().body()).off('click.dustRow').on('click.dustRow', 'tr', function() {",
        "    var rowData = table.row(this).data();",
        "    if (rowData && rowData.length > 0) {",
        "      Shiny.setInputValue('results_table_record_id', rowData[0], {priority:'event'});",
        "    }",
        "  });",
        "};",
        "initTooltips();",
        "bindDustRowClicks();",
        "table.on('draw.dt', function() { initTooltips(); bindDustRowClicks(); });"
      )
    )
    fail_color <- "#9aa4b2"
    pass_color <- "#24344d"
    for (column in intersect(cols, c("Sel_Missense", "Sel_Truncating", "FPR_Missense", "FPR_Truncating"))) {
      bounds <- settings$ranges[[column]]
      if (!is.null(bounds)) {
        table <- formatStyle(table, match(column, names(display_data)), color = JS(sprintf(
          "(value === null || !Number.isFinite(Number(value)) || Number(value) < %.17g || Number(value) > %.17g) ? '%s' : '%s'",
          bounds[1L], bounds[2L], fail_color, pass_color
        )))
      }
    }
    table <- formatStyle(table, match(cols, names(display_data)), textAlign = "left")
    table
  })

  output$download_visible <- downloadHandler(
    filename = function() paste0("dust_tcga_sel_all_displayed_", Sys.Date(), ".txt"),
    content = function(file) readr::write_tsv(filtered_results()[, table_columns, drop = FALSE], file, na = "NA")
  )

  output$download_all <- downloadHandler(
    filename = function() paste0("dust_tcga_sel_all_all_columns_", Sys.Date(), ".txt"),
    content = function(file) readr::write_tsv(filtered_results()[, expected_columns, drop = FALSE], file, na = "NA")
  )

  output$download_tcga_file <- downloadHandler(
    filename = function() "dust_tcga_sel_all.txt",
    content = function(file) readr::write_tsv(results[, expected_columns, drop = FALSE], file, na = "NA"),
    contentType = "text/tab-separated-values"
  )

  output$selection_plot_message <- renderUI({
    if (!is.null(selected_domain()) && plot_resources()$status %in% c("not_started", "loading")) {
      return(dust_loading_status("Loading mutation data…"))
    }
    analysis_error <- region_analysis()$error
    gene_setup_error <- plot_resources()$gene_error
    messages <- unique(Filter(
      function(x) !is.null(x) && length(x) > 0 && !is.na(x[1]) && nzchar(x[1]),
      list(analysis_error, gene_setup_error, domain_plot_runtime_error(), gene_plot_runtime_error())
    ))
    if (!length(messages)) return(NULL)
    p(class = "help-text", paste(unlist(messages), collapse = " "))
  })

  output$selection_plot <- renderPlot({
    selected <- selected_domain()
    if (is.null(selected)) {
      plot.new()
      return(invisible(NULL))
    }
    analysis <- region_analysis()
    if (!is.null(analysis$error)) {
      plot.new()
      return(invisible(NULL))
    }
    plot_env <- plot_resources()$env

    tumor <- as.character(selected$Cancer_Type[[1]])
    cdd_xref <- as.character(selected$CDD_XRef[[1]])
    if (is.na(tumor) || !nzchar(tumor)) {
      plot.new()
      return(invisible(NULL))
    }
    if (is.na(cdd_xref) || !nzchar(cdd_xref)) {
      plot.new()
      return(invisible(NULL))
    }

    domain_name <- as.character(selected$CD_Name[[1]])
    plot_title <- tumor
    if (!is.na(domain_name) && nzchar(domain_name)) plot_title <- paste(tumor, domain_name)

    domain_plot_runtime_error(NULL)
    returned_data <- tryCatch(
      plot_env$plot.one.region(
        tumor,
        cdd_xref,
        main = plot_title
      ),
      error = function(e) {
        domain_plot_runtime_error(paste("Domain-plot error:", conditionMessage(e)))
        plot.new()
        NULL
      }
    )
    invisible(returned_data)
  }, res = 96)

  output$gene_plot_ui <- renderUI({
    selected <- selected_domain()
    analysis <- region_analysis()
    resources <- plot_resources()
    if (is.null(selected)) {
      return(p(class = "help-text", "Select a row to display gene-level distributions."))
    }
    if (!is.null(analysis$error)) {
      return(p(class = "help-text", analysis$error))
    }
    if (!is.null(resources$gene_error)) {
      return(p(class = "help-text", resources$gene_error))
    }

    genes <- analysis$data
    if (is.null(genes) || !nrow(genes)) {
      return(p(class = "help-text", "plot.one.region() returned no genes for this domain."))
    }
    if (!"symbol" %in% names(genes)) {
      return(p(class = "help-text", "The data returned by plot.one.region() do not contain a symbol column."))
    }

    genes <- genes[!is.na(genes$symbol) & nzchar(as.character(genes$symbol)), , drop = FALSE]
    symbols <- unique(as.character(genes$symbol))
    if (!length(symbols)) return(p(class = "help-text", "No genes were returned for gene-level plotting."))

    tumor <- scalar_text(selected$Cancer_Type[[1]])
    plot_env <- resources$env
    mut_agg_by_tumor <- get("mut.agg.list.list", envir = plot_env, inherits = FALSE)
    tumor_mutations <- mut_agg_by_tumor[[tumor]]
    if (is.null(tumor_mutations) && !is.null(names(mut_agg_by_tumor))) {
      tumor_index <- match(toupper(tumor), toupper(names(mut_agg_by_tumor)))
      if (!is.na(tumor_index)) tumor_mutations <- mut_agg_by_tumor[[tumor_index]]
    }

    gene_options <- if (exists("gust.opt", envir = plot_env, inherits = FALSE)) {
      get("gust.opt", envir = plot_env, inherits = FALSE)
    } else {
      NULL
    }
    tumor_options <- if (is.data.frame(gene_options) && "tumor" %in% names(gene_options)) {
      gene_options[which(toupper(as.character(gene_options$tumor)) == toupper(tumor)), , drop = FALSE]
    } else {
      NULL
    }

    gene_plot_runtime_error(NULL)
    plot_cards <- lapply(seq_along(symbols), function(i) {
      local({
        plot_id <- paste0("gene_plot_", i)
        gene_symbol <- symbols[[i]]
        gene_rows <- genes[as.character(genes$symbol) == gene_symbol, , drop = FALSE]

        output[[plot_id]] <- renderPlot({
          tryCatch(
            plot_env$plot.one.gene(
              gene_symbol,
              tumor_mutations,
              gene_rows,
              tumor_options,
              label = ""
            ),
            error = function(e) {
              message <- paste0(gene_symbol, ": ", conditionMessage(e))
              gene_plot_runtime_error(paste("Gene-plot error:", message))
              plot.new()
              title(main = gene_symbol)
              text(0.5, 0.5, message, cex = 0.85)
            }
          )
        }, res = 96)

        div(
          class = "col-sm-12 col-md-6",
          dust_loading_output(plotOutput(plot_id, height = "320px"), "Drawing gene plot…")
        )
      })
    })

    div(
      class = "row",
      plot_cards
    )
  })

  output$alignment_plot_message <- renderUI({
    selected <- selected_domain()
    if (is.null(selected)) {
      return(p(class = "help-text", "Select a row to display its domain alignment."))
    }

    if (identical(plot_resources()$status, "loading")) {
      return(dust_loading_status("Loading domain alignment data…"))
    }

    analysis <- region_analysis()
    if (!is.null(analysis$error)) {
      return(p(class = "help-text", analysis$error))
    }

    setup_error <- plot_resources()$alignment_error
    if (!is.null(setup_error)) {
      return(p(class = "help-text", setup_error))
    }

    if (!is.list(analysis$plot_data) || is.data.frame(analysis$plot_data) || length(analysis$plot_data) < 3L) {
      return(p(class = "help-text", "plot.one.region() did not return the alignment data expected by plot.alignment()."))
    }

    runtime_error <- alignment_plot_runtime_error()
    if (!is.null(runtime_error)) {
      return(p(class = "help-text", runtime_error))
    }

    NULL
  })

  output$alignment_plot_ui <- renderUI({
    analysis <- region_analysis()
    plot_height <- 420L

    if (is.null(analysis$error) &&
        is.list(analysis$plot_data) &&
        !is.data.frame(analysis$plot_data) &&
        length(analysis$plot_data) >= 2L) {
      alignment_data <- analysis$plot_data[[2]]
      if (is.data.frame(alignment_data) &&
          nrow(alignment_data) > 0L &&
          "alignment" %in% names(alignment_data)) {
        genes <- analysis$plot_data[[1]]
        if (is.data.frame(genes) &&
            "refseq" %in% names(genes) &&
            "refseq" %in% names(alignment_data)) {
          alignment_data <- alignment_data[
            alignment_data$refseq %in% genes$refseq,
            ,
            drop = FALSE
          ]
        }
        alignment_lengths <- nchar(as.character(alignment_data$alignment))
        alignment_length <- suppressWarnings(max(alignment_lengths, na.rm = TRUE))
        if (is.finite(alignment_length) && alignment_length > 0L) {
          number_blocks <- ceiling(alignment_length / 100)
          plot_rows <- number_blocks * (nrow(alignment_data) + 3L)
          plot_height <- max(120L, min(30000L, ceiling(plot_rows * 22)))
        }
      }
    }

    div(
      class = "alignment-plot-scroll",
      div(
        class = "alignment-plot-canvas",
        dust_loading_output(plotOutput("alignment_plot", height = paste0(plot_height, "px")),
                            "Drawing domain alignment…")
      )
    )
  })

  output$alignment_plot <- renderPlot({
    analysis <- region_analysis()
    resources <- plot_resources()

    if (!is.null(analysis$error) ||
        !is.null(resources$alignment_error) ||
        !is.list(analysis$plot_data) ||
        is.data.frame(analysis$plot_data) ||
        length(analysis$plot_data) < 3L) {
      plot.new()
      return(invisible(NULL))
    }

    alignment_plot_runtime_error(NULL)
    plot_env <- resources$env
    tryCatch(
      plot_env$plot.alignment(analysis$plot_data),
      error = function(e) {
        alignment_plot_runtime_error(paste("Alignment-plot error:", conditionMessage(e)))
        plot.new()
      }
    )
  }, res = 96)

  output$domain_header <- renderUI({
    selected <- selected_domain()
    if (is.null(selected)) return(div(class = "section-card", h3("No selected domain")))
    cdd_xref <- scalar_text(selected$CDD_XRef[[1]])
    Antiquity <- Antiquity_for(cdd_xref, cdd.tax)
    cdd_display <- if (identical(cdd_xref, "NA")) {
      strong("NA")
    } else {
      a(
        strong(cdd_xref),
        href = ncbi_cdd_url(cdd_xref),
        target = "_blank",
        rel = "noopener noreferrer",
        onclick = "event.stopPropagation();"
      )
    }
    div(class = "section-card",
      h2(ifelse(is.na(selected$CD_Name), "Unnamed CDD domain", selected$CD_Name)),
      p(strong(selected$Cancer_Type), " | ", cdd_display, if (!is.na(selected$CD_ID)) paste0(" | ", selected$CD_ID)),
      if (!is.na(selected$Note)) p(selected$Note),
      p(strong("Taxonomy Group: "), Antiquity)
    )
  })

  output$domain_table <- renderDT({
    selected <- selected_domain()
    cols <- table_columns
    if (is.null(selected)) {
      return(datatable(data.frame(Message = "Select a row to view its domain-level summary."), rownames = FALSE, options = left_align_dt_options(list(dom = "t"))))
    }
    values <- vapply(selected[1, cols, drop = FALSE], function(x) scalar_text(x[1]), character(1))
    safe_values <- vapply(values, htmltools::htmlEscape, character(1))
    if ("CDD_XRef" %in% cols) {
      index <- match("CDD_XRef", cols)
      safe_values[index] <- html_link(values[index], ncbi_cdd_url(values[index]))
    }
    summary_data <- data.frame(
      Field = vapply(dust_display_labels(cols), htmltools::htmlEscape, character(1)),
      Value = safe_values,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    table <- datatable(
      summary_data,
      rownames = FALSE,
      escape = FALSE,
      class = "compact stripe",
      options = left_align_dt_options(list(dom = "t", paging = FALSE, ordering = FALSE, info = FALSE, autoWidth = TRUE))
    )
    formatStyle(table, names(summary_data), textAlign = "left")
  })

  output$region_result_table <- renderDT({
    analysis <- region_analysis()
    if (!is.null(analysis$error)) {
      return(datatable(data.frame(Message = analysis$error), rownames = FALSE, options = left_align_dt_options(list(dom = "t"))))
    }
    dat <- analysis$data
    if (is.null(dat)) {
      return(datatable(data.frame(Message = "Select a row to generate this table."), rownames = FALSE, options = left_align_dt_options(list(dom = "t"))))
    }
    if (!nrow(dat)) {
      return(datatable(data.frame(Message = "plot.one.region() returned no rows for this domain."), rownames = FALSE, options = left_align_dt_options(list(dom = "t"))))
    }

    safe_data <- as.data.frame(
      lapply(dat, function(column) vapply(column, function(x) htmltools::htmlEscape(scalar_text(x)), character(1))),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    if ("refseq" %in% names(dat)) {
      safe_data$refseq <- vapply(dat$refseq, function(x) html_link(x, ncbi_refseq_url(x)), character(1))
    }
    if ("symbol" %in% names(dat)) {
      gene_ids <- if ("gene.id" %in% names(dat)) dat$gene.id else rep(NA_character_, nrow(dat))
      safe_data$symbol <- vapply(
        seq_len(nrow(dat)),
        function(i) html_link(dat$symbol[i], ncbi_gene_url(dat$symbol[i], gene_ids[i])),
        character(1)
      )
    }

    table <- datatable(
      safe_data,
      rownames = FALSE,
      escape = FALSE,
      class = "compact stripe",
      options = left_align_dt_options(list(dom = "t", paging = FALSE, ordering = TRUE, info = FALSE, scrollX = FALSE, autoWidth = FALSE))
    )
    formatStyle(table, names(safe_data), textAlign = "left")
  })
}

shinyApp(ui, server)
