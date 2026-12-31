## DUST Analyzer module
##
## The heavy DUST reference objects are intentionally not bundled with this
## project. Put one or more .rda/.RData files in data/, or set
## DUST_RESOURCE_DIR to an alternative directory before starting the app.

analyzer_required_input_columns <- c(
  "Tumor_Sample_Barcode", "Chromosome", "Start_Position", "dbSNP_RS",
  "Reference_Allele", "Tumor_Seq_Allele2", "One_Consequence",
  "Hugo_Symbol", "Gene", "Feature", "ENSP", "HGVSc", "HGVSp_Short",
  "Amino_acids", "Codons", "RefSeq", "Entrez_Gene_Id", "DOMAINS"
)

analyzer_optional_input_columns <- "FILTER"

analyzer_required_resource_objects <- c(
  "fasta_aa", "fasta_cdf", "annotation", "cdd.region.mapped", "cdtrack",
  "results.codon_cat", "anno.g", "anno", "cdd.region", "an.note", "anno.length", 
  "cdd.2.domain", "cdd.anno", "cdd.tax", "map", "seq.gapped.list"
)

analyzer_plot_resource_objects <- "seq.gapped.list"

analyzer_hidden_result_columns <- c("pssm", "idx", "cdd.y", "cdd.name.y")
analyzer_rounded_result_columns <- c("sel.missense", "sel.nonsense", "sel.both")
analyzer_result_column_labels <- c("cdd.x" = "cdd", "cdd.name.x" = "cdd.name")

data_dir = '../data/'
if(!file.exists(file.path(data_dir, 'cdd.tax.rda'))) data_dir = 'data/'
analyzer_resource_directory <- Sys.getenv(
  "DUST_RESOURCE_DIR",
  unset = file.path(data_dir, "data")
)

analyzer_resource_status <- reactiveVal("not_started")
analyzer_resource_state <- reactiveVal(NULL)

# Keep the Analyzer module self-contained. This avoids relying on the Explorer's
# table helper when the Analyzer is the first page opened in a new session.
analyzer_left_align_dt_options <- function(options = list()) {
  existing_defs <- options$columnDefs
  if (is.null(existing_defs)) existing_defs <- list()
  options$columnDefs <- c(
    list(list(targets = "_all", className = "dt-left")),
    existing_defs
  )
  options
}

analyzer_resource_files <- function() {
  if (!dir.exists(analyzer_resource_directory)) return(character(0))
  sort(list.files(
    analyzer_resource_directory,
    pattern = "\\.(rda|rdata)$",
    full.names = TRUE,
    ignore.case = TRUE
  ))
}

initialize_dust_analyzer <- function() {
  # script_file <- file.path("../R", "r-functions.dust.R")
  # analysis_env <- new.env(parent = globalenv())

  # if (!file.exists(script_file)) {
    # return(list(
      # env = analysis_env,
      # files = character(0),
      # objects = character(0),
      # core_error = paste("Missing DUST analysis script:", script_file),
      # plot_error = NULL
    # ))
  # }

  # source_error <- tryCatch({
    # sys.source(script_file, envir = analysis_env)
    # NULL
  # }, error = function(e) conditionMessage(e))

  # if (!is.null(source_error)) {
    # return(list(
      # env = analysis_env,
      # files = character(0),
      # objects = character(0),
      # core_error = paste("Could not source the DUST analysis code:", source_error),
      # plot_error = NULL
    # ))
  # }

  # if (!exists("dust", envir = analysis_env, inherits = FALSE) ||
      # !is.function(get("dust", envir = analysis_env, inherits = FALSE))) {
    # return(list(
      # env = analysis_env,
      # files = character(0),
      # objects = ls(analysis_env, all.names = TRUE),
      # core_error = "The analysis script does not define dust().",
      # plot_error = NULL
    # ))
  # }

  # resource_files <- analyzer_resource_files()
  # if (!length(resource_files)) {
    # return(list(
      # env = analysis_env,
      # files = character(0),
      # objects = ls(analysis_env, all.names = TRUE),
      # core_error = paste0(
        # "No .rda or .RData files were found in ", analyzer_resource_directory,
        # ". Add the DUST reference-data files and restart the app."
      # ),
      # plot_error = NULL
    # ))
  # }

  # loaded_names <- character(0)
  # load_error <- NULL
  # for (resource_file in resource_files) {
    # loaded <- tryCatch(
      # load(resource_file, envir = analysis_env),
      # error = function(e) e
    # )
    # if (inherits(loaded, "error")) {
      # load_error <- paste(
        # "Could not load", basename(resource_file), ":", conditionMessage(loaded)
      # )
      # break
    # }
    # loaded_names <- unique(c(loaded_names, loaded))
  # }

  # if (!is.null(load_error)) {
    # return(list(
      # env = analysis_env,
      # files = resource_files,
      # objects = loaded_names,
      # core_error = load_error,
      # plot_error = NULL
    # ))
  # }

  # object_exists <- function(name) exists(name, envir = analysis_env, inherits = FALSE)
  # missing_core <- analyzer_required_resource_objects[
    # !vapply(analyzer_required_resource_objects, object_exists, logical(1))
  # ]
  # missing_plot <- analyzer_plot_resource_objects[
    # !vapply(analyzer_plot_resource_objects, object_exists, logical(1))
  # ]

  # list(
    # env = analysis_env,
    # files = resource_files,
    # objects = loaded_names,
    # core_error = if (length(missing_core)) {
      # paste("DUST reference data are missing objects:", paste(missing_core, collapse = ", "))
    # } else {
      # NULL
    # },
    # plot_error = if (length(missing_plot)) {
      # paste(
        # "Mutation-distribution PDF generation requires:",
        # paste(missing_plot, collapse = ", ")
      # )
    # } else {
      # NULL
    # }
  # )
  
  list(
      env = new.env(parent = globalenv()),
      files = character(0),
      objects = character(0),
      core_error = NULL,
      plot_error = NULL
  )
}

load_dust_analyzer_resources <- function() {
  current_status <- isolate(analyzer_resource_status())
  current_state <- isolate(analyzer_resource_state())
  if (current_status %in% c("ready", "error") && !is.null(current_state)) {
    return(current_state)
  }

  analyzer_resource_status("loading")
  setup <- tryCatch(
    initialize_dust_analyzer(),
    error = function(e) list(
      env = new.env(parent = globalenv()),
      files = character(0),
      objects = character(0),
      core_error = paste("Could not initialize DUST resources:", conditionMessage(e)),
      plot_error = NULL
    )
  )
  analyzer_resource_state(setup)
  analyzer_resource_status(if (is.null(setup$core_error)) "ready" else "error")
  setup
}

sanitize_dust_prefix <- function(value) {
  value <- basename(as.character(value %||% "dust-analysis"))
  value <- sub("\\.gz$", "", value, ignore.case = TRUE)
  value <- sub("\\.(maf|txt|tsv|csv)$", "", value, ignore.case = TRUE)
  value <- gsub("[^A-Za-z0-9._-]+", "_", value)
  value <- gsub("^[._-]+|[._-]+$", "", value)
  if (!nzchar(value)) value <- "dust-analysis"
  substr(value, 1, 60)
}

safe_uploaded_basename <- function(value) {
  value <- basename(as.character(value %||% "uploaded.maf"))
  value <- gsub("[^A-Za-z0-9._-]+", "_", value)
  if (!nzchar(value)) "uploaded.maf" else substr(value, 1, 120)
}

inspect_uploaded_file <- function(path, uploaded_name, line_limit = 5000L) {
  is_gzip <- grepl("\\.gz$", uploaded_name, ignore.case = TRUE)
  connection <- if (is_gzip) gzfile(path, open = "rt") else file(path, open = "rt")
  on.exit(close(connection), add = TRUE)
  header <- readLines(connection, n = 1L, warn = FALSE)
  if (!length(header) || !nzchar(header)) stop("The uploaded file has no header row.")

  line_count <- 1L
  repeat {
    lines <- readLines(connection, n = 1000L, warn = FALSE)
    if (!length(lines)) break
    line_count <- line_count + length(lines)
    if (line_count >= line_limit) {
      stop(
        "The uploaded file contains at least ", line_limit,
        " lines. Online analysis is limited to input files with <5,000 lines."
      )
    }
  }

  list(
    columns = strsplit(header, "\t", fixed = TRUE)[[1]],
    line_count = line_count
  )
}

validate_dust_upload <- function(path, uploaded_name) {
  if (!file.exists(path)) stop("The uploaded file is no longer available. Please upload it again.")
  if (!grepl("\\.(maf|txt|tsv)(\\.gz)?$", uploaded_name, ignore.case = TRUE)) {
    stop("Upload a tab-delimited .maf, .txt, or .tsv file, optionally compressed with gzip.")
  }

  file_info <- inspect_uploaded_file(path, uploaded_name)
  missing <- setdiff(analyzer_required_input_columns, file_info$columns)
  if (length(missing)) {
    stop("The uploaded file is missing required columns: ", paste(missing, collapse = ", "))
  }
  invisible(file_info)
}

read_dust_result <- function(path) {
  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0) {
    return(data.frame())
  }
  tryCatch(
    read.delim(
      path,
      header = TRUE,
      sep = "\t",
      quote = "",
      check.names = FALSE,
      stringsAsFactors = FALSE
    ),
    error = function(e) data.frame(Message = paste("Could not read result table:", conditionMessage(e)))
  )
}

format_file_size <- function(bytes) {
  if (is.na(bytes)) return("NA")
  units <- c("B", "KB", "MB", "GB")
  value <- as.numeric(bytes)
  unit_index <- 1L
  while (value >= 1024 && unit_index < length(units)) {
    value <- value / 1024
    unit_index <- unit_index + 1L
  }
  paste0(format(round(value, 1), trim = TRUE, nsmall = if (unit_index == 1L) 0 else 1), " ", units[unit_index])
}

capture_dust_run <- function(
  analysis_env,
  input_file,
  output_folder,
  output_prefix,
  steps,
  n_sim,
  fp_cutoff_rate,
  count_cutoff_rate,
  missense_cutoff,
  truncating_cutoff,
  combined_cutoff,
  rare_mutation_cutoff,
  log_file
) {
  log_connection <- file(log_file, open = "wt")
  sink(log_connection, type = "output")
  sink(log_connection, type = "message")
  on.exit({
    try(sink(type = "message"), silent = TRUE)
    try(sink(type = "output"), silent = TRUE)
    try(close(log_connection), silent = TRUE)
  }, add = TRUE)

  # analysis_env$dust(
  DUST::dust(
    input.file.name = input_file,
    output.folder = output_folder,
    output.prefix = output_prefix,
    steps = steps,
    N.sim = n_sim,
    fp.cutoff.rate = fp_cutoff_rate,
    cnt.cutoff.rate = count_cutoff_rate,
    cnt.mis.cutoff = missense_cutoff,
    cnt.non.cutoff = truncating_cutoff,
    cnt.both.cutoff = combined_cutoff,
    rare.mut.cutoff = rare_mutation_cutoff
  )
  invisible(NULL)
}

# Capture the values directly from the browser when Run DUST is clicked.
# This prevents a recently edited numeric field from being read before its
# change event has reached the Shiny server.
analyzer_run_snapshot_js <- paste0(
  "(function(){",
  "var value=function(id){var el=document.getElementById(id);return el?el.value:null;};",
  "var checked=function(id){var el=document.getElementById(id);return el?el.checked:null;};",
  "Shiny.setInputValue('analyzer_run_request',{",
  "prefix:value('analyzer_prefix'),",
  "n_sim:value('analyzer_n_sim'),",
  "fpr:value('analyzer_fpr'),",
  "use_rate:checked('analyzer_use_rate'),",
  "count_rate:value('analyzer_count_rate'),",
  "min_missense:value('analyzer_min_missense'),",
  "min_truncating:value('analyzer_min_truncating'),",
  "min_combined:value('analyzer_min_combined'),",
  "rare_cutoff:value('analyzer_rare_cutoff'),",
  "create_plots:checked('analyzer_create_plots'),",
  "request_id:Date.now()",
  "},{priority:'event'});",
  "})();"
)

analyzer_ui <- function() {
  fluidRow(
    column(
      width = 4,
      div(
        class = "section-card analyzer-controls",
        h3("Run DUST"),
        p(
          class = "help-text",
          "Upload a tab-delimited, VEP/SnpEff-annotated somatic MAF file. Files may be gzip compressed."
        ),
        div(
          class = "alert alert-info analyzer-line-limit",
          strong("Online analysis is limited to input files with <5,000 lines.")
        ),
        fileInput(
          "analyzer_file",
          "Somatic mutation file",
          accept = c(".maf", ".maf.gz", ".txt", ".txt.gz", ".tsv", ".tsv.gz")
        ),
        downloadButton("download_analyzer_example", "Download example input", class = "btn-default"),
        tags$hr(),
        textInput("analyzer_prefix", "Output prefix", value = "dust-analysis"),
        numericInput("analyzer_n_sim", "Number of simulations", value = 1000, min = 10, max = 10000, step = 10),
        sliderInput("analyzer_fpr", "False-positive rate cutoff", min = 0, max = 1, value = 0.1, step = 0.01),
        checkboxInput("analyzer_use_rate", "Set minimum mutated-sample fraction", value = FALSE),
        conditionalPanel(
          condition = "input.analyzer_use_rate === true",
          sliderInput("analyzer_count_rate", "Min mutated-sample fraction", min = 0, max = 1, value = 0.05, step = 0.01)
        ),
        numericInput("analyzer_min_missense", "Min tumors with missense mutations", value = 6, min = 1, step = 1),
        numericInput("analyzer_min_truncating", "Min tumors with truncating mutations", value = 6, min = 1, step = 1),
        numericInput("analyzer_min_combined", "Min tumors with missense or truncating mutations", value = 6, min = 1, step = 1),
        numericInput("analyzer_rare_cutoff", "Rarely mutated gene cutoff", value = 3, min = 1, step = 1),
        checkboxInput("analyzer_create_plots", "Create mutation-distribution PDF", value = TRUE),
        actionButton(
          "run_analyzer",
          "Run DUST",
          class = "btn-primary btn-lg btn-block",
          onclick = analyzer_run_snapshot_js
        ),
        br(),
        p(class = "help-text", "Analysis time depends on cohort size and the number of simulations. Keep this browser window open while DUST is running."),
        tags$details(
          tags$summary("Required input columns"),
          tags$pre(class = "required-columns", paste(analyzer_required_input_columns, collapse = "\t")),
          p(class = "help-text", "FILTER is optional; when absent, all records are treated as PASS.")
        )
      )
    ),
    column(
      width = 8,
      uiOutput("analyzer_status"),
      uiOutput("analyzer_summary_cards"),
      div(
        class = "section-card",
        h3("Significant domain results"),
        p(class = "help-text", "This table displays the generated <prefix>.sig.region.txt file."),
        DTOutput("analyzer_results_table"),
        downloadButton("download_analyzer_results", "Download result table", class = "btn-success"),
        downloadButton("download_analyzer_bundle", "Download all outputs (.zip)", class = "btn-primary")
      ),
      div(
        class = "section-card",
        h3("Generated files"),
        DTOutput("analyzer_files_table")
      ),
      div(
        class = "section-card",
        tags$details(
          tags$summary(h3(class = "details-heading", "Analysis log")),
          verbatimTextOutput("analyzer_log", placeholder = TRUE),
          downloadButton("download_analyzer_log", "Download log", class = "btn-default")
        )
      )
    )
  )
}

analyzer_about_ui <- function() {
  fluidRow(
    column(
      width = 10,
      offset = 1,
      div(class = "section-card about-analyzer",
        h3("About DUST"),
        p(
          "DUST aggregates tumor somatic mutations by protein domains and ",
          "estimates selection coefficients on missense and protein-truncating ",
          "mutations in each domain."
        ),
        div(
          class = "alert alert-warning",
          strong("Online analysis limit: "),
          "The web app supports only MAF files with <5,000 lines."
        ),
        h3("Run larger datasets locally"),
        p(
          "For files with 5,000 or more lines, install DUST and run it on a ",
          "local machine."
        ),
        tags$a(
          href = "https://github.com/liliulab/DUST",
          target = "_blank",
          rel = "noopener noreferrer",
          class = "btn btn-success btn-lg",
          "Download and install DUST from GitHub"
        )
	  ),
	  div(class = "section-card", 
        h3("Input"),
        p(
          "DUST takes an input file in Mutation Annotation Format (MAF), such ",
          "as those available from the GDC Data Portal or those generated by ",
          "Variant Effect Predictor (VEP)."
        ),
        p(
          "It specifically uses information from the following columns in the input file: ",
		  "Tumor_Sample_Barcode, Chromosome, Start_Position, dbSNP_RS, Reference_Allele, Tumor_Seq_Allele2, ",
		  "FILTER, One_Consequence, Hugo_Symbol, Gene, Feature, ENSP, HGVSc, HGVSp_Short, ",
		  "Amino_acids, Codons, RefSeq, Entrez_Gene_Id, DOMAINS."
        )
	  ),
	  div(class = "section-card", 
        h3("Output"),
        p(
          "DUST produces several intermediate and final output files including:",
		  tags$ul(
		    tags$li(strong("<prefix>.outlier.txt: "), "hypo- or hyper-mutated samples regarded as outliers."), 
		    tags$li(strong("<prefix>.mut.filtered.txt: "), "protein-coding mutations that can be mapped unambiguiously to the DUST reference database."), 
		    tags$li(strong("<prefix>.error.txt: "), "mutations that cannot be mapped unambiguously to the DUST reference database."), 
		    tags$li(strong("<prefix>.mut.region.txt: "), "mutations mapped to NCBI CDD regions."), 
		    tags$li(strong("<prefix>.exp_seq.by_type.region.txt: "), "expected number of mutations in various genomic contexts."), 
		    tags$li(strong("<prefix>.selection.region.txt: "), "estimated selection coefficients for missense mutations and truncating mutations in each CDD region."), 
		    tags$li(strong("<prefix>.sig.regioin.txt: "), "regions under significant positive selection given user-specified thresholds."), 
		    tags$li(strong("<prefix>.sig.region.plot.pdf: "), "mutation distribution plots for regions under significant positive selection.")
		  )
		),
        p(
          "Online analysis generates additional two files:",
		  tags$ul(
		    tags$li(strong("<prefix>.run.parameter.txt: "), "parameters used in the current analysis run"), 
		    tags$li(strong("<prefix>.log.txt: "), "standard output is directed to this file during the analysis run.")
		  )
        )
      ),
	  div(class = "section-card", 
        h3("Cite DUST"),
        p(
		  "DUST manuscript is currently under review in MBE.",
		  br(),
		  "The preprint is available at ",
		  a(
          href = "https://www.biorxiv.org/content/10.64898/2026.05.31.729131v1",
          target = "_blank",
          rel = "noopener noreferrer",
          "bioRxiv",
		  ),
		  "."
		)
      )
    )
  )
}

analyzer_server <- function(input, output, session) {
  session_root <- tempfile(pattern = "dust-session-")
  dir.create(session_root, recursive = TRUE, showWarnings = FALSE)
  analyzer_state <- reactiveVal(NULL)

  session$onSessionEnded(function() {
    unlink(session_root, recursive = TRUE, force = TRUE)
  })

  observeEvent(input$analyzer_file, {
    req(input$analyzer_file$name)
    updateTextInput(
      session,
      "analyzer_prefix",
      value = sanitize_dust_prefix(input$analyzer_file$name)
    )
  })

  observeEvent(input$analyzer_run_request, {
    run_parameters <- input$analyzer_run_request

    required_run_parameter <- function(name) {
      value <- run_parameters[[name]]
      if (is.null(value) || !length(value) ||
          (is.character(value) && length(value) == 1L && !nzchar(value))) {
        stop(
          "Could not read the current value of Analyzer parameter '", name,
          "'. Refresh the page and try again."
        )
      }
      value
    }

    uploaded <- input$analyzer_file
    if (is.null(uploaded)) {
      analyzer_state(list(status = "error", error = "Upload a somatic mutation file before running DUST."))
      return()
    }

    result <- withProgress(
      message = "Be patient, the analysis may take several minutes.",
      detail = "Validating the uploaded file",
      value = 0,
      {
      tryCatch({
        incProgress(0.05, detail = "Validating input")
        validate_dust_upload(uploaded$datapath, uploaded$name)

        output_prefix <- sanitize_dust_prefix(required_run_parameter("prefix"))
        run_id <- paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", sprintf("%06d", sample.int(999999, 1)))
        run_directory <- file.path(session_root, run_id)
        dir.create(run_directory, recursive = TRUE, showWarnings = FALSE)

        uploaded_name <- safe_uploaded_basename(uploaded$name)
        input_copy <- file.path(run_directory, uploaded_name)
        if (!file.copy(uploaded$datapath, input_copy, overwrite = TRUE)) {
          stop("Could not copy the uploaded file into the analysis workspace.")
        }

        incProgress(0.12, detail = "Loading DUST reference data")
        setup <- load_dust_analyzer_resources()
        if (!is.null(setup$core_error)) stop(setup$core_error)
        create_plots <- isTRUE(required_run_parameter("create_plots"))
        if (create_plots && !is.null(setup$plot_error)) {
          stop(setup$plot_error, ". Uncheck PDF generation to run steps 1–6 without this object.")
        }

        n_sim <- as.integer(required_run_parameter("n_sim"))
        if (!is.finite(n_sim) || n_sim < 10 || n_sim > 10000) {
          stop("The number of simulations must be between 10 and 10,000.")
        }
        fp_rate <- as.numeric(required_run_parameter("fpr"))
        if (!is.finite(fp_rate) || fp_rate < 0 || fp_rate > 1) {
          stop("The false-positive rate cutoff must be between 0 and 1.")
        }
        use_count_rate <- isTRUE(required_run_parameter("use_rate"))
        count_rate <- if (use_count_rate) {
          as.numeric(required_run_parameter("count_rate"))
        } else {
          NULL
        }
        if (!is.null(count_rate) &&
            (!is.finite(count_rate) || count_rate < 0 || count_rate > 1)) {
          stop("The minimum mutated-sample fraction must be between 0 and 1.")
        }

        count_cutoffs <- c(
          missense = as.integer(required_run_parameter("min_missense")),
          truncating = as.integer(required_run_parameter("min_truncating")),
          combined = as.integer(required_run_parameter("min_combined")),
          rare = as.integer(required_run_parameter("rare_cutoff"))
        )
        if (any(!is.finite(count_cutoffs)) || any(count_cutoffs < 1)) {
          stop("All mutation-count cutoffs must be positive integers.")
        }

        log_file <- file.path(run_directory, paste0(output_prefix, ".log.txt"))
        steps <- if (create_plots) 1:8 else c(1:6, 8)
        parameter_file <- file.path(run_directory, paste0(output_prefix, ".run-parameters.txt"))
        writeLines(c(
          paste("Input file", uploaded_name, sep = "\t"),
          paste("Output prefix", output_prefix, sep = "\t"),
          paste("Run time (UTC)", format(Sys.time(), tz = "UTC", usetz = TRUE), sep = "\t"),
          paste("Steps", paste(steps, collapse = ","), sep = "\t"),
          paste("N.sim", n_sim, sep = "\t"),
          paste("fp.cutoff.rate", fp_rate, sep = "\t"),
          paste("cnt.cutoff.rate", if (is.null(count_rate)) "NULL" else count_rate, sep = "\t"),
          paste("cnt.mis.cutoff", count_cutoffs[["missense"]], sep = "\t"),
          paste("cnt.non.cutoff", count_cutoffs[["truncating"]], sep = "\t"),
          paste("cnt.both.cutoff", count_cutoffs[["combined"]], sep = "\t"),
          paste("rare.mut.cutoff", count_cutoffs[["rare"]], sep = "\t")
        ), parameter_file)

        incProgress(0.18, detail = "Processing mutations and estimating selection")
        capture_dust_run(
          analysis_env = setup$env,
          input_file = input_copy,
          output_folder = run_directory,
          output_prefix = output_prefix,
          steps = steps,
          n_sim = n_sim,
          fp_cutoff_rate = fp_rate,
          count_cutoff_rate = count_rate,
          missense_cutoff = count_cutoffs[["missense"]],
          truncating_cutoff = count_cutoffs[["truncating"]],
          combined_cutoff = count_cutoffs[["combined"]],
          rare_mutation_cutoff = count_cutoffs[["rare"]],
          log_file = log_file
        )

        incProgress(0.95, detail = "Preparing downloadable results")
        primary_file <- file.path(run_directory, paste0(output_prefix, ".sig.region.txt"))
        generated_files <- list.files(run_directory, full.names = TRUE, recursive = FALSE)
        generated_files <- setdiff(generated_files, input_copy)
        generated_files <- generated_files[file.info(generated_files)$isdir %in% FALSE]
        result_data <- read_dust_result(primary_file)
        log_text <- if (file.exists(log_file)) paste(readLines(log_file, warn = FALSE), collapse = "\n") else ""

        incProgress(1, detail = "Complete")
        list(
          status = "success",
          error = NULL,
          prefix = output_prefix,
          run_directory = run_directory,
          primary_file = primary_file,
          data = result_data,
          files = generated_files,
          log_file = log_file,
          log = log_text
        )
      }, error = function(e) {
        list(status = "error", error = conditionMessage(e))
      })
    })
    analyzer_state(result)
  })

  output$analyzer_status <- renderUI({
    state <- analyzer_state()
    if (is.null(state)) {
      return(div(class = "alert alert-info", "Upload a file and select Run DUST to begin."))
    }
    if (identical(state$status, "error")) {
      return(div(class = "alert alert-danger", strong("DUST analysis failed: "), state$error))
    }
    div(class = "alert alert-success", strong("DUST analysis completed. "), "Results are ready to review and download.")
  })

  output$analyzer_summary_cards <- renderUI({
    state <- analyzer_state()
    if (is.null(state) || !identical(state$status, "success")) return(NULL)
    result_count <- if (is.data.frame(state$data)) nrow(state$data) else 0
    domain_count <- if (is.data.frame(state$data) && "db_xref" %in% names(state$data)) {
      length(unique(stats::na.omit(state$data$db_xref)))
    } else {
      result_count
    }
    div(
      class = "row analyzer-summary",
      div(class = "col-sm-4", div(class = "metric-card", h4("Result rows"), h2(format(result_count, big.mark = ",")))),
      div(class = "col-sm-4", div(class = "metric-card", h4("Unique domains"), h2(format(domain_count, big.mark = ",")))),
      div(class = "col-sm-4", div(class = "metric-card", h4("Output files"), h2(length(state$files))))
    )
  })

  output$analyzer_results_table <- renderDT({
    state <- analyzer_state()
    if (is.null(state)) {
      return(datatable(data.frame(Message = "No analysis has been run."), rownames = FALSE, options = analyzer_left_align_dt_options(list(dom = "t"))))
    }
    if (!identical(state$status, "success")) {
      return(datatable(data.frame(Message = state$error), rownames = FALSE, options = analyzer_left_align_dt_options(list(dom = "t"))))
    }
    if (!is.data.frame(state$data) || !nrow(state$data)) {
      return(datatable(data.frame(Message = "DUST completed, but no domains passed the selected filters."), rownames = FALSE, options = analyzer_left_align_dt_options(list(dom = "t"))))
    }
    display_data <- state$data[, setdiff(names(state$data), analyzer_hidden_result_columns), drop = FALSE]
    for (source_name in names(analyzer_result_column_labels)) {
      if (source_name %in% names(display_data)) {
        names(display_data)[names(display_data) == source_name] <-
          unname(analyzer_result_column_labels[[source_name]])
      }
    }
    rounded_columns <- intersect(analyzer_rounded_result_columns, names(display_data))
    if (length(rounded_columns)) {
      display_data[rounded_columns] <- lapply(
        display_data[rounded_columns],
        function(x) suppressWarnings(as.numeric(as.character(x)))
      )
    }

    table <- datatable(
      display_data,
      rownames = FALSE,
      filter = "top",
      options = analyzer_left_align_dt_options(list(pageLength = 10, scrollX = TRUE, autoWidth = TRUE))
    )
    if (length(rounded_columns)) {
      table <- formatRound(table, rounded_columns, digits = 2)
    }
    formatStyle(table, names(display_data), textAlign = "left")
  })

  output$analyzer_files_table <- renderDT({
    state <- analyzer_state()
    if (is.null(state) || !identical(state$status, "success") || !length(state$files)) {
      return(datatable(data.frame(Message = "Generated files will appear here."), rownames = FALSE, options = analyzer_left_align_dt_options(list(dom = "t"))))
    }
    info <- file.info(state$files)
    file_table <- data.frame(
      File = basename(state$files),
      Size = vapply(info$size, format_file_size, character(1)),
      stringsAsFactors = FALSE
    )
    datatable(file_table, rownames = FALSE, options = analyzer_left_align_dt_options(list(dom = "t", paging = FALSE, ordering = FALSE, info = FALSE)))
  })

  output$analyzer_log <- renderText({
    state <- analyzer_state()
    if (is.null(state)) return("The DUST console log will appear after an analysis.")
    if (identical(state$status, "error")) return(state$error)
    if (!nzchar(state$log %||% "")) "DUST produced no console output." else state$log
  })

  output$download_analyzer_example <- downloadHandler(
    filename = function() "TCGA.CHOL.somatic.maf.gz",
    content = function(file) {
      example_file <- file.path("examples", "TCGA.CHOL.somatic.maf.gz")
      if (!file.exists(example_file)) stop("Example input file is not installed.")
      if (!file.copy(example_file, file, overwrite = TRUE)) stop("Could not prepare the example input file.")
    },
    contentType = "application/gzip"
  )

  output$download_analyzer_results <- downloadHandler(
    filename = function() {
      state <- analyzer_state()
      req(state, identical(state$status, "success"))
      paste0(state$prefix, ".sig.region.txt")
    },
    content = function(file) {
      state <- analyzer_state()
      req(state, identical(state$status, "success"), file.exists(state$primary_file))
      if (!file.copy(state$primary_file, file, overwrite = TRUE)) stop("Could not prepare the DUST result table.")
    },
    contentType = "text/tab-separated-values"
  )

  output$download_analyzer_log <- downloadHandler(
    filename = function() {
      state <- analyzer_state()
      req(state, identical(state$status, "success"))
      paste0(state$prefix, ".log.txt")
    },
    content = function(file) {
      state <- analyzer_state()
      req(state, identical(state$status, "success"), file.exists(state$log_file))
      if (!file.copy(state$log_file, file, overwrite = TRUE)) stop("Could not prepare the DUST log.")
    },
    contentType = "text/plain"
  )

  output$download_analyzer_bundle <- downloadHandler(
    filename = function() {
      state <- analyzer_state()
      req(state, identical(state$status, "success"))
      paste0(state$prefix, ".dust-results.zip")
    },
    content = function(file) {
      state <- analyzer_state()
      req(state, identical(state$status, "success"), length(state$files) > 0)
      zip::zipr(
        zipfile = file,
        files = basename(state$files),
        root = state$run_directory
      )
    },
    contentType = "application/zip"
  )
}
