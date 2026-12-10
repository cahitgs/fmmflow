# fmmflow Shiny app: interactive factor mixture workflow.
# Launched via fmmflow::run_fmm_app(); shiny and DT are required (checked in
# the launcher), haven is optional (.sav upload), bslib optional (theme).

library(shiny)
suppressPackageStartupMessages({
  library(fmmflow)
  library(ggplot2)
})

have_haven <- requireNamespace("haven", quietly = TRUE)
options(shiny.maxRequestSize = 100 * 1024^2)

app_theme <- if (requireNamespace("bslib", quietly = TRUE)) {
  bslib::bs_theme(version = 5, bootswatch = "flatly", primary = "#2c6e91")
} else {
  NULL
}

preset_choices <- c(
  "FMA (factor mixture, class-specific intercepts)" = "fma",
  "FMM-1 (invariant measurement, class-specific factor means)" = "fmm1",
  "FMM-2 (FMM-1 + class-specific factor variances)" = "fmm2",
  "FMM-3 (class-specific intercepts, equal residual variances)" = "fmm3",
  "FMM-4 (class-specific loadings and intercepts)" = "fmm4",
  "LPA (latent profile analysis, no factor)" = "lpa"
)

num_round <- function(df, digits = 2) {
  num <- vapply(df, is.numeric, logical(1)) & !names(df) %in% c("k", "npar")
  df[num] <- lapply(df[num], round, digits = digits)
  df
}

ui <- navbarPage(
  title = "fmmflow",
  id = "nav",
  theme = app_theme,

  tabPanel(
    "1. Data",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        radioButtons("data_source", "Data source",
                     c("Demo dataset (fmm_sim)" = "demo",
                       "Upload a file" = "upload")),
        conditionalPanel(
          "input.data_source == 'upload'",
          fileInput("file", "CSV or SPSS (.sav) file",
                    accept = c(".csv", ".txt", ".sav")),
          conditionalPanel(
            "output.is_csv",
            checkboxInput("header", "First row contains column names", TRUE),
            radioButtons("sep", "Column separator", inline = TRUE,
                         c("Comma" = ",", "Semicolon" = ";", "Tab" = "\t")),
            radioButtons("dec", "Decimal mark", inline = TRUE,
                         c("Dot" = ".", "Comma" = ","))
          )
        ),
        selectInput("indicators", "Indicator variables (numeric, pick 2+)",
                    choices = NULL, multiple = TRUE),
        helpText("Continuous indicators of the latent classes / common ",
                 "factor. ID variables and grouping variables should not ",
                 "be selected.")
      ),
      mainPanel(
        width = 8,
        h4(textOutput("data_info")),
        DT::DTOutput("data_preview"),
        h4("Data check"),
        verbatimTextOutput("check_out", placeholder = TRUE)
      )
    )
  ),

  tabPanel(
    "2. Model & fit",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        selectInput("preset", "Model preset", preset_choices, selected = "fma"),
        radioButtons("residuals", "Residual variances", inline = TRUE,
                     c("Class-specific" = "varying", "Equal" = "equal")),
        sliderInput("classes", "Class counts to fit (k)", min = 1, max = 8,
                    value = c(1, 4), step = 1),
        checkboxInput("with_lpa", "Also fit an LPA baseline for comparison",
                      TRUE),
        numericInput("n_initial", "Random starts (initial stage)", 100,
                     min = 1, max = 2000),
        numericInput("n_final", "Random starts (final stage)", 10,
                     min = 1, max = 200),
        numericInput("seed", "Seed", 1, min = 1, max = 1e6),
        radioButtons("na_action", "Missing data", inline = TRUE,
                     c("FIML" = "fiml", "Listwise" = "listwise")),
        actionButton("fit", "Fit models", class = "btn-primary btn-lg"),
        helpText("Runtime grows with k, starts, and sample size. A ",
                 "solution counts as replicated when at least three ",
                 "random final-stage starts reach the best loglikelihood; for ",
                 "final reporting use generous starts (e.g. 200/20) and ",
                 "check the replicated and admissible columns of the ",
                 "results table.")
      ),
      mainPanel(
        width = 8,
        h4("Run log"),
        verbatimTextOutput("run_log", placeholder = TRUE)
      )
    )
  ),

  tabPanel(
    "3. Results",
    conditionalPanel(
      "output.has_run",
      fluidRow(
        column(3, selectInput("res_k", "Inspect k =", choices = NULL)),
        column(3, checkboxInput("std_profiles", "Standardized profiles",
                                FALSE))
      ),
      tabsetPanel(
        tabPanel(
          "Fit table",
          br(),
          DT::DTOutput("fit_table"),
          br(),
          downloadButton("dl_table", "Download CSV")
        ),
        tabPanel(
          "IC plot",
          br(),
          checkboxGroupInput("ic_criteria", NULL, inline = TRUE,
                             choices = c("AIC", "BIC", "aBIC", "CAIC", "AWE"),
                             selected = c("AIC", "BIC", "aBIC")),
          plotOutput("ic_plot", height = 420),
          downloadButton("dl_ic", "Download PNG")
        ),
        tabPanel(
          "Profiles",
          br(),
          plotOutput("profile_plot", height = 420),
          downloadButton("dl_profiles", "Download PNG")
        ),
        tabPanel(
          "Entropy",
          br(),
          plotOutput("entropy_plot", height = 420)
        ),
        tabPanel(
          "Classification",
          br(),
          h5("Class proportions and average posterior probability"),
          DT::DTOutput("class_quality"),
          h5("Classified data (first 200 rows)"),
          DT::DTOutput("augment_preview"),
          br(),
          downloadButton("dl_augment", "Download classified data (CSV)")
        ),
        tabPanel(
          "Model summary",
          br(),
          verbatimTextOutput("model_summary")
        )
      )
    ),
    conditionalPanel(
      "!output.has_run",
      br(),
      p("No results yet - fit models on the previous tab.")
    )
  ),

  tabPanel(
    "4. BLRT",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        numericInput("blrt_nboot", "Bootstrap replicates", 19, min = 5,
                     max = 999),
        numericInput("blrt_initial", "Starts per bootstrap fit (initial stage)",
                     40, min = 1, max = 500),
        numericInput("blrt_final", "Starts per bootstrap fit (final stage)",
                     8, min = 1, max = 100),
        numericInput("blrt_seed", "Seed", 1, min = 1, max = 1e6),
        actionButton("run_blrt", "Run BLRT", class = "btn-warning"),
        helpText("Parametric bootstrapped LRT of k vs k - 1 for every ",
                 "consecutive pair in the fitted run. Each replicate refits ",
                 "two mixture models: this is slow. 99 replicates are enough ",
                 "to explore; use 499 or 999 for a final report. A bootstrap draw whose fits are not ",
                 "replicated is refitted with doubled starts; draws that ",
                 "stay unreplicated are counted in the table. The test is ",
                 "informative only when both observed solutions are ",
                 "replicated and admissible. With class-specific residual ",
                 "variances and more classes than the data support they ",
                 "usually are not; if equal residual variances are tenable, ",
                 "the number of classes can be tested with them.")
      ),
      mainPanel(
        width = 8,
        DT::DTOutput("blrt_table"),
        verbatimTextOutput("blrt_note", placeholder = TRUE)
      )
    )
  ),

  tabPanel(
    "About",
    br(),
    p(strong(paste0("fmmflow ",
                    as.character(utils::packageVersion("fmmflow"))))),
    p("A complete factor mixture model workflow on OpenMx: data checking, ",
      "LPA/FMM presets, Mplus-style multiple random starts, class ",
      "enumeration, information criteria, entropy and classification ",
      "diagnostics, bootstrapped LRT, and posterior classification."),
    p("Estimation is maximum likelihood: an EM search over many random ",
      "starts, and a final pass of the OpenMx optimizer at the best solution. ",
      "Two standard errors are reported for every parameter: the ",
      "maximum-likelihood one and a robust (sandwich) one, the estimator ",
      "that Mplus reports under ESTIMATOR = MLR."),
    p("See the package vignette for the methodology: ",
      code('vignette("fmmflow-workflow")'))
  )
)

server <- function(input, output, session) {
  rv <- reactiveValues(run = NULL, lpa = NULL, blrt = NULL,
                       log = "Ready.", blrt_note = "")

  output$is_csv <- reactive({
    !is.null(input$file) &&
      tolower(tools::file_ext(input$file$name)) %in% c("csv", "txt")
  })
  outputOptions(output, "is_csv", suspendWhenHidden = FALSE)

  data_loaded <- reactive({
    if (input$data_source == "demo") {
      return(fmm_sim)
    }
    req(input$file)
    ext <- tolower(tools::file_ext(input$file$name))
    tryCatch({
      if (ext == "sav") {
        if (!have_haven) {
          stop("Reading .sav needs the 'haven' package: install.packages(\"haven\")")
        }
        as.data.frame(haven::zap_labels(haven::read_sav(input$file$datapath)))
      } else {
        utils::read.csv(input$file$datapath, header = input$header,
                        sep = input$sep, dec = input$dec,
                        check.names = FALSE, fileEncoding = "UTF-8-BOM")
      }
    }, error = function(e) {
      showNotification(paste("Could not read file:", conditionMessage(e)),
                       type = "error", duration = 10)
      NULL
    })
  })

  observe({
    d <- data_loaded()
    if (is.null(d)) {
      updateSelectInput(session, "indicators", choices = character(0))
      return()
    }
    num_cols <- names(d)[vapply(d, is.numeric, logical(1))]
    keep <- intersect(isolate(input$indicators), num_cols)
    default <- if (length(keep)) {
      keep
    } else if (identical(isolate(input$data_source), "demo")) {
      paste0("y", 1:6)
    } else {
      character(0)
    }
    updateSelectInput(session, "indicators", choices = num_cols,
                      selected = default)
  })

  output$data_info <- renderText({
    d <- data_loaded()
    if (is.null(d)) return("No data loaded.")
    sprintf("%d rows x %d columns, %d numeric", nrow(d), ncol(d),
            sum(vapply(d, is.numeric, logical(1))))
  })

  output$data_preview <- DT::renderDT({
    d <- data_loaded()
    req(d)
    DT::datatable(utils::head(d, 15), options = list(scrollX = TRUE,
                                                     pageLength = 5),
                  rownames = FALSE)
  })

  check_obj <- reactive({
    d <- data_loaded()
    req(d, length(input$indicators) >= 2)
    tryCatch(
      list(ok = TRUE,
           chk = withCallingHandlers(
             check_fmm_data(d, input$indicators),
             warning = function(w) invokeRestart("muffleWarning"))),
      error = function(e) list(ok = FALSE, msg = conditionMessage(e))
    )
  })

  output$check_out <- renderPrint({
    d <- data_loaded()
    if (is.null(d)) {
      cat("Load data to run the check.")
      return(invisible())
    }
    if (length(input$indicators) < 2) {
      cat("Select at least two numeric indicators.")
      return(invisible())
    }
    co <- check_obj()
    if (!co$ok) cat("Problem:", co$msg) else print(co$chk)
  })

  observeEvent(input$fit, {
    d <- data_loaded()
    if (is.null(d) || length(input$indicators) < 2) {
      showNotification("Load data and select at least two indicators first.",
                       type = "error")
      return()
    }
    co <- check_obj()
    if (!co$ok) {
      showNotification(paste("Data check failed:", co$msg), type = "error",
                       duration = 10)
      return()
    }
    ks <- seq(input$classes[1], input$classes[2])
    st <- tryCatch(
      fmm_starts(n_initial = input$n_initial, n_final = input$n_final,
                 seed = input$seed),
      error = function(e) e)
    if (inherits(st, "error")) {
      showNotification(
        paste("Invalid random-starts settings:", conditionMessage(st),
              "Check that both start counts and the seed are filled in and",
              "that final-stage starts do not exceed initial-stage starts."),
        type = "error", duration = 12)
      return()
    }
    fit_lpa_too <- isTRUE(input$with_lpa) && input$preset != "lpa"
    total_steps <- length(ks) * (1L + fit_lpa_too)
    rv$run <- NULL; rv$lpa <- NULL; rv$blrt <- NULL
    rv$log <- sprintf("Fitting %s for k = %s (starts %d/%d, seed %d)...",
                      input$preset, paste(ks, collapse = ", "),
                      input$n_initial, input$n_final, input$seed)

    res <- withProgress(message = "Estimating mixture models", value = 0, {
      step_cb <- function(offset) {
        function(step, total, label) {
          setProgress((offset + step - 1) / total_steps,
                      detail = paste(if (offset) "LPA baseline," else "",
                                     label))
        }
      }
      main <- tryCatch(
        fit_fmm(d, input$indicators, classes = ks, model = input$preset,
                residuals = input$residuals, starts = st,
                na_action = input$na_action, verbose = FALSE,
                progress = step_cb(0L)),
        error = function(e) e)
      lpa <- NULL
      if (fit_lpa_too && !inherits(main, "error")) {
        lpa <- tryCatch(
          fit_fmm(d, input$indicators, classes = ks, model = "lpa",
                  residuals = "varying", starts = st,
                  na_action = input$na_action, verbose = FALSE,
                  progress = step_cb(length(ks))),
          error = function(e) NULL)
      }
      list(main = main, lpa = lpa)
    })

    if (inherits(res$main, "error")) {
      rv$log <- paste("Estimation failed:", conditionMessage(res$main))
      showNotification(rv$log, type = "error", duration = 12)
      return()
    }
    rv$run <- res$main
    rv$lpa <- res$lpa
    tab <- rv$run$table
    rv$log <- paste(
      c(sprintf("Done. %s fitted for k = %s.", rv$run$model,
                paste(tab$k, collapse = ", ")),
        if (length(rv$run$failed)) {
          sprintf("Failed: k = %s.", paste(rv$run$failed, collapse = ", "))
        },
        sprintf("Best BIC at k = %d.", tab$k[which.min(tab$BIC)]),
        if (any(!tab$converged)) {
          sprintf("Warning: the optimizer did not converge for k = %s.",
                  paste(tab$k[!tab$converged], collapse = ", "))
        },
        if (any(!tab$replicated)) {
          sprintf("Warning: best loglikelihood not replicated for k = %s - increase starts.",
                  paste(tab$k[!tab$replicated], collapse = ", "))
        },
        if (any(!tab$admissible)) {
          sprintf("Warning: solution not admissible for k = %s - see the warnings column.",
                  paste(tab$k[!tab$admissible], collapse = ", "))
        },
        if (!is.null(rv$lpa)) "LPA baseline fitted for comparison."),
      collapse = "\n")
    updateSelectInput(session, "res_k",
                      choices = tab$k, selected = tab$k[which.min(tab$BIC)])
    updateNavbarPage(session, "nav", "3. Results")
  })

  output$run_log <- renderText(rv$log)

  output$has_run <- reactive(!is.null(rv$run))
  outputOptions(output, "has_run", suspendWhenHidden = FALSE)

  sel_fit <- reactive({
    req(rv$run, input$res_k)
    rv$run$fits[[paste0("k", input$res_k)]]
  })

  full_table <- reactive({
    req(rv$run)
    if (!is.null(rv$lpa)) fit_table(list(rv$run, rv$lpa)) else rv$run$table
  })

  output$fit_table <- DT::renderDT({
    # nowrap: a long entry in the warnings column must not stretch its row
    DT::datatable(num_round(full_table()), class = "display nowrap",
                  options = list(scrollX = TRUE, pageLength = 20),
                  rownames = FALSE)
  })
  output$dl_table <- downloadHandler(
    filename = function() "fmmflow_fit_table.csv",
    content = function(file) utils::write.csv(full_table(), file,
                                              row.names = FALSE)
  )

  ic_plot_obj <- reactive({
    req(rv$run, length(input$ic_criteria) >= 1)
    plot_ic(rv$run, criteria = input$ic_criteria)
  })
  output$ic_plot <- renderPlot(ic_plot_obj())
  output$dl_ic <- downloadHandler(
    filename = function() "fmmflow_ic.png",
    content = function(file) ggsave(file, ic_plot_obj(), width = 8,
                                    height = 5, dpi = 150)
  )

  profile_plot_obj <- reactive({
    plot_profiles(sel_fit(), standardized = isTRUE(input$std_profiles))
  })
  output$profile_plot <- renderPlot(profile_plot_obj())
  output$dl_profiles <- downloadHandler(
    filename = function() sprintf("fmmflow_profiles_k%s.png", input$res_k),
    content = function(file) ggsave(file, profile_plot_obj(), width = 8,
                                    height = 5, dpi = 150)
  )

  output$entropy_plot <- renderPlot({
    req(rv$run)
    plot_entropy(rv$run)
  })

  output$class_quality <- DT::renderDT({
    f <- sel_fit()
    tab <- data.frame(
      class = paste0("class", seq_len(f$k)),
      proportion = round(f$weights, 3),
      n_assigned = as.integer(tabulate(f$assignment, f$k)),
      avg_posterior = round(f$avg_posterior, 3)
    )
    DT::datatable(tab, options = list(dom = "t"), rownames = FALSE)
  })

  output$augment_preview <- DT::renderDT({
    aug <- fmm_augment(sel_fit())
    aug[vapply(aug, is.numeric, logical(1))] <-
      lapply(aug[vapply(aug, is.numeric, logical(1))], round, 3)
    DT::datatable(utils::head(aug, 200),
                  options = list(scrollX = TRUE, pageLength = 10),
                  rownames = FALSE)
  })
  output$dl_augment <- downloadHandler(
    filename = function() sprintf("fmmflow_classified_k%s.csv", input$res_k),
    content = function(file) utils::write.csv(fmm_augment(sel_fit()), file,
                                              row.names = FALSE)
  )

  output$model_summary <- renderPrint({
    summary(sel_fit())
  })

  observeEvent(input$run_blrt, {
    if (is.null(rv$run)) {
      showNotification("Fit models first (tab 2).", type = "error")
      return()
    }
    ks <- vapply(rv$run$fits, `[[`, integer(1), "k")
    if (!any(ks >= 2 & (ks - 1) %in% ks)) {
      showNotification("BLRT needs at least one consecutive k, k-1 pair.",
                       type = "error")
      return()
    }
    rv$blrt_note <- "Running..."
    # blrt() warns when a test should not be taken at face value (an observed
    # solution that is not replicated or not admissible; sensitivity values
    # of p that disagree). The warnings are collected and shown under the table.
    warned <- character(0)
    rv$blrt <- withProgress(
      message = "Bootstrapped LRT (this is slow)", value = 0.3, {
        tryCatch(
          withCallingHandlers(
            blrt(rv$run, n_boot = input$blrt_nboot, seed = input$blrt_seed,
                 verbose = FALSE,
                 starts = fmm_starts(input$blrt_initial, input$blrt_final)),
            warning = function(w) {
              warned <<- c(warned, conditionMessage(w))
              invokeRestart("muffleWarning")
            }),
          error = function(e) e)
      })
    if (inherits(rv$blrt, "error")) {
      rv$blrt_note <- paste("BLRT failed:", conditionMessage(rv$blrt))
      rv$blrt <- NULL
    } else {
      rv$blrt_note <- paste(c(
        sprintf("p = (1 + #bootstrap T >= observed T) / (n used + 1); %d replicates requested.",
                input$blrt_nboot),
        "n_nonreplicated: draws in which a model was not replicated after refitting.",
        "n_inadmissible: draws in which the larger model had a variance at its bound or an empty class.",
        "p_lower, p_upper: sensitivity values, not bounds: p if every unreplicated",
        "draw is moved by refit_gain_max, the largest change in T that a refit",
        "produced. T_boot_max: largest bootstrap T.",
        if (length(warned)) c("", "Warnings:", paste0("  - ", unique(warned)))),
        collapse = "\n")
    }
  })

  output$blrt_table <- DT::renderDT({
    req(rv$blrt)
    DT::datatable(num_round(as.data.frame(rv$blrt), 3),
                  options = list(dom = "t", scrollX = TRUE), rownames = FALSE)
  })
  output$blrt_note <- renderText(rv$blrt_note)
}

shinyApp(ui, server)
