test_that("a large fitted dictionary adds grouped Share once, unless plots are explicit", {
  tr <- .ps_qb_text("en")
  select <- function(plots) {
    .ps_qb_plot_options(plots, NULL, FALSE, FALSE, FALSE, "en", tr, n_known = 51L)$plots
  }
  expect_identical(.ps_qb_recommended(9L, 50L), c("basic", "observed"))
  expect_identical(.ps_qb_recommended(10L, 51L), c("basic", "quadrants", "ledger"))
  expect_identical(select(NULL), c("basic", "ledger"))
  expect_identical(select("stack"), "stack")
  expect_identical(select(c("ledger", "stack", "ledger")), c("ledger", "stack"))
  expect_identical(select("all"), names(.ps_qb_choices("en")))
})

test_that("GSEA shows available CC ranks without changing the Activity default", {
  ids <- c("Unknown_X", "Unknown_Y", "Unknown_Z")
  ranks <- data.frame(pathway = rev(ids), cc_rank = c(NA, 1L, 5L))
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect, allow_cancel) {
      expect_identical(key, "gsea_title")
      expect_identical(preselect, paste("Unknown_X  [CC #5]", tr("gsea_default")))
      expect_identical(choices[2L], tr("gsea_all", 3L))
      expect_identical(choices[3:4], c("Unknown_Y  [CC #1]", "Unknown_Z"))
      if (allow_cancel) return(character())
      choices[3L]
    },
    .package = "PathwaySpectra"
  )
  en <- .ps_qb_text("en")
  zh <- .ps_qb_text("zh")
  expect_identical(.ps_qb_pick_gsea(ids, ranks, en, FALSE), ids[2L])
  expect_identical(.ps_qb_pick_gsea(ids, ranks, zh, FALSE), ids[2L])
  expect_length(.ps_qb_pick_gsea(ids, ranks, en, TRUE), 0L)
  expect_identical(.ps_qb_pick_gsea(ids[1L], NULL, en, FALSE), ids[1L])
})

test_that("GSEA allows selecting all modules and the annotation source in both languages", {
  ids <- c("Unknown_A", "Unknown_B")
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect, allow_cancel) {
      expect_identical(choices[1L], preselect)
      if (key == "gsea_sets_title") {
        expect_identical(choices, c(tr("fitted"), tr("go:bp")))
      }
      if (allow_cancel) return(character())
      choices[2L]
    },
    .package = "PathwaySpectra"
  )
  for (lang in c("en", "zh")) {
    tr <- .ps_qb_text(lang)
    expect_identical(.ps_qb_pick_gsea(ids, NULL, tr, FALSE), "all")
    expect_identical(.ps_qb_pick_gsea_sets(tr, FALSE), "go:bp")
    expect_length(.ps_qb_pick_gsea_sets(tr, TRUE), 0L)
  }
})

test_that("a retry needs confirmation in an interactive graphical session", {
  tr <- .ps_qb_text("en")
  prompt <- .ps_qb_prompt
  active <- graphics <- mac <- TRUE
  answer <- "yes"
  shown <- character()
  environment(prompt) <- list2env(list(
    interactive = function() active,
    .ps_qb_graphics_enabled = function() graphics,
    .ps_qb_mac = function() mac,
    .ps_qb_tk_up = function() FALSE,
    .ps_qb_native = function(tr, kind, title, text, optional) {
      shown <<- c(shown, text)
      if (is.null(answer)) stop("Dialog unavailable")
      answer
    }
  ), parent = environment(prompt))
  retry <- function() prompt(tr, tr("retry_input"), retry = TRUE)
  expect_true(retry())
  answer <- character()
  expect_false(retry())
  answer <- NULL
  expect_false(retry())

  answer <- "yes"
  active <- FALSE
  expect_false(retry())
  active <- TRUE
  graphics <- FALSE
  expect_false(retry())
  graphics <- TRUE
  mac <- FALSE
  expect_false(retry())
  expect_identical(shown, rep(tr("retry_input"), 3L))
})

test_that("skipped sample tests explain the reason in the report and guided dialog", {
  ids <- paste0("s", 1:6)
  recorded <- data.frame(sample_id = ids, patient_id = ids, row.names = ids)
  fit <- list(fit_type = "bulk", analysis_metadata = recorded)
  samples <- data.frame(Subject = rep(letters[1:3], 2), row.names = ids)
  pairs <- samples[c(1, 2, 4, 5), , drop = FALSE]
  testthat::local_mocked_bindings(
    .ps_qb_prompt = function(tr, text) shown <<- c(shown, text),
    .ps_qb_select = function(tr, key, choices, preselect, ...) preselect,
    .package = "PathwaySpectra"
  )
  choose <- function(meta, paired = FALSE, ask = TRUE) {
    .ps_qb_sample_test(tr, paired, fit, meta, "wilcoxon", TRUE, ask = ask,
                       report = function(text) notes <<- c(notes, text))
  }
  none <- list(test = "none", fdr = FALSE)
  for (lang in c("en", "zh")) {
    tr <- .ps_qb_text(lang)
    notes <- shown <- character()
    reasons <- c(tr("check_identity", "Subject"), tr("two_pairs"))
    expect_identical(choose(samples), none)
    expect_identical(choose(pairs, paired = TRUE), none)
    expect_identical(shown, reasons)
    expect_identical(notes, reasons)
    expect_identical(choose(samples, ask = FALSE), none)
    expect_identical(choose(pairs, paired = TRUE, ask = FALSE), none)
    expect_identical(choose(transform(samples, Subject = ids)),
                     list(test = "wilcoxon", fdr = TRUE, chosen = TRUE))
    expect_identical(notes, rep(reasons, 2L))
    expect_identical(shown, reasons)
  }
})

test_that("Mac grouping retries a blank entry and respects cancellation", {
  tr <- .ps_qb_text("en")
  replies <- list("  ", "0", character())
  attempt <- 0L
  testthat::local_mocked_bindings(
    .ps_qb_mac = function() TRUE,
    .ps_qb_native = function(tr, kind, title, initial, prompt) {
      attempt <<- attempt + 1L
      expect_identical(title, tr("enter_cutoff"))
      if (attempt == 2L) expect_match(prompt, tr("split_required"), fixed = TRUE)
      replies[[attempt]]
    }
  )
  expect_identical(.ps_qb_split_input(tr, "split_value"), 0)
  expect_error(.ps_qb_split_input(tr, "split_value"), "canceled")
})

test_that("both CC scopes are available in English and Chinese across menu backends", {
  testthat::local_mocked_bindings(
    .ps_qb_mac = function() backend == "mac",
    .ps_qb_graphics_enabled = function() backend == "tk",
    .ps_qb_tk_up = function() TRUE,
    .ps_qb_native = function(tr, kind, title, default, choices, required, ...) {
      expect_identical(kind, "choice")
      expect_identical(required, tr("selection_required"))
      expect_equal(default, 1L)
      expect_identical(choices, c(tr("known"), tr("known_unknown")))
      "2"
    },
    .ps_qb_tk_choice = function(tr, title, choices, preselect) {
      expect_identical(preselect, tr("known"))
      choices[2L]
    },
    .ps_qb_console_choice = function(tr, choices, preselect) {
      expect_identical(backend, "console")
      preselect
    },
    .package = "PathwaySpectra"
  )
  for (lang in c("en", "zh")) {
    tr <- .ps_qb_text(lang)
    expect_false(identical(tr("known"), tr("known_unknown")))
    all <- .ps_qb_plot_options("all", NULL, FALSE, FALSE, FALSE, lang, tr)
    expect_true("cc_rank" %in% all$plots)
    for (backend in c("console", "tk", "mac")) {
      choice <- suppressMessages(.ps_qb_select_value(
        tr, "cc_scope_title", c("known", "known_unknown"), "known"
      ))
      expect_identical(choice, if (backend == "console") "known" else "known_unknown")
    }
  }
})

test_that("old group labels remain available and numeric phenotypes use their own units", {
  meta <- data.frame(id = 1:4, group = c("a", "a", "b", "b"),
                     value = c("2", "NA", "", "-1.2"), bad = c("1", "2", "Inf", "4"))
  source <- "split_group"
  method <- "cutoff"
  offered <- list()
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect = NULL, ...) {
      offered[[key]] <<- choices
      switch(key, split_source = tr(source), split_method = tr(method), choices[1L])
    },
    .ps_qb_split_input = function(tr, key) {
      expect_identical(key, "split_value")
      -0.5
    },
    .package = "PathwaySpectra"
  )
  for (lang in c("en", "zh")) {
    tr <- .ps_qb_text(lang)
    source <- "split_group"
    expect_identical(.ps_qb_group_request(meta, "id", tr), list(
      group.by = "group", gene = NULL, phenotype = NULL, split_method = "tertiles", cutoff = NULL
    ))
    expect_identical(offered$group_title, names(meta)[-1])
    source <- "split_phenotype"
    expect_identical(.ps_qb_group_request(meta, "id", tr), list(
      group.by = NULL, gene = NULL, phenotype = "value", split_method = "cutoff", cutoff = -0.5
    ))
    expect_identical(offered$split_column, "value")
    expect_false(tr("detected") %in% offered$split_method)
  }
})

test_that("retrying a derived split offers genes and available numeric traits only", {
  meta <- data.frame(id = 1:4, group = c("A", "A", "B", "B"), age = 40:43)
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect = NULL, ...) {
      offered[[key]] <<- choices
      if (key == "split_source") {
        expect_identical(preselect, tr("split_gene"))
        return(tr("split_phenotype"))
      }
      choices[1L]
    },
    .ps_qb_split_input = function(tr, key) "G1",
    .package = "PathwaySpectra"
  )
  for (lang in c("en", "zh")) {
    tr <- .ps_qb_text(lang)
    offered <- list()
    trait <- .ps_qb_group_request(meta, "id", tr, derived_only = TRUE)
    expect_identical(offered$split_source, c(tr("split_gene"), tr("split_phenotype")))
    expect_identical(offered$split_column, "age")
    expect_identical(trait$phenotype, "age")
    expect_null(trait$group.by)

    offered <- list()
    gene <- .ps_qb_group_request(meta[c("id", "group")], "id", tr, derived_only = TRUE)
    expect_null(offered$split_source)
    expect_identical(gene$gene, "G1")
    expect_null(gene$group.by)
  }
})

test_that("retrying sample selection in the console keeps or replaces the exclusions", {
  tr <- .ps_qb_text("en")
  choose <- function(answer) {
    utils::capture.output(keep <- suppressMessages(.ps_qb_console_samples(
      c("A", "B", "C"), tr, read = \(prompt) answer, defaults = c(TRUE, FALSE, TRUE)
    )))
    keep
  }
  expect_identical(choose(""), c(TRUE, FALSE, TRUE))
  expect_identical(choose("1"), c(FALSE, TRUE, TRUE))
  expect_identical(choose("all"), rep(TRUE, 3L))
  expect_null(choose("0"))
})

test_that("ID-only metadata supports gene splits and limits detection to one gene", {
  meta <- data.frame(id = c("s1", "s2"), row.names = c("s1", "s2"))
  replies <- c("A,A", "A,", "Foxp3\uff0c ENSG000001.2  G3\tG4, G5", "A", "B", "Inf", "0")
  prompts <- character()
  methods <- character()
  method <- NULL
  score_menus <- 0L
  testthat::local_mocked_bindings(
    .ps_qb_graphics_enabled = function() TRUE,
    .ps_qb_tk_up = function() TRUE,
    .ps_qb_tk_split = function(tr, prompt, ...) {
      prompts <<- c(prompts, prompt)
      replies[[length(prompts)]]
    },
    .ps_qb_tk_choice = function(tr, title, choices, preselect) {
      if (title == tr("split_score")) {
        score_menus <<- score_menus + 1L
        expect_identical(choices, c(tr("mean_z"), tr("mean_expression")))
        return(preselect)
      }
      methods <<- choices
      if (is.null(method)) preselect else tr(method)
    },
    .ps_qb_tk_samples = function(labels, tr, defaults) {
      expect_identical(labels, meta$id)
      expect_identical(defaults, c(TRUE, TRUE))
      c(TRUE, FALSE)
    },
    .package = "PathwaySpectra"
  )
  tr <- .ps_qb_text("zh")
  expect_identical(.ps_qb_fit_samples(meta, NULL, tr), "s1")
  request <- suppressMessages(.ps_qb_group_request(meta, "id", tr))
  expect_identical(request, list(
    group.by = NULL, gene = c("Foxp3", "ENSG000001.2", "G3", "G4", "G5"),
    phenotype = NULL, split_method = "tertiles", cutoff = NULL, score_method = "mean_z"
  ))
  expect_identical(methods, c(tr("tertiles"), tr("median"), tr("quartiles"), tr("cutoff")))
  method <- "detected"
  request <- suppressMessages(.ps_qb_group_request(meta, "id", tr))
  expect_true(tr("detected") %in% methods)
  expect_identical(request$split_method, "detected")
  expect_false("score_method" %in% names(request))
  method <- "cutoff"
  request <- suppressMessages(.ps_qb_group_request(meta, "id", tr))
  expect_identical(request$cutoff, 0)
  expect_identical(score_menus, 1L)
  expect_match(prompts[6L], "log2(CPM + 1)", fixed = TRUE)
  expect_match(prompts[7L], tr("split_bad_value"), fixed = TRUE)
})

test_that("multi-gene cutoffs use the selected score units in both languages", {
  meta <- data.frame(id = 1:4, Group = c("A", "A", "B", "B"))
  offered <- list()
  testthat::local_mocked_bindings(
    .ps_qb_select = function(tr, key, choices, preselect = NULL, ...) {
      offered[[key]] <<- choices
      switch(key, split_source = tr("split_gene"), split_score = tr(score),
             split_method = tr("cutoff"))
    },
    .ps_qb_split_input = function(tr, key) {
      if (key == "split_ids") return(c("G1", "G2"))
      expect_identical(key, paste0("split_", score, "_value"))
      expect_match(tr(key), if (score == "mean_z") "Z" else "log2", fixed = TRUE)
      if (score == "mean_z") -0.5 else 2.1
    },
    .package = "PathwaySpectra"
  )
  for (lang in c("zh", "en")) {
    tr <- .ps_qb_text(lang)
    for (score in c("mean_expression", "mean_z")) {
      request <- .ps_qb_group_request(meta, "id", tr)
      expect_identical(offered$split_source, c(tr("split_group"), tr("split_gene")))
      expect_false(tr("detected") %in% offered$split_method)
      expect_identical(request$score_method, score)
      expect_identical(request$cutoff, if (score == "mean_z") -0.5 else 2.1)
    }
  }
})

test_that("split cancellation is distinct from a failed Tk dialog", {
  tr <- .ps_qb_text("en")
  result <- FALSE
  testthat::local_mocked_bindings(
    .ps_qb_graphics_enabled = function() TRUE,
    .ps_qb_tk_up = function() TRUE,
    .ps_qb_tk_split = function(tr, prompt, confirm = FALSE, title = NULL) {
      if (is.null(result)) stop("No Tk")
      if (confirm) result else character()
    },
    .ps_qb_tk_choice = function(...) stop("No Tk"),
    .ps_qb_console_choice = function(tr, choices, preselect) choices[1L],
    .package = "PathwaySpectra"
  )
  expect_error(.ps_qb_confirm_split(tr, "Review"), "canceled")
  expect_error(.ps_qb_split_input(tr, "split_ids", function(...) "B"), "canceled")
  result <- TRUE
  expect_true(.ps_qb_confirm_split(tr, "Review"))
  result <- NULL
  expect_message(accepted <- .ps_qb_confirm_split(tr, "Review"), "Review")
  expect_true(accepted)
  expect_message(value <- .ps_qb_split_input(tr, "split_value", function(...) "-2.5"),
                 "phenotype")
  expect_identical(value, -2.5)
  expect_error(suppressMessages(.ps_qb_split_input(tr, "split_ids", function(...) "")),
               "canceled")
})
