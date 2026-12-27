# a copy as it comes back from the browser
through_browser <- function(kept) {
    json <- utils::getFromNamespace("toJSON", "shiny")(kept)
    jsonlite::fromJSON(json, simplifyVector = FALSE)
}

kept_copy <- function(edits, dataset = "toy") {
    kept <- changes_to_keep(edits, edits_state(edits), edits_state(project_edits(dataset)))
    through_browser(c(kept, id_metacells = metacells_id(dataset)))
}

# the edits of a user: NK renamed, a new type first, mc1 without a type, and gene modules changed
toy_edits <- function() {
    edits <- project_edits("toy")
    edits$metacell_types$cell_type[edits$metacell_types$cell_type == "NK"] <- "NK <1 & 2>"
    edits$metacell_types$cell_type[1:3] <- c("(Missing)", "new", "new")
    edits$cell_type_colors <- tibble(cell_type = c("new", "T", "NK <1 & 2>", "B"), color = c("#123456", "#FF0000", "#00FF00", "#AAAAAA"), order = 1:4)
    edits$gene_modules <- tibble(gene = c("g9", "g2", "g3", "g4"), module = factor(c("m1", "m1", "m2", "m2"), levels = c("m1", "empty", "m2")))
    edits
}

local_kept_app <- function(env = parent.frame()) {
    local_toy_app(env = env)
    local_mocked_bindings(gene_names = function(...) paste0("g", 1:60), dataset_metacell_names = function(...) paste0("mc", 1:30), .env = env)
}

test_that("a copy restores exactly what the user changed", {
    local_kept_app()
    project <- project_edits("toy")
    expect_null(changes_to_keep(project, edits_state(project), edits_state(project)))

    edits <- toy_edits()
    res <- restore_kept_changes(kept_copy(edits), "toy")
    expect_identical(edits_state(res$edits), edits_state(edits))
    expect_identical(as.character(res$edits$gene_modules$gene), as.character(edits$gene_modules$gene))
    expect_match(res$restored[1], "^13 metacells")
    expect_match(res$restored[3], "^2 changed gene modules")
    expect_length(res$problems, 0)

    # one metacell and one gene (a JSON array of one), or no modules left
    edits <- project
    edits$metacell_types$cell_type[5] <- "T"
    edits$gene_modules <- tibble(gene = "g1", module = factor("m1"))
    expect_identical(edits_state(restore_kept_changes(kept_copy(edits), "toy")$edits), edits_state(edits))
    edits$gene_modules <- edits$gene_modules[0, ] %>% mutate(module = factor(module, levels = character(0)))
    expect_identical(edits_state(restore_kept_changes(kept_copy(edits), "toy")$edits), edits_state(edits))
})

test_that("a copy is not applied to data that changed since", {
    local_kept_app()
    project <- project_edits("toy")
    kept <- kept_copy(toy_edits())

    # another annotation of the same metacells: the project's changes are kept
    mc_data$toy$metacell_types$cell_type[1:2] <<- "T"
    mc_data$toy$cell_type_colors$color[1] <<- "#ABCDEF"
    res <- restore_kept_changes(kept, "toy")
    expect_equal(res$edits$metacell_types$cell_type, c("T", "T", "new", rep("B", 7), rep("NK <1 & 2>", 10), rep("T", 10)))
    expect_equal(res$edits$cell_type_colors$cell_type, c("T", "NK", "B", "new", "NK <1 & 2>"))
    expect_equal(res$edits$cell_type_colors$color[c(1, 4)], c("#ABCDEF", "#123456"))
    expect_match(res$problems[1], "^2 metacells are not restored")

    # other gene modules in the project, and fewer genes
    mc_data$toy$gene_modules$module <<- "other"
    local_mocked_bindings(gene_names = function(...) paste0("g", 1:8))
    res <- restore_kept_changes(kept, "toy")
    expect_equal(as.character(res$edits$gene_modules$gene), c("g2", "g3", "g4"))
    expect_match(res$restored[2], "instead of those of the project")
    expect_match(res$problems, "^1 genes", all = FALSE)

    # metacells with the same names and other cells
    mc_data$toy$mc_sum <<- mc_data$toy$mc_sum + 1
    res <- restore_kept_changes(kept, "toy")
    expect_equal(res$edits$metacell_types$cell_type, project_edits("toy")$metacell_types$cell_type)
    expect_match(res$problems[1], "other metacells")
})

test_that("changes that the project already has are not offered", {
    local_kept_app()
    edits <- project_edits("toy")
    edits$metacell_types$cell_type[1:2] <- "T"
    copy <- list(when = "now", datasets = list(toy = kept_copy(edits)))
    expect_true(read_kept_copy(copy, "toy")$can_restore)
    mc_data$toy$metacell_types$cell_type[1:2] <<- "T"
    expect_null(read_kept_copy(copy, "toy"))

    # a dataset that was removed
    res <- read_kept_copy(list(when = "now", datasets = list(gone = copy$datasets$toy)), "toy")
    expect_false(res$can_restore)
    expect_match(as.character(res$description), "gone: The dataset is not in the project")
})

test_that("a copy that is not valid is refused, and names are escaped", {
    local_kept_app()
    kept <- kept_copy(toy_edits())
    refused <- function(...) {
        kept[...names()] <- list(...)
        expect_error(restore_kept_changes(kept, "toy"))
    }
    refused(cell_types = list(name = list("a"), color = list("red;} body {display:none")))
    refused(cell_types = list(name = list("a", "a"), color = list("red", "red")))
    refused(cell_types = list(name = list("a"), color = list("red", "red")))
    refused(cell_types = list(name = list("<img src=x onerror=alert(1)>"), color = list("red")))
    refused(cell_types = list(name = list(strrep("a", 2000)), color = list("red")))
    refused(cell_types = "a")
    refused(annotation = list(list(from = "B", to = "T", metacells = list("not a metacell"))))
    refused(annotation = list(list(from = "B", to = list("T", "B"), metacells = list("mc1"))))
    refused(annotation = list(list(from = "B", to = "T", metacells = list(1, list(2)))))
    refused(annotation = 5)
    refused(gene_modules = list(list(name = "a", genes = list("g1")), list(name = "b", genes = list("g1"))))
    refused(gene_modules = "a")

    description <- as.character(read_kept_copy(list(when = "<b>now</b>", datasets = list(toy = kept)), "toy")$description)
    expect_match(description, "&lt;b&gt;now", fixed = TRUE)
})

test_that("Restore and Discard", {
    local_kept_app()
    edits <- toy_edits()
    valid <- list(id = "p1", when = "now", datasets = list(toy = kept_copy(edits)))
    messages <- new.env()
    restored <- new.env()
    local_mocked_bindings(showModal = function(ui, ...) assign("modal", as.character(ui), envir = messages), removeModal = function(...) assign("modal", NULL, envir = messages), showNotification = function(...) NULL)
    messenger <- list(sendCustomMessage = function(type, message) assign(type, message, envir = messages))
    server <- function(input, output, session) {
        kept_changes_reactives(input, messenger, "toy", function(dataset, edits) assign(dataset, edits, envir = restored))
    }
    testServer(server, {
        # nothing valid: no question
        session$setInputs(kept_changes = "a")
        session$setInputs(kept_changes = list(copies = list(5)))
        expect_null(messages$modal)
        # a copy with a name that isn't accepted can only be discarded
        html <- kept_copy(edits)
        html$cell_types$name[[1]] <- "CD3<low, ratio=2>"
        session$setInputs(kept_changes = list(copies = list(list(id = "p0", when = "now", datasets = list(toy = html)))))
        expect_match(messages$modal, "can't be read")
        expect_no_match(messages$modal, "restore_kept_changes")
        session$setInputs(discard_kept_changes = 1)
        expect_equal(messages$`mcview-forget-changes`, "p0")
        # discard one of two, and restore the other
        session$setInputs(kept_changes = list(copies = list(valid, utils::modifyList(valid, list(id = "p2")))))
        expect_match(messages$modal, "Choose one of the copies")
        session$setInputs(kept_copy = "p2", discard_kept_changes = 2)
        expect_equal(messages$`mcview-forget-changes`, "p2")
        expect_no_match(messages$modal, "Choose one of the copies")
        session$setInputs(restore_kept_changes = 1)
        expect_equal(messages$`mcview-restored-changes`, "p1")
        expect_identical(edits_state(restored$toy), edits_state(edits))
    })
})

test_that("the browser gets a copy of the changes, until they are downloaded", {
    local_kept_app()
    initial <- project_edits("toy")
    metacell_types <- reactiveVal(initial$metacell_types)
    cell_type_colors <- reactiveVal(initial$cell_type_colors)
    gene_modules <- reactiveVal(initial$gene_modules %>% mutate(module = factor(module)))
    globals <- reactiveValues()
    copy <- NULL
    messenger <- list(sendCustomMessage = function(type, message) if (type == "mcview-keep-changes") copy <<- message)
    set_restored <- NULL
    server <- function(input, output, session) {
        set_restored <<- unsaved_changes_reactives(reactive("toy"), messenger, metacell_types, cell_type_colors, gene_modules, globals)
    }
    testServer(server, {
        session$flushReact()
        session$elapse(1000)
        expect_null(copy)
        metacell_types(toy_edits()$metacell_types)
        session$flushReact()
        expect_null(copy)
        session$elapse(1000)
        expect_identical(through_browser(copy$toy), kept_copy(list(metacell_types = metacell_types(), cell_type_colors = cell_type_colors(), gene_modules = gene_modules())))
        globals$downloaded("annotation")
        expect_false(copy)

        # changes that were restored in a dataset that is not shown
        mc_data$other <<- mc_data$toy
        set_restored("other", toy_edits())
        session$flushReact()
        session$elapse(1000)
        expect_named(copy, "other")
    })
})

test_that("Undo of Annotate goes back to the annotation before a restore, and shows the restored cell types", {
    app <- local_toy_app()
    app$globals$restored <- NULL
    test_annotate(app, {
        session$flushReact()
        before <- as.character(metacell_types()$cell_type)
        selected_cell_types("T")
        edits <- toy_edits()
        metacell_types(edits$metacell_types)
        cell_type_colors(edits$cell_type_colors)
        globals$restored <- 1
        session$flushReact()
        expect_setequal(selected_cell_types(), c("T", "B", "new", "NK <1 & 2>", "(Missing)"))
        session$setInputs(undo_annotation = 1)
        expect_equal(as.character(metacell_types()$cell_type), before)
    })
})

test_that("projects with the default About text of 0.2.69 show the current one", {
    expect_true("b0a3eb62b8a6ec3533c0f9a13f6338e5" %in% previous_default_about)
    expect_false(unname(tools::md5sum(app_sys("default-config", "about.Rmd"))) %in% previous_default_about)
})
