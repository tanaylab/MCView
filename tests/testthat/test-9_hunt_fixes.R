test_that("a color that is not valid is refused", {
    expect_error(parse_cell_type_colors(tibble::tibble(cell_type = c("a", "b"), color = c("FF0000", "red"))), "not valid")
})

test_that("categories that look like numbers stay different cell types, also when read from a file", {
    file <- withr::local_tempfile(fileext = ".csv")
    writeLines(c("cell_type,color", "1.1,red", "1.10,blue", "01,green"), file)
    expect_equal(parse_cell_type_colors(file)$cell_type, c("1.1", "1.10", "01"))
})

test_that("metacells that the file of cell types lacks are imported without a cell type", {
    expect_warning(types <- parse_metacell_types(tibble::tibble(metacell = "a", cell_type = "T"), metacells = c("a", "b")), "missing from metacell types")
    expect_equal(types$metacell, c("a", "b"))
})

test_that("metadata with two rows for a metacell is refused", {
    expect_error(parse_metadata(data.frame(metacell = c("a", "a"), age = 1:2), c("a")), "more than once")
})

test_that("a cell without a value doesn't remove the value of its metacell", {
    cells <- data.frame(cell_id = c("x", "y", "z"), age = c(1, NA, NA))
    metadata <- cell_metadata_to_metacell(cells, data.frame(cell_id = c("x", "y", "z"), metacell = c("a", "a", "b")))
    expect_equal(metadata$age, c(1, NA))
})

test_that("categories of numbers are read back as categories", {
    dir <- withr::local_tempdir()
    fs::dir_create(fs::path(dir, "ds"))
    metadata <- tibble::tibble(metacell = c("1", "2"), cluster = c("0", "10"), batch = c("01", "1"), age = c(1.5, 2))
    serialize_shiny_data(metadata, "metadata", dataset = "ds", cache_dir = dir, flat = TRUE)
    expect_equal(as.data.frame(fread_ids(fs::path(dir, "ds", "metadata.tsv"))), as.data.frame(metadata))
})

test_that("the filter of the cell types is kept when the annotation changes, with the new cell types", {
    colors <- shiny::reactiveVal(tibble::tibble(cell_type = c("a", "b", "c"), color = "red"))
    dataset <- shiny::reactiveVal("d1")
    selected <- shiny::reactiveVal(NULL)
    shiny::testServer(function(input, output, session) follow_cell_types(selected, colors, dataset), {
        session$flushReact()
        expect_true(all(c("a", "b", "c") %in% selected()))
        selected(c("a", "b"))
        colors(tibble::tibble(cell_type = c("a", "c", "new"), color = "blue"))
        session$flushReact()
        expect_setequal(setdiff(selected(), "(Missing)"), c("a", "new"))
        dataset("d2")
        session$flushReact()
        expect_true("c" %in% selected())
    })
})

test_that("a second click acts only after another selection", {
    shiny::testServer(function(input, output, session) new_rows <- once_per_selection(input, "rows"), {
        session$setInputs(rows = 2)
        expect_true(new_rows())
        expect_false(new_rows())
        session$setInputs(rows = NULL)
        session$setInputs(rows = 2)
        expect_true(new_rows())
    })
})

test_that("the functions that the package calls exist", {
    skip_if_not_installed("codetools")
    ns <- asNamespace("MCView")
    missing <- purrr::map(ls(ns), function(name) {
        f <- get(name, ns)
        # (rv is a copy of shiny::reactiveValues)
        if (!is.function(f) || !identical(environment(f), ns) || name == "rv") {
            return(NULL)
        }
        purrr::discard(codetools::findGlobals(f, merge = FALSE)$functions, exists, envir = ns, mode = "function")
    }) %>%
        unlist() %>%
        unique()
    # := is of rlang, and the others of the metacell package, which import_dataset_metacell1() loads
    expect_equal(grep("^(:=|scdb_.*|mctnetwork_.*)$", missing, value = TRUE, invert = TRUE), character(0))
})
