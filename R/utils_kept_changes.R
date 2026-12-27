# The changes of the annotation and of the gene modules that were not downloaded are kept in the browser of the user
# (localStorage, see inst/app/www/unsaved_changes.js), and the app asks whether to restore them when it is opened
# again. Every open page has a copy of its own. The copy of a dataset has:
#   annotation: the changed metacells, by their cell type in the project (from) and the new one (to)
#   cell_types: all the names and colors, in their order, if they are not the project's
#   gene_modules: all the modules, in their order, if they are not the project's
#   id_metacells, id_cell_types, id_gene_modules: of the project's data, to know that it changed since

# The annotation and the gene modules of the project
project_edits <- function(dataset) {
    cell_type_colors <- get_cell_type_data(dataset)
    metacell_types <- get_metacell_types_data(dataset)
    gene_modules <- get_mc_data(dataset, "gene_modules")

    if (!is.null(gene_modules)) {
        gene_modules <- gene_modules %>%
            filter(gene %in% gene_names(dataset)) %>%
            mutate(gene = as.character(gene))
    }

    # remove metacell color column if exists
    metacell_types$mc_col <- NULL

    # add cell type color from initial cell type annotation
    metacell_types <- metacell_types %>%
        left_join(cell_type_colors %>% select(cell_type, mc_col = color), by = "cell_type")

    list(metacell_types = metacell_types, cell_type_colors = cell_type_colors, gene_modules = gene_modules)
}

# What is compared in order to know if something was changed
edits_state <- function(edits) {
    module <- edits$gene_modules$module
    if (!is.factor(module)) {
        module <- factor(as.character(module))
    }
    list(
        annotation = stats::setNames(as.character(edits$metacell_types$cell_type), edits$metacell_types$metacell),
        cell_types = list(as.character(edits$cell_type_colors$cell_type), as.character(edits$cell_type_colors$color)),
        gene_modules = split(as.character(edits$gene_modules$gene), module) %>% purrr::map(sort)
    )
}

# (of one string: the hash of a vector can depend on how R stores it)
state_id <- function(...) {
    rlang::hash(paste(enc2utf8(as.character(c(...))), collapse = "\n"))
}

gene_modules_id <- function(gene_modules) {
    state_id(rep(names(gene_modules), lengths(gene_modules)), unlist(gene_modules), names(gene_modules))
}

# The number of UMIs tells apart the metacells of two imports that have the same names (e.g. 0, 1, 2, ...)
metacells_id <- function(dataset) {
    state_id(dataset_metacell_names(dataset), round(get_mc_data(dataset, "mc_sum") %||% 0))
}

# The copy of the changes of a dataset (NULL: no changes). state and project are results of edits_state().
changes_to_keep <- function(edits, state, project) {
    kept <- list()
    metacells <- names(state$annotation)
    to <- cell_type_or_missing(state$annotation)
    from <- cell_type_or_missing(project$annotation[metacells])
    changed <- to != from
    if (any(changed)) {
        kept$annotation <- tibble(metacell = metacells[changed], from = from[changed], to = to[changed]) %>%
            group_by(from, to) %>%
            summarise(metacells = list(I(metacell)), .groups = "drop") %>%
            purrr::pmap(list)
    }
    if (!identical(state$cell_types, project$cell_types)) {
        kept$cell_types <- list(name = I(state$cell_types[[1]]), color = I(state$cell_types[[2]] %>% tidyr::replace_na("")))
    }
    if (!identical(state$gene_modules, project$gene_modules)) {
        # (the genes of a module in the order that the user sees)
        kept$gene_modules <- split(as.character(edits$gene_modules$gene), edits$gene_modules$module) %>%
            purrr::imap(~ list(name = .y, genes = I(.x))) %>%
            unname()
    }
    if (length(kept) == 0) {
        return(NULL)
    }
    kept$id_cell_types <- state_id(unlist(project$cell_types))
    kept$id_gene_modules <- gene_modules_id(project$gene_modules)
    kept
}

# Strings of a copy. The copy comes from the browser, so nothing in it is assumed: what isn't valid is an error.
# (Also names with HTML that can run code, e.g. <img onerror=...>: some of the selectors don't escape them.)
kept_strings <- function(x, n = NULL) {
    x <- unname(unlist(x)) %||% character(0)
    if (!is.character(x) || anyNA(x) || !all(validUTF8(x)) || any(nchar(x) > 1000) ||
        any(grepl("<[a-z][^>]*=|<script", x, ignore.case = TRUE)) || length(x) != (n %||% length(x))) {
        stop("not a valid copy")
    }
    x
}

kept_names <- function(x, n = NULL) {
    x <- kept_strings(x, n)
    if (any(!nzchar(trimws(x))) || anyDuplicated(x) > 0) {
        stop("not a valid copy")
    }
    x
}

# Apply the copy of a dataset to the data of the project. Returns the annotation and gene modules to restore, and
# descriptions of what is restored and of what can't be.
restore_kept_changes <- function(kept, dataset) {
    edits <- project_edits(dataset)
    project <- edits_state(edits)
    restored <- character(0)
    problems <- character(0)

    if (!is.null(kept$annotation) || !is.null(kept$cell_types)) {
        if (!identical(kept_strings(kept$id_metacells), metacells_id(dataset))) {
            problems <- "The annotation can't be restored: it is of other metacells than those that the project has now."
        } else {
            annotation <- restore_kept_annotation(kept, edits, project)
            edits[c("metacell_types", "cell_type_colors")] <- annotation$edits
            restored <- annotation$restored
            problems <- annotation$problems
        }
    }

    if (!is.null(kept$gene_modules)) {
        names <- kept_names(purrr::map(kept$gene_modules, "name"), length(kept$gene_modules))
        genes <- purrr::map(kept$gene_modules, ~ kept_strings(.x$genes))
        gene_modules <- tibble(gene = as.character(unlist(genes)), module = factor(rep(names, lengths(genes)), levels = names))
        kept_names(gene_modules$gene)
        unknown <- !(gene_modules$gene %in% gene_names(dataset))
        if (any(unknown) && all(unknown)) {
            problems <- c(problems, "The gene modules can't be restored: their genes are not in the project.")
        } else {
            edits$gene_modules <- gene_modules[!unknown, ]
            modules <- edits_state(edits)$gene_modules
            if (!identical(modules, project$gene_modules)) {
                all_names <- union(names(modules), names(project$gene_modules))
                n <- sum(!purrr::map_lgl(all_names, ~ identical(modules[[.x]], project$gene_modules[[.x]])))
                same_project <- identical(kept_strings(kept$id_gene_modules), gene_modules_id(project$gene_modules))
                restored <- c(restored, if (same_project) {
                    glue("{n} changed gene modules")
                } else {
                    glue("{length(modules)} gene modules, instead of those of the project, which changed since")
                })
            }
            if (any(unknown)) {
                problems <- c(problems, glue("{sum(unknown)} genes of the gene modules are not in the project."))
            }
        }
    }
    list(edits = edits, restored = as.character(restored), problems = as.character(problems))
}

# The annotation part, when the metacells are the same. If the annotation of the project changed since, its changes
# are kept: only metacells that still have the cell type that the user changed are restored.
restore_kept_annotation <- function(kept, edits, project) {
    restored <- character(0)
    problems <- character(0)
    metacell_types <- edits$metacell_types
    colors <- edits$cell_type_colors

    kept_colors <- NULL
    if (!is.null(kept$cell_types)) {
        name <- kept_names(kept$cell_types$name)
        color <- kept_strings(kept$cell_types$color, length(name))
        if ("(Missing)" %in% name) {
            stop("not a valid copy")
        }
        color[color == ""] <- NA
        grDevices::col2rgb(color) # an error if one is not a color
        kept_colors <- tibble(cell_type = name, color = color, order = seq_along(name))
    }

    changes <- purrr::map(kept$annotation, ~ tibble(metacell = kept_strings(.x$metacells), from = kept_strings(.x$from, 1), to = kept_names(.x$to, 1))) %>%
        bind_rows()
    if (nrow(changes) > 0) {
        rows <- match(kept_names(changes$metacell), metacell_types$metacell)
        if (anyNA(rows)) {
            stop("not a valid copy")
        }
        current <- cell_type_or_missing(metacell_types$cell_type[rows])
        differ <- current != changes$to
        ok <- differ & current == changes$from & changes$to %in% c(colors$cell_type, kept_colors$cell_type, "(Missing)")
        metacell_types$cell_type[rows[ok]] <- changes$to[ok]
        if (any(ok)) {
            restored <- c(restored, glue("{sum(ok)} metacells with another cell type"))
        }
        if (any(differ & !ok)) {
            problems <- c(problems, glue("{sum(differ & !ok)} metacells are not restored: their annotation in the project changed since."))
        }
    }

    if (!is.null(kept_colors) && !identical(list(kept_colors$cell_type, kept_colors$color), project$cell_types)) {
        if (identical(kept_strings(kept$id_cell_types), state_id(unlist(project$cell_types)))) {
            # (a metacell that wasn't restored can have a cell type that the user removed)
            colors <- add_used_cell_types(kept_colors, metacell_types, colors)
            restored <- c(restored, "A changed list of cell types (names, colors or order)")
        } else {
            colors <- add_used_cell_types(colors, metacell_types, kept_colors)
            problems <- c(problems, "The list of cell types in the project changed since: its names, colors and order are used, with the new cell types of the restored metacells.")
        }
    }
    list(edits = list(metacell_types, colors), restored = restored, problems = problems)
}

# Ask whether to restore the changes that were kept in the browser. restore(dataset, edits) sets the annotation and
# gene modules of a dataset.
kept_changes_reactives <- function(input, session, datasets, restore) {
    copies <- list()

    # (the name tells apart apps that run at the same address at other times, e.g. on localhost)
    session$sendCustomMessage("mcview-find-changes", basename(project))

    forget <- function(id) {
        copies[[id]] <<- NULL
        session$sendCustomMessage("mcview-forget-changes", id)
    }

    show_copies <- function() {
        if (length(copies) == 0) {
            return(removeModal())
        }
        ids <- names(copies)
        can_restore <- any(purrr::map_lgl(copies, "can_restore"))
        showModal(modalDialog(
            title = if (can_restore) "Restore your changes?" else "Changes that can't be restored",
            p("Changes of the annotation or of the gene modules that were not downloaded were kept in this browser:"),
            if (length(ids) == 1) {
                copies[[1]]$description
            } else {
                radioButtons("kept_copy", "Choose one of the copies. The others are kept.", choiceNames = unname(purrr::map(copies, "description")), choiceValues = ids, width = "100%")
            },
            footer = tagList(
                modalButton("Not now"),
                actionButton("discard_kept_changes", "Discard"),
                if (can_restore) actionButton("restore_kept_changes", "Restore", class = "btn-primary")
            )
        ))
    }

    observeEvent(input$kept_changes, {
        req(is.list(input$kept_changes))
        purrr::walk(input$kept_changes$copies, function(copy) {
            # a copy that isn't valid can only be discarded
            tryCatch(
                {
                    id <- kept_names(copy$id, 1)
                    copies[[id]] <<- tryCatch(read_kept_copy(copy, datasets), error = function(e) {
                        list(edits = list(), can_restore = FALSE, description = p("A copy that can't be read, e.g. because of a name with HTML code."))
                    })
                    if (is.null(copies[[id]])) {
                        forget(id)
                    }
                },
                error = function(e) NULL
            )
        })
        if (length(copies) > 0) {
            show_copies()
        }
    })

    chosen_copy <- function() {
        id <- if (length(copies) == 1) names(copies) else input$kept_copy
        req(isTRUE(id %in% names(copies)))
        id
    }

    observeEvent(input$discard_kept_changes, {
        forget(chosen_copy())
        show_copies()
    })

    observeEvent(input$restore_kept_changes, {
        id <- chosen_copy()
        if (!copies[[id]]$can_restore) {
            showNotification("This copy can't be restored", type = "warning")
            req(FALSE)
        }
        purrr::iwalk(copies[[id]]$edits, ~ restore(.y, .x))
        copies <<- list()
        removeModal()
        # the browser removes the copy after this session has one
        session$sendCustomMessage("mcview-restored-changes", id)
        showNotification("Your changes were restored. Download them to keep them.", type = "message")
    })
}

# What to do with a copy: the edits of its datasets, and a description. NULL if there is nothing to restore,
# i.e. the project already has the changes.
read_kept_copy <- function(copy, datasets) {
    names <- kept_names(names(copy$datasets), length(copy$datasets))
    known <- intersect(names, datasets)
    results <- purrr::map(rlang::set_names(known), ~ restore_kept_changes(copy$datasets[[.x]], .x))
    lines <- purrr::map(results, ~ c(.x$restored, .x$problems))
    lines <- c(lines, purrr::map(rlang::set_names(setdiff(names, datasets)), ~"The dataset is not in the project any more."))
    lines <- lines[lengths(lines) > 0]
    if (length(lines) == 0) {
        return(NULL)
    }
    if (length(datasets) > 1 || length(names) > length(known)) {
        lines <- purrr::imap(lines, ~ paste0(.y, ": ", .x))
    }
    edits <- purrr::keep(results, ~ length(.x$restored) > 0) %>% purrr::map("edits")
    list(
        edits = edits,
        can_restore = length(edits) > 0,
        description = tagList(tags$strong(kept_names(copy$when, 1)), tags$ul(purrr::map(unname(unlist(lines)), tags$li)))
    )
}
