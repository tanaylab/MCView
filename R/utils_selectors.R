cell_type_selector <- function(dataset, ns, id = "selected_cell_types", label = "Cell types", selected = NULL, cell_type_colors = NULL, metacell_types = NULL, apply_button = FALSE, apply_button_label = "Change cell types") {
    known <- NULL # the cell types of the last picker, and its dataset
    known_dataset <- NULL
    renderUI({
        if (is.null(cell_type_colors)) {
            colors <- NULL
        } else {
            colors <- cell_type_colors()
        }

        if (!is.null(metacell_types)) {
            colors <- colors %>% filter(cell_type %in% metacell_types()$cell_type)
        }

        cell_types_hex <- col2hex(get_cell_type_colors(dataset(), colors))
        cell_types <- names(get_cell_type_colors(dataset(), colors))
        ord <- cell_types_display_order(cell_types)
        cell_types_hex <- cell_types_hex[ord]
        cell_types <- cell_types[ord]

        if (!is.null(selected) && selected == "all") {
            selected <- cell_types
        }

        if ("(Missing)" %in% cell_types) {
            cell_types_hex <- c(cell_types_hex[cell_types != "(Missing)"], cell_types_hex[cell_types == "(Missing)"])
            cell_types <- c(cell_types[cell_types != "(Missing)"], "(Missing)")
        }

        # keep the filter when the annotation changes
        before <- isolate(getDefaultReactiveDomain()$input[[id]])
        if (!is.null(before) && identical(known_dataset, dataset())) {
            selected <- cell_types[cell_types %in% before | !(cell_types %in% known)]
        }
        known <<- cell_types
        known_dataset <<- dataset()

        picker <- cell_type_picker(ns(id), label, cell_types, cell_types_hex, selected = selected, header = if (apply_button) "Close this menu to apply")

        if (apply_button && is_new_look()) {
            # (applied when the menu of the picker is closed, see shown_cell_types())
            tagList(picker, uiOutput(ns("shown_cell_types_note")))
        } else if (apply_button) {
            tagList(picker, shiny::actionButton(ns("apply_cell_types"), apply_button_label, size = "sm"))
        } else {
            picker
        }
    })
}

# The cell types that are chosen in the picker are shown once its menu is closed: each change draws the plots again, and
# computes the correlations. Below the picker: whether some are not shown, with a link that shows them all.
shown_cell_types <- function(input, output, session, metacell_types, cell_type_colors, selected_cell_types) {
    types <- reactive(unique(cell_type_or_missing(metacell_types()$cell_type)))
    observeEvent(input$selected_cell_types_open, {
        req(!input$selected_cell_types_open)
        chosen <- input$selected_cell_types
        if (length(chosen) == 0) {
            showNotification("Select at least one cell type.", type = "warning")
            shinyWidgets::updatePickerInput(session, "selected_cell_types", selected = intersect(types(), selected_cell_types()))
        } else if (!setequal(intersect(chosen, types()), intersect(selected_cell_types(), types()))) {
            selected_cell_types(chosen)
        }
    })

    output$shown_cell_types_note <- renderUI({
        shown <- intersect(types(), selected_cell_types())
        req(length(shown) < length(types()))
        div(
            class = "mcv-side-note",
            glue("Shown: {length(shown)} of {length(types())} cell types."), actionLink(session$ns("show_all_cell_types"), "Show all")
        )
    })
    observeEvent(input$show_all_cell_types, {
        selected_cell_types(all_cell_types(cell_type_colors()))
        shinyWidgets::updatePickerInput(session, "selected_cell_types", selected = types())
    })
}

# A picker of several cell types, each with a dot of its color
# header: a line at the top of its menu (in the new look)
cell_type_picker <- function(input_id, label, cell_types, hex, selected = NULL, header = NULL) {
    new_look <- is_new_look()
    shinyWidgets::pickerInput(input_id, label,
        choices = cell_types,
        selected = selected,
        multiple = TRUE,
        options = c(
            list(
                `actions-box` = TRUE,
                # (below the picker there can be room for only a few of the cell types)
                `dropup-auto` = new_look,
                `live-search` = TRUE
            ),
            if (new_look) {
                # how many are chosen, and not the names of the first ones
                # window-padding: a menu above the picker ends below the header of the page
                list(`selected-text-format` = "count > 2", `count-selected-text` = "{0} of {1} chosen", `window-padding` = "[55,0,5,0]")
            },
            if (new_look && !is.null(header)) list(header = header)
        ),
        choicesOpt = list(
            style = paste0("color: ", hex, ";")
        )
    )
}

#' Like shinyWidgets::updateVirtualSelect(choices = gene_names_label(dataset, atlas), ...), but
#' the gene list (~400KB for 33K genes) is sent to the browser once per session and reused by
#' every gene selector (see inst/app/www/gene_choices.js). With `plain_names = TRUE` the
#' choices are shown as plain gene names, like choices = gene_names(dataset, atlas).
#'
#' @noRd
update_gene_select <- function(session, inputId, dataset, selected = NULL, label = NULL, atlas = FALSE, plain_names = FALSE) {
    # a gene of the config, or a default gene of the first dataset, that this dataset doesn't have
    if (length(selected) == 1 && !(selected %in% gene_names(dataset, atlas = atlas))) {
        selected <- choose_default_genes(dataset)[if (grepl("^y_axis", inputId)) 2 else 1]
    }
    key <- paste0(dataset, if (atlas) "_atlas")
    user_data <- session$userData
    genes <- NULL
    if (!(key %in% user_data$gene_choices_sent)) {
        genes <- gene_names_label(dataset, atlas = atlas)
    }
    if (!is.null(genes)) {
        # most labels are the gene name: send only the others, by their (0-based) index
        relabeled <- which(names(genes) != genes)
        labels <- as.list(stats::setNames(names(genes)[relabeled], relabeled - 1L))
        session$sendCustomMessage("mcview-gene-choices", list(key = key, genes = I(unname(genes)), labels = labels))
        user_data$gene_choices_sent <- c(user_data$gene_choices_sent, key)
    }
    session$sendCustomMessage("mcview-update-gene-select", purrr::compact(list(id = session$ns(inputId), key = key, value = selected, label = label, plain_names = if (plain_names) TRUE)))
}

gene_modules_selector <- function(dataset, gene_modules, ns, id, label = "Gene modules", selected = NULL, with_genes = TRUE) {
    renderUI({
        modules <- levels(gene_modules()$module)
        if (with_genes) {
            modules <- modules[modules %in% gene_modules()$module]
        }
        if (!is.null(selected) && selected == "all") {
            selected <- modules
        }

        shinyWidgets::pickerInput(ns(id), label,
            choices = modules,
            selected = selected,
            multiple = TRUE,
            options = list(`actions-box` = TRUE, `dropup-auto` = FALSE, `live-search` = TRUE)
        )
    })
}

colored_metacell_selector <- function(dataset, ns, id, label, metacell_colors, metacell_names, selected = NULL) {
    renderUI({
        req(metacell_colors())
        req(metacell_names())

        # add 'similar' annotation
        md <- get_mc_data(dataset(), "metadata")
        if (!is.null(md) && has_name(md, "similar")) {
            choices <- metacell_names()
            names(choices) <- ifelse(md$similar == "dissimilar", paste0(metacell_names(), " (dissimilar)"), metacell_names())
        } else {
            choices <- metacell_names()
        }

        cell_types_hex <- col2hex(metacell_colors())
        shinyWidgets::pickerInput(ns(id), label,
            choices = choices,
            selected = selected %||% config$selected_mc1 %||% metacell_names()[1],
            multiple = FALSE, options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE),
            choicesOpt = list(
                style = paste0("color: ", cell_types_hex, ";")
            )
        )
    })
}

metadata_selector <- function(dataset, ns, id = "selected_md", label = "Metadata", metadata_id = "metadata", selected = NULL, multiple = TRUE, additional_fields = c()) {
    renderUI({
        metadata <- get_mc_data(dataset(), metadata_id)
        req(metadata)
        metadata_fields <- c(additional_fields, colnames(metadata)[-1])
        shinyWidgets::virtualSelectInput(ns(id),
            label = label,
            choices = metadata_fields,
            selected = selected,
            multiple = multiple,
            showSelectedOptionsFirst = TRUE,
            search = TRUE,
            markSearchResults = TRUE
        )
    })
}


top_correlated_selector_multiple_genes <- function(input, output, session, dataset, ns, id, label, gene, action_id, action_label = "Add") {
    req(has_gg_mc_top_cor(project, dataset()))
    tagList(
        selectInput(
            ns(id),
            label,
            choices = c(get_top_cor_gene(dataset(), gene, type = "pos"), get_top_cor_gene(dataset(), gene, type = "neg")),
            selected = NULL,
            size = 10,
            selectize = FALSE,
            multiple = TRUE
        ),
        shinyWidgets::actionGroupButtons(ns(action_id), labels = action_label, size = "sm"),
        shiny::actionButton(
            inputId = ns(glue("genecards_{id}")), label = glue("{gene_site(dataset())$name}: {gene}"),
            size = "sm", onclick = glue("window.open('{gene_site(dataset())$url(gene)}')")
        )
    )
}

# The tooltip of the buttons below a list of correlated genes
top_correlated_buttons_help <- function(button_labels) {
    targets <- c(X = "the X axis", Y = "the Y axis", Color = "the color of the scatter plot", `2D` = "the color of the 2D projection")
    targets <- targets[intersect(button_labels, names(targets))]
    if (length(targets) == 0) {
        return("Show the gene selected in the list")
    }
    paste0("Show the gene selected in the list as: ", paste0(targets, " (", names(targets), ")", collapse = ", "))
}

top_correlated_selector <- function(gene_id, id, type_id, input, output, session, dataset, ns, button_labels = c("X", "Y", "Color", "2D"), ids = c("x", "y", "color", "proj2d"), gene_modules = NULL, metacell_types = NULL, selected_cell_types = NULL) {
    if (is.character(selected_cell_types)) {
        ct_id <- selected_cell_types
        selected_cell_types <- function() {
            input[[ct_id]]
        }
    }
    output[[glue("top_correlated_select_{id}")]] <- renderUI({
        gene_buttons <- if (identical(input[[type_id]], "Gene")) {
            gene <- input[[gene_id]]
            site <- gene_site(dataset())
            genecards <- shiny::actionButton(
                inputId = ns(glue("genecards_{id}")), label = if (is_new_look()) site$name else glue("{site$name}: {gene}"),
                size = "sm", onclick = glue("window.open('{site$url(gene)}')")
            )
            if (is_new_look()) div(class = "mcv-side-gene", strong(gene), gene_tab_links(gene, ns), genecards) else genecards
        }
        if (!is.null(input$show_correlations) && !input$show_correlations) {
            if (input[[type_id]] == "Gene") {
                gene <- input[[gene_id]]
                req(gene %in% gene_names(dataset()))
                return(gene_buttons)
            }
            req(input$show_correlations)
        }
        req(input[[type_id]] == "Gene" || input[[type_id]] == "Gene module" || input[[type_id]] == "Metadata")
        req(input[[gene_id]])

        metacell_filter <- NULL
        if (!is.null(selected_cell_types) &&
            length(selected_cell_types()) > 0 &&
            !is.null(metacell_types) &&
            length(setdiff(cell_type_or_missing(metacell_types()$cell_type), selected_cell_types())) > 0) {
            metacell_filter <- metacell_types()$metacell[cell_type_or_missing(metacell_types()$cell_type) %in% selected_cell_types()]
        }
        gene <- input[[gene_id]]
        data_vec <- NULL
        exclude <- NULL
        if (input[[type_id]] == "Gene") {
            req(gene %in% gene_names(dataset()))
        } else if (input[[type_id]] == "Gene module") {
            req(!is.null(gene_modules))
            req(gene %in% gene_modules()$module)
            data_vec <- log2(get_gene_module_egc(gene, dataset(), gene_modules()) + egc_epsilon)
            exclude <- gene_modules()$gene[gene_modules()$module == gene]
        } else {
            metadata <- get_mc_data(dataset(), "metadata")
            req(gene %in% colnames(metadata))
            req(is_numeric_field(metadata, gene))
            data_vec <- metadata[[gene]]
            names(data_vec) <- metadata$metacell
        }

        input_ids <- purrr::map_chr(
            ids,
            ~ {
                ns(glue("select_top_cor_{id}_{.x}"))
            }
        )

        si <- selectInput(
            ns(glue("selected_top_{id}")),
            glue("Top correlated to {gene}:"),
            choices = get_top_cor_gene(dataset(), gene, type = "both", data_vec = data_vec, exclude = exclude, metacell_filter = metacell_filter),
            selected = NULL,
            size = 10,
            selectize = FALSE
        )
        btn <- div(
            title = top_correlated_buttons_help(button_labels),
            shinyWidgets::actionGroupButtons(
                input_ids[1:length(button_labels)],
                labels = button_labels, size = "sm", fullwidth = FALSE
            )
        )

        if (input[[type_id]] == "Gene") {
            tagList(
                si,
                btn,
                gene_buttons
            )
        } else {
            tagList(
                si,
                btn
            )
        }
    })

    # each button shows the gene on the axis (or color) it is named after
    purrr::iwalk(
        c(axis = "axis", x = "x_axis", y = "y_axis", color = "color_by", proj2d = "color_proj", boxplot = "boxplot_axis"),
        ~ observeEvent(input[[glue("select_top_cor_{id}_{.y}")]], {
            select_axis_gene(session, input, .x, input[[glue("selected_top_{id}")]])
        })
    )
}

# Show a gene on an axis, also when the axis shows metadata or a gene module ("color_proj": the color of the 2D projection).
# type: what `gene` is, when it is not a gene, as in the buttons of the axis
select_axis_gene <- function(session, input, axis, gene, type = "Gene") {
    req(gene)
    if (axis == "color_proj") {
        shinyWidgets::updateVirtualSelect(session = session, inputId = "color_proj_gene", selected = gene)
        shinyWidgets::updatePrettyRadioButtons(session, "color_proj", selected = "Gene")
        return(invisible(NULL))
    }
    type_id <- glue("{axis}_type")
    if (identical(input[[type_id]], type)) {
        shinyWidgets::updateVirtualSelect(session = session, inputId = glue("{axis}_var"), selected = gene)
    } else {
        # render_axis_select_ui() selects it when it fills the axis with the choices of the type
        session$userData$axis_genes[[session$ns(axis)]] <- gene
        shinyWidgets::updatePrettyRadioButtons(session, type_id, selected = type)
    }
}

top_correlated_selectors <- function(input, output, session, dataset, metacell_types, ns, button_labels = c("X", "Y", "Color", "2D"), gene_modules = NULL, selected_cell_types = NULL) {
    top_correlated_selector("x_axis_var", "x_axis", "x_axis_type", input, output, session, dataset, ns, button_labels = button_labels, gene_modules = gene_modules, metacell_types = metacell_types, selected_cell_types = selected_cell_types)
    top_correlated_selector("y_axis_var", "y_axis", "y_axis_type", input, output, session, dataset, ns, button_labels = button_labels, gene_modules = gene_modules, metacell_types = metacell_types, selected_cell_types = selected_cell_types)
    top_correlated_selector("color_by_var", "color_by", "color_by_type", input, output, session, dataset, ns, button_labels = button_labels, gene_modules = gene_modules, metacell_types = metacell_types, selected_cell_types = selected_cell_types)
    top_correlated_selector("color_proj_gene", "color_proj", "color_proj", input, output, session, dataset, ns, button_labels = button_labels, gene_modules = gene_modules, metacell_types = metacell_types, selected_cell_types = selected_cell_types)
}

# Follow annotation edits: drop cell types that no longer exist from the filter, and add the new ones
follow_cell_types <- function(selected_cell_types, cell_type_colors, dataset) {
    known <- NULL
    known_dataset <- NULL
    observe({
        req(cell_type_colors())
        current <- all_cell_types(cell_type_colors())
        kept <- intersect(isolate(selected_cell_types()), current)
        selected_cell_types(if (length(kept) == 0 || !identical(known_dataset, dataset())) current else c(kept, setdiff(current, known)))
        known <<- current
        known_dataset <<- dataset()
    })
}

# TRUE once for each selection of rows in a table: a second click that comes before the table is drawn again would act on
# the rows that moved to the place of the selected ones
once_per_selection <- function(input, id) {
    used <- FALSE
    observeEvent(input[[id]], used <<- FALSE, ignoreNULL = FALSE, priority = 1)
    function() {
        first <- !used
        used <<- TRUE
        first
    }
}
