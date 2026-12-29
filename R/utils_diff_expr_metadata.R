# Diff. Expression by metadata: the metacells of a category of a categorical metadata field (category A) against those of
# another category (category B), or of all the others, optionally only of some cell types. The categories are chosen in
# input$metacell1 and input$metacell2, as metacells and cell types are in the other modes.

all_other_categories <- "(all the others)" # not a category

project_has_metadata <- function() {
    # (mc_data: only once the project is loaded)
    any(purrr::map_lgl(names(get0("mc_data", envir = globalenv())), has_metadata))
}

# The category of each of the metacells, NA when it has none
metacell_categories <- function(dataset, field, metacells) {
    metadata <- get_mc_data(dataset, "metadata")
    categories <- as.character(metadata[[field]])[match(metacells, as.character(metadata$metacell))]
    categories[categories %in% c("", "(Missing)")] <- NA
    categories
}

field_categories <- function(dataset, field) {
    natural_sort_cell_types(unique(stats::na.omit(metacell_categories(dataset, field, get_mc_data(dataset, "metadata")$metacell))))
}

# What each side is, in the axes, the table and the names of its files, e.g. "condition: treated (NK)"
metadata_group_names <- function(input) {
    cell_types <- input$metadata_cell_types
    within <- if (length(cell_types) == 1) glue(" ({cell_types})") else if (length(cell_types) > 1) glue(" ({length(cell_types)} cell types)") else ""
    categories <- c(input$metacell1, input$metacell2)
    paste0(ifelse(categories == all_other_categories, "all the others", paste0(input$metadata_field, ": ", categories)), within)
}

category_picker <- function(input, session, dataset, id, label) {
    req(input$metadata_field %in% dataset_metadata_fields_categorical(dataset))
    categories <- field_categories(dataset, input$metadata_field)
    choices <- c("all the others" = all_other_categories, rlang::set_names(categories))
    default <- if (id == "metacell1") categories[1] else if (length(categories) == 2) categories[2] else all_other_categories
    shinyWidgets::pickerInput(session$ns(id), label,
        choices = choices,
        selected = keep_selected(isolate(input[[id]]), choices, link_value(session, id, choices, default)),
        options = shinyWidgets::pickerOptions(liveSearch = length(choices) > 8, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, container = if (is_new_look()) "body")
    )
}

# The metacells of the two sides (of metacell_types, with the changes of the user). Those without a category are in neither
# of them: "all the others" are the metacells that are known to be of another category.
categories_metacells <- function(metacells, categories, a, b) {
    of <- function(category, other) {
        metacells[!is.na(categories) & (if (category == all_other_categories) categories != other else categories == category)]
    }
    list(a = of(a, b), b = of(b, a), n_missing = sum(is.na(categories)))
}

# The selectors of the field and of the cell types, and the note about the two sides. Returns a reactive: the metacells of
# the two sides.
metadata_comparison <- function(input, output, session, dataset, metacell_types, cell_type_colors, globals) {
    ns <- session$ns

    output$metadata_select <- renderUI({
        req(input$mode == "Metadata")
        fields <- dataset_metadata_fields_categorical(dataset())
        if (length(fields) == 0) {
            return(p(class = "mcv-metadata-note", "This dataset has no metadata field of categories to compare. Numeric fields, such as the fraction of the cells of each category, can't be compared here. You can select metacells by them in the Annotate tab, copy the metacells, and paste them in \"Groups\"."))
        }
        options <- function(...) shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, container = if (is_new_look()) "body", ...)
        types <- cell_type_colors() %>% filter(cell_type %in% metacell_types()$cell_type)
        # (rendered again when the annotation changes)
        chosen_types <- if ("metadata_cell_types" %in% isolate(names(input))) isolate(input$metadata_cell_types) else link_value(session, "metadata_cell_types", types$cell_type, NULL)
        tagList(
            shinyWidgets::pickerInput(ns("metadata_field"), "Metadata",
                choices = fields,
                selected = keep_selected(isolate(input$metadata_field), fields, link_value(session, "metadata_field", fields, fields[1])),
                options = options()
            ) %>% tagAppendAttributes(title = "The fields with a category for each metacell. Numeric fields, such as the fraction of the cells of each category, are not in the list."),
            shinyWidgets::pickerInput(ns("metadata_cell_types"), "Only within",
                choices = types$cell_type,
                selected = intersect(chosen_types, types$cell_type),
                multiple = TRUE,
                options = options(noneSelectedText = "All cell types", actionsBox = TRUE, selectedTextFormat = "count > 2"),
                choicesOpt = list(style = paste0("color: ", col2hex(types$color), ";"))
            ),
            p(class = "mcv-metadata-note", "If the proportions of the cell types differ between A and B, this also appears as differences in expression: to avoid it, choose one cell type.")
        )
    })

    groups <- reactive({
        req(input$mode == "Metadata")
        field <- input$metadata_field
        req(field %in% dataset_metadata_fields_categorical(dataset()))
        a <- input$metacell1
        b <- input$metacell2
        # (not the metacells or cell types of another mode, or the categories of another field)
        req(a, b, all(c(a, b) %in% c(field_categories(dataset(), field), all_other_categories)))
        validate(need(a != b, "Please choose two different categories."))

        metacells <- metacell_types()$metacell
        cell_types <- input$metadata_cell_types
        if (length(cell_types) > 0) {
            metacells <- metacells[metacell_types()$cell_type %in% cell_types]
        }
        by_clipboard <- isTRUE(input$filter_by_clipboard) && length(globals$clipboard) > 0
        if (by_clipboard) {
            metacells <- intersect(metacells, globals$clipboard)
        }

        groups <- categories_metacells(metacells, metacell_categories(dataset(), field, metacells), a, b)
        side_names <- metadata_group_names(input)
        empty <- side_names[lengths(groups[c("a", "b")]) == 0]
        validate(need(length(empty) == 0, glue("No metacells of {paste(empty, collapse = ' or of ')}{if (by_clipboard) ' in the clipboard (\"Filter by clipboard\" is on)' else ''}.")))
        groups
    })

    output$metadata_note <- renderUI({
        # (the plot shows why there is no comparison)
        groups <- tryCatch(groups(), validation = function(e) NULL)
        req(groups)
        n <- lengths(groups[c("a", "b")])
        count <- function(n) glue("{scales::comma(n)} metacell{if (n == 1) '' else 's'}")
        p(
            class = "mcv-groups-note",
            strong("A:"), glue("{count(n[1])}."), strong("B:"), glue("{count(n[2])}."),
            if (groups$n_missing > 0) glue("Without a value of {input$metadata_field}, so in neither: {count(groups$n_missing)}."),
            if (min(n) < 5) "With so few metacells, the differences may be of these metacells and not of the whole category."
        )
    })

    groups
}
