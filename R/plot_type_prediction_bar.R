# The fractions of the atlas cell types in each metacell (a matrix of metacells x cell types), both in the order of the plot
type_predictions_mat <- function(dataset) {
    df_fracs <- get_mc_data(dataset, "query_atlas_cell_type_fracs")
    req(!is.null(df_fracs))
    fracs_mat <- df_fracs %>%
        spread(type, fraction, fill = 0) %>%
        column_to_rownames("metacell") %>%
        as.matrix()
    ord <- slanter::slanted_orders(fracs_mat)
    fracs_mat[ord$rows, ord$cols, drop = FALSE]
}

# fracs_mat: the shown metacells of type_predictions_mat(). The columns of the metacells that are not in `selected` are
# faded, when some are. Returns an object that is printed as the heatmaps are, so that shiny knows the columns.
plot_type_predictions <- function(fracs_mat, atlas_colors, metacell_types, cell_type_colors, selected = NULL) {
    metacells <- rownames(fracs_mat)
    # Stack the bars here (first type on top) instead of with geom_col(): ggplot stacks each metacell separately, which takes
    # ~45s for 15K metacells. Most fractions are zero.
    shown <- which(t(fracs_mat[, rev(seq_len(ncol(fracs_mat))), drop = FALSE]) > 0, arr.ind = TRUE) # by metacell
    df_fracs <- tibble(
        metacell = factor(metacells[shown[, 2]], levels = metacells),
        type = factor(rev(colnames(fracs_mat))[shown[, 1]], levels = colnames(fracs_mat)),
        fraction = fracs_mat[cbind(shown[, 2], ncol(fracs_mat) + 1 - shown[, 1])]
    ) %>%
        mutate(ymax = ave(fraction, metacell, FUN = cumsum), ymin = ymax - fraction)

    p_fracs <- df_fracs %>%
        ggplot(aes(x = metacell, y = (ymin + ymax) / 2, height = ymax - ymin, fill = type)) +
        geom_tile(width = 0.9) +
        scale_fill_manual(name = "", values = atlas_colors) +
        theme(
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank()
        ) +
        scale_x_discrete(drop = FALSE) +
        scale_y_continuous(expand = c(0, 0)) +
        ylab("Fraction of atlas cell types") +
        xlab("Query metacells (strip: their cell type)") +
        guides(fill = "none")

    if (any(metacells %in% selected)) {
        faded <- rle(!(metacells %in% selected))
        ends <- cumsum(faded$lengths)[faded$values]
        faded <- data.frame(xmin = ends - faded$lengths[faded$values] + 0.5, xmax = ends + 0.5)
        p_fracs <- p_fracs + annotate("rect", xmin = faded$xmin, xmax = faded$xmax, ymin = -Inf, ymax = Inf, fill = "white", alpha = 0.75)
    }

    p_annot <- tibble(
        metacell = factor(metacells, levels = metacells),
        cell_type = metacell_types$cell_type[match(metacells, metacell_types$metacell)]
    ) %>%
        ggplot(aes(x = metacell, y = 1, fill = cell_type)) +
        geom_raster() +
        scale_fill_manual(name = "", values = cell_type_colors) +
        theme_void() +
        ggplot2::theme(panel.border = ggplot2::element_rect(size = 0.2, color = "black", fill = NA))

    build <- ggplot_build(p_fracs)
    gtable <- cowplot::insert_xaxis_grob(ggplot2::ggplot_gtable(build), p_annot, grid::unit(0.05, "null"), position = "bottom")
    structure(list(p = p_fracs, build = build, gtable = gtable), class = "gt_custom")
}

# The plot of all the metacells, without selecting (Projection QC)
plot_type_predictions_bar <- function(dataset, metacell_types, cell_type_colors) {
    renderPlot(
        {
            req(has_atlas(dataset()))
            plot_type_predictions(
                type_predictions_mat(dataset()),
                get_mc_data(dataset(), "cell_type_colors", atlas = TRUE) %>% select(cell_type, color) %>% deframe(),
                metacell_types(),
                cell_type_colors() %>% select(cell_type, color) %>% deframe()
            )
        },
        res = 92
    ) %>% bindCache(req_plot_size(), dataset(), metacell_types(), cell_type_colors(), sizePolicy = plot_size_policy)
}

type_predictions_controls <- function(ns) {
    tagList(
        div(
            class = "mcv-control",
            title = "What dragging over the plot does: 'Zoom' shows only these metacells, and 'Select' selects them, to compare them with the atlas or to copy them to the clipboard.",
            shinyWidgets::radioGroupButtons(ns("types_brush_action"), "Drag to", choices = c("Zoom", "Select"), selected = "Zoom")
        ),
        uiOutput(ns("types_select_ui"), class = "mcv-control")
    )
}

type_predictions_plot <- function(ns) {
    tagList(
        div(
            style = "position: relative;", # the hover text is placed relative to the plot
            shinycssloaders::withSpinner(
                plotOutput(
                    ns("plot_mc_stacked_type"),
                    dblclick = dblclickOpts(ns("types_dblclick"), clip = TRUE),
                    hover = hoverOpts(ns("types_hover"), delay = 250, delayType = "debounce"),
                    brush = brushOpts(id = ns("types_brush"), direction = "x", resetOnNew = TRUE, delay = 1000)
                )
            ),
            uiOutput(ns("types_hover_info"), style = "pointer-events: none")
        ),
        uiOutput(ns("types_selected"), class = "mcv-links")
    )
}

# The box of the type projections of the Query tab. group: the group of the comparison with the atlas.
type_predictions_outputs <- function(input, output, session, dataset, metacell_types, cell_type_colors, projected_metacell_types, group, globals) {
    ns <- session$ns
    zoomed <- reactiveVal() # NULL: all the metacells
    selected <- reactiveVal(character(0))
    selected_by_type <- FALSE # or by dragging
    observeEvent(dataset(), ignoreInit = TRUE, {
        zoomed(NULL)
        selected(character(0))
        selected_by_type <<- FALSE
    })

    all_mat <- reactive({
        req(has_atlas(dataset()))
        type_predictions_mat(dataset())
    })
    mat <- reactive(if (is.null(zoomed())) all_mat() else all_mat()[rownames(all_mat()) %in% zoomed(), , drop = FALSE])

    output$plot_mc_stacked_type <- renderPlot(
        {
            atlas_colors <- get_mc_data(dataset(), "cell_type_colors", atlas = TRUE)
            plot_type_predictions(
                mat(),
                atlas_colors %>% select(cell_type, color) %>% deframe(),
                metacell_types(),
                cell_type_colors() %>% select(cell_type, color) %>% deframe(),
                selected()
            )
        },
        res = 92
    ) %>% bindCache(req_plot_size(), dataset(), metacell_types(), cell_type_colors(), zoomed(), selected(), sizePolicy = plot_size_policy)

    output$types_select_ui <- renderUI({
        types <- cell_type_colors() %>% filter(cell_type %in% metacell_types()$cell_type)
        shinyWidgets::pickerInput(ns("types_selected_types"), "Select a cell type",
            choices = types$cell_type,
            selected = if (selected_by_type) intersect(isolate(input$types_selected_types), types$cell_type), # (rendered again)
            multiple = TRUE,
            options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE, noneSelectedText = "None", selectedTextFormat = "count > 2", container = if (is_new_look()) "body"),
            choicesOpt = list(style = paste0("color: ", col2hex(types$color), ";"))
        ) %>% tagAppendAttributes(title = "Selects the metacells of these cell types (the strip below the plot)")
    })

    clear_types <- function() {
        selected_by_type <<- FALSE
        shinyWidgets::updatePickerInput(session, "types_selected_types", selected = character(0))
    }

    observeEvent(input$types_selected_types, ignoreNULL = FALSE, ignoreInit = TRUE, {
        types <- input$types_selected_types
        # (emptied by clear_types(): the selection was replaced)
        req(length(types) > 0 || selected_by_type)
        selected_by_type <<- length(types) > 0
        metacells <- intersect(rownames(mat()), metacell_types()$metacell[metacell_types()$cell_type %in% types])
        if (selected_by_type && length(metacells) == 0) {
            showNotification("None of the metacells in the plot are of the chosen cell types", type = "warning")
        }
        selected(metacells)
    })

    observeEvent(input$types_brush, {
        range <- c(max(1, round(input$types_brush$xmin)), min(nrow(mat()), round(input$types_brush$xmax)))
        req(range[1] <= range[2])
        metacells <- rownames(mat())[range[1]:range[2]]
        if (input$types_brush_action == "Zoom") {
            zoomed(metacells)
            selected(intersect(selected(), metacells))
        } else {
            clear_types()
            selected(metacells)
        }
    })

    observeEvent(input$types_dblclick, {
        metacell <- get_metacell_by_heatmap_coord(t(mat()), input$types_dblclick$x)
        compare_query_metacell(metacell, input, session, projected_metacell_types, group)
    })

    output$types_zoom <- renderUI({
        req(zoomed())
        span(
            style = "font-size: 14px; margin-left: 10px;",
            glue("{scales::comma(nrow(mat()))} of {scales::comma(nrow(all_mat()))} metacells (zoom)"),
            actionLink(ns("types_reset_zoom"), "Reset zoom", class = "heatmap-title-link")
        )
    })
    observeEvent(input$types_reset_zoom, zoomed(NULL))

    output$types_selected <- renderUI({
        n <- length(selected())
        if (n == 0) {
            return("Select metacells by dragging or by cell type, to compare or copy them.")
        }
        button <- function(id, label, title) actionButton(ns(id), label, title = title, class = "btn-sm")
        tagList(
            strong(glue("{scales::comma(n)} metacell{if (n == 1) '' else 's'} selected")),
            button("types_compare", "Compare with the atlas", "Make them the group of the Diff. Expression plot of this tab, instead of the metacells that are in it"),
            button("types_copy", "Copy metacells", "Copy the selected metacells to the clipboard for use in other tabs"),
            button("types_zoom_selected", "Zoom in", "Show only the selected metacells"),
            button("types_clear", "Clear", "Select no metacells")
        )
    })
    observeEvent(input$types_compare, {
        group(selected())
        shinyWidgets::updateRadioGroupButtons(session, "mode", selected = "Group")
        shinyjs::runjs(glue("document.getElementById('{ns('plot_mc_mc_gene_scatter')}').scrollIntoView({{behavior: 'smooth', block: 'center'}});"))
        showNotification(glue("The Diff. Expression plot compares {length(selected())} metacells with the atlas"))
    })
    observeEvent(input$types_copy, {
        globals$clipboard <- selected()
        showNotification(glue("Copied {length(selected())} metacells to clipboard"))
    })
    observeEvent(input$types_zoom_selected, zoomed(selected()))
    observeEvent(input$types_clear, {
        clear_types()
        selected(character(0))
    })

    output$types_hover_info <- renderUI({
        hover <- req(input$types_hover)
        metacell <- get_metacell_by_heatmap_coord(t(mat()), hover$x)
        cell_type <- cell_type_or_missing(metacell_types()$cell_type[match(metacell, metacell_types()$metacell)])
        # (the size of the plot is not a reason to show the text again)
        size <- isolate(purrr::map(c("width", "height"), ~ session$clientData[[paste0("output_", ns("plot_mc_stacked_type"), "_", .x)]]))
        wellPanel(
            style = hover_text_style(hover$coords_css$x, hover$coords_css$y, size[[1]], size[[2]]),
            HTML(paste(htmltools::htmlEscape(c(
                glue("Metacell: {metacell}"),
                glue("Cell type: {cell_type}"),
                "Atlas cell types:",
                type_fractions_text(mat()[metacell, ])
            )), collapse = "<br/>"))
        )
    })
}

# "Epiblast: 75%" for each of the types that the metacell has, the largest first, and the sum of those after the first n
type_fractions_text <- function(fractions, n = 10) {
    fractions <- sort(fractions[fractions > 0], decreasing = TRUE)
    if (length(fractions) > n) {
        fractions <- c(fractions[seq_len(n)], stats::setNames(sum(fractions[-seq_len(n)]), glue("{length(fractions) - n} others")))
    }
    paste0(names(fractions), ": ", ifelse(fractions < 0.01, "<1%", paste0(round(100 * fractions), "%")))
}

# Which atlas cell types the metacells of each query cell type were projected on, by name: the fractions of
# plot_type_predictions_bar(), averaged over the metacells of the query cell type. The atlas types with a mean fraction of at
# least min_fraction, from the largest.
type_projections_summary <- function(fracs, metacell_types, min_fraction = 0.05) {
    fracs %>%
        inner_join(metacell_types %>% select(metacell, query_type = cell_type), by = "metacell") %>%
        mutate(query_type = cell_type_or_missing(query_type)) %>%
        group_by(query_type) %>%
        mutate(n = n_distinct(metacell)) %>%
        group_by(query_type, n, type) %>%
        summarise(fraction = sum(fraction) / n[1], .groups = "drop") %>%
        group_by(query_type) %>%
        filter(fraction >= min(min_fraction, max(fraction))) %>%
        arrange(query_type, desc(fraction)) %>%
        group_by(query_type, n) %>%
        summarise(atlas_types = paste0(type, " (", round(100 * fraction), "%)", collapse = ", "), .groups = "drop")
}

type_projections_table_ui <- function(ns) {
    if (is_new_look()) tagList(show_table_input(ns("show_type_projections_table")), DT::DTOutput(ns("type_projections_table")))
}

type_projections_table <- function(input, dataset, metacell_types) {
    DT::renderDT(
        {
            req(input$show_type_projections_table)
            fracs <- req(get_mc_data(dataset(), "query_atlas_cell_type_fracs"))
            type_projections_summary(fracs, metacell_types())
        },
        rownames = FALSE,
        colnames = c("Query cell type", "Metacells", "Atlas cell types (mean fraction, 5% or more)"),
        selection = "none",
        options = list(dom = "ft", paging = FALSE, scrollY = "300px", scrollCollapse = TRUE)
    )
}
