#' projection QC UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_projection_qc_ui <- function(id) {
    ns <- NS(id)
    tagList(
        if (is_new_look()) {
            p(
                style = "color: #555;",
                "How well your data (the query) match the atlas. Each metacell was compared to a mixture of the most similar metacells of the atlas, its projection. ",
                strong("Dissimilar"), " metacells have several genes that differ from it, and may be of a state that the atlas doesn't have, or of another condition. ",
                strong("Fitted"), " genes match the atlas in most of the metacells of a cell type.",
                if ("Query" %in% config$tabs) " The Query tab shows which genes differ."
            )
        },
        value_box_row(
            value_box_output(ns("num_metacells_atlas")),
            value_box_output(ns("num_metacells_query")),
            value_box_output(ns("num_metacells_similar")),
            value_box_output(ns("avg_projection_cor")),
            value_box_output(ns("common_genes")),
            value_box_output(ns("fitted_genes")),
            min_width = "160px"
        ),
        fluidRow(
            generic_column(
                width = 7,
                generic_box(
                    id = ns("metacell_projection"),
                    title = title_with_help("Type Projections", ns, "type_projections"),
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    closable = FALSE,
                    width = 12,
                    shinycssloaders::withSpinner(
                        plotOutput(ns("plot_mc_stacked_type"))
                    ),
                    type_projections_table_ui(ns)
                ),
                qc_stat_box(ns, id, "Projected correlation per metacell", "plot_projected_correlation")
            ),
            generic_column(
                width = 5,
                uiOutput(ns("correction_factor_box")),
                fitted_genes_per_cell_type_stat_box(ns, id, "Fitted genes per cell type", "plot_fitted_genes_per_cell_type"),
            )
        )
    )
}


#' projection QC sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_projection_qc_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            div()
        )
    )
}

#' QC Server Function
#'
#' @noRd
mod_projection_qc_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns

            help_observers(input, c("type_projections", "plot_projected_correlation", "plot_correction_factor_scatter", "plot_fitted_genes_per_cell_type"))

            output$num_metacells_atlas <- shinydashboard::renderValueBox({
                # the names, here and below: the atlas can take GBs, and this tab needs only their number
                num_metacells <- length(dataset_metacell_names(dataset(), atlas = TRUE))
                req(num_metacells > 0)
                shinydashboard::valueBox(
                    scales::comma(num_metacells),
                    "Number of atlas metacells",
                    color = "black"
                )
            })
            output$num_metacells_query <- qc_value_box("n_metacells", "Number of query metacells", dataset, color = "purple")
            output$num_metacells_similar <- shinydashboard::renderValueBox({
                num_metacells <- length(dataset_metacell_names(dataset()))
                req(num_metacells > 0)

                md <- get_mc_data(dataset(), "metadata")
                req(md)
                req(md$similar)
                num_similar <- sum(md$similar == "similar", na.rm = TRUE)
                num_dissimilar <- num_metacells - num_similar
                p_dissimilar <- num_dissimilar / num_metacells
                if (p_dissimilar <= 0.2) {
                    color <- "green"
                } else {
                    color <- "red"
                }
                p_dissimilar <- scales::percent(p_dissimilar)

                shinydashboard::valueBox(
                    p_dissimilar,
                    glue("Percentage of 'dissimilar' metacells ({num_dissimilar} metacells)"),
                    color = color
                )
            })

            output$common_genes <- shinydashboard::renderValueBox({
                query_genes <- get_mc_dimnames(dataset())$genes
                atlas_genes <- get_mc_dimnames(dataset(), atlas = TRUE)$genes
                req(!is.null(query_genes))
                req(!is.null(atlas_genes))

                common_genes <- intersect(query_genes, atlas_genes)

                p_atlas <- scales::percent(length(common_genes) / length(atlas_genes))
                p_query <- scales::percent(length(common_genes) / length(query_genes))

                shinydashboard::valueBox(
                    scales::comma(length(common_genes)),
                    glue("Common genes ({p_atlas} of atlas, {p_query} of query)"),
                    color = "blue"
                )
            })

            output$fitted_genes <- shinydashboard::renderValueBox({
                gene_md <- get_mc_data(dataset(), "gene_metadata")
                req(gene_md)
                req(has_name(gene_md, "fitted_gene_any"))

                gene_md <- gene_md %>%
                    filter(marker_gene) %>%
                    distinct(gene, marker_gene, fitted_gene_any)

                num_fitted_genes <- sum(gene_md$fitted_gene_any, na.rm = TRUE)
                num_markers <- sum(gene_md$marker_gene, na.rm = TRUE)
                p_fitted <- num_fitted_genes / num_markers

                if (p_fitted <= 0.33) {
                    color <- "red"
                } else if (p_fitted <= 0.66) {
                    color <- "yellow"
                } else {
                    color <- "green"
                }

                shinydashboard::valueBox(
                    scales::percent(p_fitted, accuracy = 0.1),
                    "% of 'fitted' genes out of markers",
                    color = color
                )
            })

            output$avg_projection_cor <- shinydashboard::renderValueBox({
                qc_df <- as_tibble(get_mc_data(dataset(), "mc_qc_metadata"))
                req(qc_df)
                req(qc_df$projected_correlation)

                avg_projection_cor <- mean(qc_df$projected_correlation, na.rm = TRUE)

                shinydashboard::valueBox(
                    round(avg_projection_cor, 2),
                    "Average projection correlation",
                    color = "maroon"
                )
            })

            output$plot_projected_correlation <- qc_stat_plot("projected_correlation", "Projected correlation per metacell", dataset, input, "plot_projected_correlation_type", globals)

            output$correction_factor_box <- gene_correction_factor_stat_box(ns, id, dataset, "Correction factor per gene", "plot_correction_factor_scatter")

            output$plot_correction_factor_scatter <- gene_correction_factor_scatter_plot(dataset, input, globals)
            output$gene_correction_factor_table <- gene_correction_factor_table(dataset, input)

            output$plot_mc_stacked_type <- plot_type_predictions_bar(dataset, metacell_types, cell_type_colors)
            output$type_projections_table <- type_projections_table(input, dataset, metacell_types)

            output$plot_fitted_genes_per_cell_type <- fitted_genes_per_cell_type_plot(dataset, input, globals)
            output$fitted_genes_per_cell_type_table <- fitted_genes_per_cell_type_table(dataset, input)

            output$fitted_gene_per_cell_type_selector <- fitted_gene_per_cell_type_selector(ns, dataset, input)
        }
    )
}



gene_correction_factor_stat_box <- function(ns, id, dataset, title, output_id, width = 12, height = "35vh") {
    renderUI({
        gene_qc <- get_gene_qc(dataset())
        req(gene_qc)
        req(has_name(gene_qc, "correction_factor"))
        generic_box(
            id = ns(paste0(output_id, "_box")),
            title = title_with_help(title, ns, output_id),
            status = "primary",
            solidHeader = TRUE,
            collapsible = TRUE,
            closable = FALSE,
            width = width,
            shinycssloaders::withSpinner(
                plotly::plotlyOutput(ns(output_id), height = height)
            ),
            show_table_input(ns("show_correction_factor_table")),
            DT::DTOutput(ns("gene_correction_factor_table"))
        )
    })
}

gene_correction_factor_scatter_plot <- function(dataset, input, globals) {
    plotly::renderPlotly({
        gene_qc <- get_gene_qc(dataset())
        if (is.null(gene_qc) || is.null(gene_qc$correction_factor)) {
            return(plotly_text_plot("Please recompute the metacells\nusing the latest version\nin order to see this plot."))
        }
        req(gene_qc)

        req(gene_qc$correction_factor)

        p <- gene_qc %>%
            filter(correction_factor != 0, correction_factor != 1) %>%
            mutate(max_expr = log2(max_expr + 1e-5)) %>%
            mutate(correction_factor = log2(correction_factor)) %>%
            rename(Gene = gene, `Correction factor` = correction_factor, `Max expression` = max_expr, Type = type) %>%
            ggplot(aes(x = `Max expression`, y = `Correction factor`, color = Type, customdata = Gene, group = Type)) +
            scale_color_manual(values = c("other" = "gray", "lateral" = "blue", "noisy" = "red", "lateral, noisy" = "purple")) +
            geom_point(size = 0.5) +
            geom_hline(yintercept = 0, linetype = "dashed") +
            xlab("log2(gene expression)") +
            ylab("log2(correction factor)")

        # (hover texts and legend as in the plots of the genes in the QC tab)
        plotly::ggplotly(p, tooltip = "none") %>%
            set_hovertemplate(p$data, "Gene", c(), "Max expression (log2): %{x:.3~r}<br />Correction factor (log2): %{y:.3~r}<br />Gene: %{customdata[0]}<br />Type: %{fullData.name}<extra></extra>") %>%
            plotly::layout(showlegend = n_distinct(p$data$Type) > 1, legend = list(itemsizing = "constant")) %>%
            sanitize_for_WebGL() %>%
            plotly::toWebGL() %>%
            sanitize_plotly_buttons() %>%
            sanitize_plotly_download(globals)
    }) %>% bindCache(dataset(), globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale)
}

gene_correction_factor_table <- function(dataset, input) {
    DT::renderDT(
        if (input$show_correction_factor_table) {
            gene_qc <- get_gene_qc(dataset())
            req(gene_qc)
            req(gene_qc$correction_factor)
            gene_qc %>%
                filter(correction_factor != 0, correction_factor != 1) %>%
                arrange(desc(correction_factor)) %>%
                mutate(max_expr = log2(max_expr + 1e-5)) %>%
                select(Gene = gene, `Correction factor` = correction_factor, `Max expression` = max_expr, Type = type) %>%
                mutate(`Max expression` = round(`Max expression`, digits = 2)) %>%
                DT::datatable(
                    rownames = FALSE,
                    options = list(
                        pageLength = 20,
                        scrollX = TRUE,
                        scrollY = "300px",
                        scrollCollapse = TRUE,
                        dom = "ftp",
                        columnDefs = list(
                            list(
                                targets = 0,
                                width = "100px"
                            )
                        )
                    )
                )
        }
    )
}

fitted_genes_per_cell_type_stat_box <- function(ns, id, title, output_id, width = 12, height = "450px") {
    generic_box(
        id = ns(paste0(output_id, "_box")),
        title = title_with_help(title, ns, output_id),
        status = "primary",
        solidHeader = TRUE,
        collapsible = TRUE,
        closable = FALSE,
        width = width,
        div(
            style = glue("height: {height}; overflow-y: auto; overflow-x: hidden;"),
            shinycssloaders::withSpinner(
                plotly::plotlyOutput(ns(output_id), height = height)
            )
        ),
        show_table_input(ns("show_genes_per_cell_type_table")),
        uiOutput(ns("fitted_gene_per_cell_type_selector")),
        DT::DTOutput(ns("fitted_genes_per_cell_type_table"))
    )
}

fitted_gene_per_cell_type_selector <- function(ns, dataset, input) {
    renderUI({
        req(has_atlas(dataset()))
        cell_types <- get_mc_data(dataset(), "cell_type_colors", atlas = TRUE)$cell_type
        req(cell_types)
        req(input$show_genes_per_cell_type_table)
        shinyWidgets::pickerInput(
            inputId = ns("fitted_gene_per_cell_type_selector"),
            label = "Select cell type",
            choices = c("all", cell_types),
            selected = "all",
            multiple = FALSE
        )
    })
}


fitted_genes_per_cell_type_table <- function(dataset, input) {
    DT::renderDT(
        if (input$show_genes_per_cell_type_table) {
            gene_qc <- get_gene_qc(dataset())
            req(gene_qc)
            req(any(grepl("fitted_gene_of", colnames(gene_qc))))

            m <- gene_qc %>%
                select(starts_with("fitted_gene_of")) %>%
                as.matrix()

            sums <- rowSums(m)
            common_set <- gene_qc$gene[sums == ncol(m)]
            fitted_set <- sums > 0

            df <- gene_qc[fitted_set, ] %>%
                select(gene, starts_with("fitted_gene_of")) %>%
                gather(key = "type", value = "fitted_gene_of", -gene) %>%
                filter(fitted_gene_of) %>%
                mutate(type = gsub("fitted_gene_of_", "", type)) %>%
                mutate(common = gene %in% common_set)

            if (!is.null(input$fitted_gene_per_cell_type_selector) && input$fitted_gene_per_cell_type_selector != "all") {
                df <- df %>%
                    filter(type == input$fitted_gene_per_cell_type_selector)
            }
            df %>%
                select(gene, type, common) %>%
                arrange(common, type, gene) %>%
                DT::datatable(
                    rownames = FALSE,
                    options = list(
                        pageLength = 20,
                        scrollX = TRUE,
                        scrollY = "300px",
                        scrollCollapse = TRUE,
                        dom = "ftp",
                        columnDefs = list(
                            list(
                                targets = 0,
                                width = "100px"
                            )
                        )
                    )
                )
        }
    )
}

fitted_genes_per_cell_type_plot <- function(dataset, input, globals) {
    plotly::renderPlotly({
        gene_qc <- get_gene_qc(dataset())
        if (is.null(gene_qc)) {
            return(plotly_text_plot("Please recompute the metacells\nusing the latest version\nin order to see this plot."))
        }

        req(gene_qc)

        req(any(grepl("fitted_gene_of", colnames(gene_qc))))

        m <- gene_qc %>%
            select(starts_with("fitted_gene_of")) %>%
            as.matrix()

        common_set <- rowSums(m) == ncol(m)

        m_f <- m[!common_set, , drop = FALSE]

        fitted_per_type <- tibble::enframe(colSums(m_f), "type", "n") %>%
            mutate(type = gsub("fitted_gene_of_", "", type))


        req(has_atlas(dataset()))
        atlas_colors <- get_mc_data(dataset(), "cell_type_colors", atlas = TRUE) %>%
            select(cell_type, color) %>%
            tibble::deframe()

        fitted_per_type <- fitted_per_type %>%
            # (from top to bottom)
            mutate(type = factor(type, levels = rev(names(atlas_colors)))) %>%
            mutate(text = glue("{type}<br />Non-common fitted genes: {scales::comma(n)}"))

        # horizontal bars, as the names of the cell types ran into each other under vertical ones. The plot scrolls
        # when there are more cell types than its box has room for (see inst/app/www/plot_height.js)
        p <- fitted_per_type %>%
            ggplot(aes(x = type, y = n, fill = type, text = text)) +
            geom_col() +
            xlab("") +
            ylab("Non-common fitted genes") +
            scale_y_continuous(breaks = function(limits) unique(round(scales::breaks_extended()(limits)))) +
            scale_fill_manual(values = atlas_colors) +
            guides(fill = "none") +
            coord_flip() +
            ggtitle(glue("Common set: {scales::comma(sum(common_set))} genes"))

        # The title starts at the left of the plot, as it was cut on its right after the names of the cell types, and
        # the axis is above the bars, as the bottom may be out of view
        fig <- plotly::ggplotly(p, tooltip = "text") %>%
            plotly::layout(
                title = list(x = 0.01, xref = "container", xanchor = "left", y = 1, yref = "container", yanchor = "top", pad = list(t = 8), font = list(size = 14)),
                xaxis = list(side = "top"),
                margin = list(t = 75, b = 10)
            )
        fig$x$minHeight <- nrow(fitted_per_type) * cell_type_plot_category_px + 100
        fig %>%
            sanitize_plotly_buttons() %>%
            sanitize_plotly_download(globals)
    })
}
