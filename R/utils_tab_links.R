# Opening a tab with a gene, or with a comparison of cell types, that was chosen in another tab.

# The tabs that show the expression of a gene, and the axis that shows it
gene_tab_axes <- c("Genes" = "gene_mc-x_axis", "Cell types" = "cell_type-boxplot_axis")

# Functions in globals, which open a tab from anywhere in the app:
# open_tab(tab), show_gene(gene, tab, axis), compare_types(type, other) and compare_metacell(metacell), where tab is a name in tab_defs, axis is
# another axis than the one in gene_tab_axes, and other is NULL for all the other metacells. loaded_tabs() returns the module names of the tabs that were started.
tab_links_reactives <- function(input, session, dataset, globals, loaded_tabs) {
    globals$open_tab <- function(tab) {
        if (!(tab %in% isolate(globals$active_tabs))) {
            showNotification(glue("The tab \"{tab}\" is not in the list on the left. Add it in \"Tabs\", under the gears at the top right of the screen."), type = "warning")
            return(invisible(NULL))
        }
        shinydashboard::updateTabItems(session, "tab_sidebar", selected = tab_defs[[tab]]$module_name)
        shinyjs::runjs("window.scrollTo(0, 0);")
    }

    globals$show_gene <- function(gene, tab, axis = NULL) {
        axis <- if (is.null(axis)) gene_tab_axes[tab] else NS(tab_defs[[tab]]$module_name, axis)
        req(!is.na(axis), gene %in% gene_names(dataset()))
        if (tab_defs[[tab]]$module_name %in% loaded_tabs()) {
            select_axis_gene(session, input, unname(axis), gene)
        } else {
            # render_axis_select_ui() selects it when the tab is started
            session$userData$axis_genes[[axis]] <- gene
        }
        globals$open_tab(tab)
    }

    globals$compare_types <- function(type, other = NULL) {
        globals$comparison <- list(type = type, other = other)
        globals$open_tab("Diff. Expression")
    }

    globals$compare_metacell <- function(metacell) {
        globals$comparison <- list(metacell = metacell)
        globals$open_tab("Diff. Expression")
    }

    # the buttons of tab_link()
    observeEvent(input$tab_link, {
        link <- input$tab_link
        if (!is.null(link$gene)) {
            globals$show_gene(link$gene, link$tab)
        } else if (!is.null(link$type)) {
            globals$compare_types(link$type)
        } else if (!is.null(link$metacell)) {
            globals$compare_metacell(link$metacell)
        }
    })
}

# A button that opens a tab with a gene, or that compares a cell type to all the other metacells, or a metacell. NULL when the app
# doesn't have the tab.
tab_link <- function(label, tab, gene = NULL, type = NULL, metacell = NULL, title = NULL) {
    if (!(tab %in% config$tabs)) {
        return(NULL)
    }
    tags$button(
        type = "button",
        class = "btn btn-default btn-sm mcv-tab-link",
        title = title,
        `data-link` = jsonlite::toJSON(purrr::compact(list(tab = tab, gene = gene, type = type, metacell = metacell)), auto_unbox = TRUE),
        onclick = "Shiny.setInputValue('tab_link', JSON.parse(this.dataset.link), {priority: 'event'});",
        label
    )
}

# The buttons that show a gene in the tabs of gene_tab_axes, other than the current one
gene_tab_links <- function(gene, ns, label = identity) {
    tabs <- names(gene_tab_axes)[!startsWith(gene_tab_axes, ns(""))]
    purrr::map(tabs, ~ tab_link(label(.x), .x, gene = gene, title = glue("Show {gene} in the tab \"{.x}\"")))
}

# Below a Diff. Expression plot: the buttons of the gene that was clicked in the plot, or selected in the table
clicked_gene_links <- function(input, output, session, dataset, mc_mc_gene_scatter_df) {
    clicked_gene <- reactiveVal()

    # (the source of the plot is by the mode, see diff_expr_plot_axes())
    clicked_point <- reactive({
        sources <- c("MCs" = "mc_mc_plot", "Types" = "ct_ct_plot", "Groups" = "grp_grp_plot", "Metadata" = "grp_grp_plot")
        plotly::event_data("plotly_click", source = sources[[req(input$mode)]], priority = "event")
    })
    observeEvent(clicked_point(), clicked_gene(plotly_event_ids(clicked_point())[1]))

    observeEvent(input$diff_expr_table_rows_selected, {
        clicked_gene(diff_expr_table_df(mc_mc_gene_scatter_df(), input, dataset)$gene[input$diff_expr_table_rows_selected[1]])
    })

    output$gene_links <- renderUI({
        gene <- clicked_gene()
        if (!isTRUE(gene %in% gene_names(dataset()))) {
            return("Click a gene in the plot or in the table to see it in other tabs.")
        }
        tagList(
            strong(gene),
            gene_tab_links(gene, session$ns),
            tags$a(class = "btn btn-default btn-sm", href = gene_site(dataset())$url(gene), target = "_blank", gene_site(dataset())$name)
        )
    })
}

# Below a 2D projection: the metacell that was clicked, and buttons that show the genes of its cell type and of itself
clicked_type_links <- function(output, source, metacell_types, input = NULL) {
    if (!("Diff. Expression" %in% config$tabs)) {
        return(invisible(NULL))
    }
    clicked <- reactive(plotly::event_data("plotly_click", source = source, priority = "event"))

    output$type_links <- renderUI({
        metacell <- plotly_event_ids(clicked())[1]
        type <- metacell_types()$cell_type[match(metacell, metacell_types()$metacell)]
        if (length(type) == 0 || is.na(type)) {
            return(paste0(
                "Click a metacell to see its genes or those of its cell type.",
                if (isTRUE(input$color_proj == "Cell type")) " In the legend, double-click a cell type to show only it, and again to show all."
            ))
        }
        tagList(
            strong(type),
            tab_link("Compare to all the others", "Diff. Expression", type = type, title = glue("The genes that differ between {type} and all the other metacells")),
            strong(glue("Metacell {metacell}")),
            tab_link("Compare to another metacell", "Diff. Expression", metacell = metacell, title = glue("The genes that differ between {metacell} and a metacell that you choose there"))
        )
    })
}

# The site that describes the genes of a dataset, by how most of their names are written: as human genes (DNMT3B), as
# mouse genes (Dnmt3b), or in another way (e.g. ids of transcripts). Genes of a rat are searched in the mouse's site.
gene_site <- function(dataset) {
    genes <- grep("^[A-Za-z]{3}", gene_names(dataset), value = TRUE)
    is_human <- mean(grepl("^[A-Z]{3}", genes)) > 0.5
    is_mouse <- mean(grepl("^[A-Z][a-z]{2}", genes)) > 0.5
    site <- if (isTRUE(is_human)) {
        c("GeneCards", "https://www.genecards.org/cgi-bin/carddisp.pl?gene=")
    } else if (isTRUE(is_mouse)) {
        c("MGI", "https://www.informatics.jax.org/quicksearch/summary?queryType=exactPhrase&query=")
    } else {
        c("NCBI Gene", "https://www.ncbi.nlm.nih.gov/gene/?term=")
    }
    # (a gene can have several names: Apoc2;Apoc4)
    list(name = site[1], url = function(gene) paste0(site[2], utils::URLencode(sub(";.*", "", gene), reserved = TRUE, repeated = TRUE)))
}
