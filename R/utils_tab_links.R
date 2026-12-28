# Opening a tab with a gene, or with a comparison of cell types, that was chosen in another tab.

# The tabs that show the expression of a gene, and the axis that shows it
gene_tab_axes <- c("Genes" = "gene_mc-x_axis", "Cell types" = "cell_type-boxplot_axis")

# Functions in globals, which open a tab from anywhere in the app:
# open_tab(tab), show_gene(gene, tab) and compare_types(type, other), where tab is a name in tab_defs and other is NULL
# for all the other metacells. loaded_tabs() returns the module names of the tabs that were started.
tab_links_reactives <- function(input, session, dataset, globals, loaded_tabs) {
    globals$open_tab <- function(tab) {
        if (!(tab %in% isolate(globals$active_tabs))) {
            showNotification(glue("The tab \"{tab}\" is not in the list on the left. Add it in \"Tabs\", under the gears at the top right of the screen."), type = "warning")
            return(invisible(NULL))
        }
        shinydashboard::updateTabItems(session, "tab_sidebar", selected = tab_defs[[tab]]$module_name)
        shinyjs::runjs("window.scrollTo(0, 0);")
    }

    globals$show_gene <- function(gene, tab) {
        axis <- gene_tab_axes[tab]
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

    # the buttons of tab_link()
    observeEvent(input$tab_link, {
        link <- input$tab_link
        if (!is.null(link$gene)) {
            globals$show_gene(link$gene, link$tab)
        } else if (!is.null(link$type)) {
            globals$compare_types(link$type)
        }
    })
}

# A button that opens a tab with a gene, or that compares a cell type to all the other metacells. NULL when the app
# doesn't have the tab.
tab_link <- function(label, tab, gene = NULL, type = NULL, title = NULL) {
    if (!(tab %in% config$tabs)) {
        return(NULL)
    }
    tags$button(
        type = "button",
        class = "btn btn-default btn-sm",
        title = title,
        `data-link` = jsonlite::toJSON(purrr::compact(list(tab = tab, gene = gene, type = type)), auto_unbox = TRUE),
        onclick = "Shiny.setInputValue('tab_link', JSON.parse(this.dataset.link), {priority: 'event'});",
        label
    )
}

genecards_url <- function(gene) {
    paste0("https://www.genecards.org/cgi-bin/carddisp.pl?gene=", gene)
}
