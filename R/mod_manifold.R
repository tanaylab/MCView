#' manifold UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_manifold_ui <- function(id) {
    ns <- NS(id)
    tagList(
        fluidRow(
            generic_column(
                width = 12,
                projection_box(ns, "gene_projection", title = "2D Projection", collapsed_accordion = FALSE, show_legend = TRUE, color_choices = c("Cell type", "Gene", "Gene module", "Metadata"), plotly_height = "70vh", height = "70vh", help = TRUE, additional_elements = tagList(uiOutput(ns("module_genes")), uiOutput(ns("type_links"), class = "mcv-links")))
            )
        )
    )
}


#' manifold sidebar UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_manifold_sidebar_ui <- function(id) {
    if (!is_new_look()) {
        return(previous_mod_manifold_sidebar_ui(id))
    }
    ns <- NS(id)
    tagList(
        list(
            uiOutput(ns("top_correlated_select_color_proj")),
            actionButton(ns("reset"), "Restore default", title = "Reset the projection to the default layout that was computed when the dataset was created"),
            sidebar_section(
                "Compute a new projection",
                # the gene choices are set by the server (see update_gene_select)
                div(
                    title = "Choose genes for the calculation of a new 2D projection. To see the expression of a gene, choose \"Color by: Gene\" above the plot.",
                    style = "cursor: help;",
                    shinyWidgets::virtualSelectInput(ns("genes_to_add"),
                        label = "Add anchor genes",
                        choices = NULL,
                        selected = c(),
                        multiple = TRUE,
                        showSelectedOptionsFirst = TRUE,
                        search = TRUE,
                        markSearchResults = TRUE,
                        searchByStartsWith = TRUE,
                        disableSelectAll = TRUE
                    )
                ),
                shinyWidgets::actionGroupButtons(ns("add_genes"), labels = "Add genes", size = "sm"),
                div(
                    title = "List of genes currently used as anchors for the 2D projection. The projection is calculated from these genes and the genes that are correlated with them. Select genes to highlight or remove them.",
                    style = "cursor: help;",
                    selectInput(
                        ns("selected_anchor_genes"),
                        "Anchor Genes",
                        choices = NULL,
                        selected = NULL,
                        multiple = TRUE,
                        size = 15,
                        selectize = FALSE
                    )
                ),
                div(
                    title = "Remove the selected anchor genes from the projection calculation. You'll need to recompute the projection afterward.",
                    style = "cursor: help;",
                    shinyWidgets::actionGroupButtons(ns("remove_genes"), labels = "Remove selected genes", size = "sm")
                ),
                uiOutput(ns("add_gene_modules_ui")),
                div(
                    title = "Download the current list of anchor genes as a text file for later use",
                    style = "cursor: help;",
                    downloadButton(ns("download_genes"), "Save genes")
                ),
                div(
                    title = "Load a list of anchor genes from a file (CSV/TSV format, one gene per line) to replace the current selection",
                    style = "cursor: help;",
                    fileInput(ns("load_genes"),
                        label = NULL,
                        buttonLabel = "Load genes",
                        multiple = FALSE,
                        accept =
                            c(
                                "text/csv",
                                "text/comma-separated-values,text/plain",
                                "text/tab-separated-values",
                                ".csv",
                                ".tsv"
                            )
                    )
                ),
                sidebar_section(
                    "Parameters",
                    div(
                        title = "The number of genes, the most correlated with each anchor gene, that are averaged with it when the projection is calculated.",
                        style = "cursor: help;",
                        numericInput(ns("genes_per_anchor"), "Genes per anchor", value = 30, min = 1, max = 100, step = 1)
                    ),
                    div(
                        title = "UMAP parameter: number of neighbors to consider for each point. Lower values give more weight to small groups of metacells, higher values to the broad structure. Distances between groups can mislead with any value.",
                        style = "cursor: help;",
                        numericInput(ns("n_neighbors"), "Number of neighbors", value = 10, min = 1, max = 100, step = 1)
                    ),
                    div(
                        title = "UMAP parameter: how close points can be drawn to each other. Lower values draw tighter groups: this is how the plot looks, and not a sign that the groups are more separate.",
                        style = "cursor: help;",
                        numericInput(ns("min_dist"), "Minimum distance", value = 0.96, min = 0, max = 1, step = 0.01)
                    ),
                    div(
                        title = "UMAP parameter: number of training iterations. More iterations take longer. Too few may stop before the layout is stable.",
                        style = "cursor: help;",
                        numericInput(ns("n_epoch"), "Number of epochs", value = 500, min = 1, max = 10000, step = 1)
                    ),
                    div(
                        title = "Minimum log expression level for genes to be included in projection calculation. Filters out very low-expressed genes.",
                        style = "cursor: help;",
                        numericInput(ns("min_log_expr"), "Minimum log expression", value = -14, min = -50, max = 0, step = 0.1)
                    ),
                    div(
                        title = "Random seed for reproducible results. Use the same seed to get identical projections across runs.",
                        style = "cursor: help;",
                        numericInput(ns("random_seed"), "Random seed", value = 60427, min = 1, max = 99999, step = 1)
                    )
                ),
                div(
                    title = "Recalculate the 2D projection using current gene selection and parameters. This may take a few minutes depending on dataset size.",
                    style = "cursor: help;",
                    shinyWidgets::actionGroupButtons(ns("recompute"), labels = "Recompute 2D projection", size = "sm")
                )
            ),
            sidebar_section(
                "Save and load",
                div(
                    title = "Download the current 2D projection coordinates as a CSV file for backup or sharing",
                    style = "cursor: help;",
                    downloadButton(ns("download_projection"), "Download 2D layout")
                ),
                div(
                    title = "Load a previously saved 2D projection layout from a CSV file to replace the current projection",
                    style = "cursor: help;",
                    fileInput(ns("load_projection"),
                        label = NULL,
                        buttonLabel = "Load 2D layout",
                        multiple = FALSE,
                        accept =
                            c(
                                "text/csv",
                                "text/comma-separated-values,text/plain",
                                "text/tab-separated-values",
                                ".csv",
                                ".tsv"
                            )
                    )
                ),
                div(
                    title = "Download the current graph structure as a CSV file for backup or analysis",
                    style = "cursor: help;",
                    downloadButton(ns("download_graph"), "Download graph")
                ),
                div(
                    title = "Load a previously saved graph structure from a CSV file to replace the current graph",
                    style = "cursor: help;",
                    fileInput(ns("load_graph"),
                        label = NULL,
                        buttonLabel = "Load graph",
                        multiple = FALSE,
                        accept =
                            c(
                                "text/csv",
                                "text/comma-separated-values,text/plain",
                                "text/tab-separated-values",
                                ".csv",
                                ".tsv"
                            )
                    )
                )
            )
        )
    )
}


#' manifold Server Function
#'
#' @noRd
mod_manifold_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- session$ns

            help_observers(input, "gene_projection")
            top_correlated_selector("color_proj_gene", "color_proj", "color_proj", input, output, session, dataset, ns, button_labels = "2D", ids = "proj2d", gene_modules = gene_modules, metacell_types = metacell_types)
            projection_selectors(ns, dataset, output, input, gene_modules, globals, session)
            if (is_new_look()) clicked_type_links(output, "proj_manifold_plot", metacell_types, input)

            # the genes of the gene module that colors the projection
            output$module_genes <- renderUI({
                req(is_new_look(), input$color_proj == "Gene module", input$color_proj_gene_module)
                genes <- get_module_genes(input$color_proj_gene_module, gene_modules())
                req(length(genes) > 0)
                p(class = "mcv-module-genes", strong(glue("Genes of {input$color_proj_gene_module} ({length(genes)}): ")), paste(genes, collapse = ", "))
            })

            clipboard_changed <- clipboard_changed_2d_reactive(input, globals)

            # 2D projection re-calculations
            observeEvent(input$recompute, {
                if (length(globals$anchor_genes) == 0) {
                    showNotification("Add anchor genes before recomputing the 2D projection.", type = "warning")
                }
                req(globals$anchor_genes)
                showNotification("Recomputing 2D projection")
                # reactive values can't be read inside the future
                ds <- dataset()
                anchors <- globals$anchor_genes
                p <- list(
                    n_neighbors = input$n_neighbors, min_dist = input$min_dist,
                    n_epoch = input$n_epoch, min_log_expr = input$min_log_expr,
                    genes_per_anchor = input$genes_per_anchor, random_seed = input$random_seed
                )
                # read them here if they weren't read yet, rather than in each forked process:
                # qs2 reads with TBB threads, and TBB doesn't support starting them after a fork
                get_mc_data(ds, "mc_mat")
                get_mc_data(ds, "mc_sum")

                # UMAP takes from seconds to minutes. Run it in a forked process (future::multicore,
                # set in run_app) so it doesn't block the other sessions of the app. Shiny holds the
                # later inputs of this session until it's done, so a click meanwhile would start
                # another recompute afterwards: disable the button.
                shinyjs::disable("recompute")
                # seed = NULL: compute_umap sets its own seed, so don't let future warn ("UNRELIABLE VALUE")
                # that the future used random numbers
                future_promise({
                    compute_umap(get_mc_egc(ds), anchors,
                        n_neighbors = p$n_neighbors, min_dist = p$min_dist,
                        n_epoch = p$n_epoch, min_log_expr = p$min_log_expr,
                        genes_per_anchor = p$genes_per_anchor, random_seed = p$random_seed
                    )
                }, seed = NULL) %...>% (function(mc2d) {
                    if (is.null(mc2d)) {
                        showNotification("Recomputing 2D projection failed", type = "error")
                        return()
                    }
                    globals$mc2d <- mc2d
                    shinyjs::show("reset")
                }) %...!% (function(e) {
                    # without this, shiny closes the session on the error
                    showNotification(paste("Recomputing 2D projection failed:", conditionMessage(e)), type = "error")
                }) %>%
                    promises::finally(function() shinyjs::enable("recompute"))
            })

            observeEvent(input$reset, {
                globals$mc2d <- get_mc_data(dataset(), "mc2d")
                shinyjs::hide("reset")
            })

            # nothing to restore in a dataset that was just opened
            observeEvent(dataset(), shinyjs::hide("reset"))

            observe({
                updateSelectInput(session, "selected_anchor_genes", choices = globals$anchor_genes, label = glue("Anchor Genes ({length(globals$anchor_genes)})"))
            })

            observe({
                update_gene_select(session, "genes_to_add", dataset(), plain_names = TRUE)
            })

            observeEvent(input$add_genes, {
                if (length(input$genes_to_add) == 0) {
                    showNotification("Select the genes to add first.", type = "warning")
                }
                req(input$genes_to_add)
                new_anchors <- sort(unique(c(globals$anchor_genes, input$genes_to_add)))
                names(new_anchors) <- add_gene_modules(new_anchors, dataset(), gene_modules())
                globals$anchor_genes <- new_anchors
                shinyWidgets::updateVirtualSelect(session = session, inputId = "genes_to_add", selected = character(0))
            })

            observeEvent(input$remove_genes, {
                new_anchors <- setdiff(globals$anchor_genes, input$selected_anchor_genes)
                globals$anchor_genes <- new_anchors
            })

            output$add_gene_modules_ui <- renderUI({
                modules <- unique(gene_modules()$module)
                tagList(
                    shinyWidgets::virtualSelectInput(ns("gene_modules_to_add"),
                        label = "Add gene modules genes",
                        choices = modules,
                        selected = c(),
                        multiple = TRUE,
                        showSelectedOptionsFirst = TRUE,
                        search = TRUE,
                        markSearchResults = TRUE
                    ),
                    shinyWidgets::actionGroupButtons(c(ns("add_gene_modules"), ns("remove_gene_modules")), labels = c("Add modules genes", "Remove modules genes"), size = "sm")
                )
            })

            observeEvent(input$add_gene_modules, {
                req(input$gene_modules_to_add)
                new_anchors <- sort(unique(c(globals$anchor_genes, gene_modules()$gene[gene_modules()$module %in% input$gene_modules_to_add])))
                names(new_anchors) <- add_gene_modules(new_anchors, dataset(), gene_modules())
                globals$anchor_genes <- new_anchors
                shinyWidgets::updateVirtualSelect(session = session, inputId = "gene_modules_to_add", selected = character(0))
            })

            observeEvent(input$remove_gene_modules, {
                req(input$gene_modules_to_add)
                new_anchors <- setdiff(globals$anchor_genes, gene_modules()$gene[gene_modules()$module %in% input$gene_modules_to_add])
                globals$anchor_genes <- new_anchors
                shinyWidgets::updateVirtualSelect(session = session, inputId = "gene_modules_to_add", selected = character(0))
            })

            output$download_genes <- downloadHandler(
                filename = function() {
                    paste0("anchor_genes_", dataset(), "_", Sys.Date(), ".csv")
                },
                content = function(file) {
                    fwrite(tibble(gene = globals$anchor_genes), file, row.names = FALSE, col.names = FALSE)
                }
            )

            observeEvent(input$load_genes, {
                req(input$load_genes)
                req(input$load_genes$datapath)
                req(file.exists(input$load_genes$datapath))
                new_anchors <- fread(input$load_genes$datapath, header = FALSE)[, 1]

                # check if all genes are present in the dataset
                unknown_genes <- setdiff(new_anchors, gene_names(dataset()))
                if (length(unknown_genes) > 0) {
                    showNotification(paste0("Unknown genes: ", paste(unknown_genes, collapse = ", ")), type = "error")
                    new_anchors <- setdiff(new_anchors, unknown_genes)
                }

                req(length(new_anchors) > 0)
                globals$anchor_genes <- new_anchors
            })

            output$download_projection <- downloadHandler(
                filename = function() {
                    paste0("2d_layout_", dataset(), "_", Sys.Date(), ".csv")
                },
                content = function(file) {
                    mc2d <- globals$mc2d
                    req(mc2d)
                    fwrite(mc2d_to_df(mc2d), file, row.names = FALSE)
                }
            )

            observeEvent(input$load_projection, {
                req(input$load_projection)
                req(input$load_projection$datapath)
                mc2d <- layout_and_graph_to_mc2d(input$load_projection$datapath, globals$mc2d$graph %>% rename(from = mc1, to = mc2), metacells = dataset_metacell_names(dataset()), warn_function = function(msg) {
                    showNotification(msg, type = "error")
                }, error_function = function(msg) {
                    showNotification(msg, type = "error")
                })
                req(mc2d)
                globals$mc2d <- mc2d
                shinyjs::show("reset")
            })


            output$download_graph <- downloadHandler(
                filename = function() {
                    paste0("graph_", dataset(), "_", Sys.Date(), ".csv")
                },
                content = function(file) {
                    mc2d <- globals$mc2d
                    req(mc2d)
                    fwrite(mc2d$graph %>% rename(from = mc1, to = mc2), file, row.names = FALSE)
                }
            )

            observeEvent(input$load_graph, {
                req(input$load_graph)
                req(input$load_graph$datapath)
                mc2d <- layout_and_graph_to_mc2d(mc2d_to_df(globals$mc2d), input$load_graph$datapath, metacells = dataset_metacell_names(dataset()), warn_function = function(msg) {
                    showNotification(msg, type = "error")
                }, error_function = function(msg) {
                    showNotification(msg, type = "error")
                })
                req(mc2d)
                globals$mc2d <- mc2d
                shinyjs::show("reset")
            })

            # Projection plots
            output$plot_gene_proj_2d <- render_2d_plotly(input, output, session, dataset, metacell_types, cell_type_colors, gene_modules, globals, source = "proj_manifold_plot") %>%
                bindCache(
                    dataset(),
                    input$color_proj,
                    metacell_types(),
                    cell_type_colors(),
                    input$point_size,
                    input$stroke,
                    input$min_edge_size,
                    input$set_range,
                    input$metacell1,
                    input$metacell2,
                    input$proj_stat,
                    input$expr_range,
                    input$lfp,
                    proj_color_var(input),
                    if (isTRUE(input$color_proj %in% c("Gene module", "Scatter Axis"))) gene_modules(), # the module's genes can change
                    clipboard_changed(),
                    input$graph_name,
                    input$legend_orientation,
                    input$show_legend_projection,
                    globals$mc2d,
                    globals$plotly_format,
                    globals$plotly_width,
                    globals$plotly_height,
                    globals$plotly_scale
                )
        }
    )
}
