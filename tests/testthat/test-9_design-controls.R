# The ids of the inputs of a tab, in its page and its sidebar
tab_input_ids <- function(module) {
    ui <- list(get(paste0("mod_", module, "_ui"))(module), if (exists(paste0("mod_", module, "_sidebar_ui"))) get(paste0("mod_", module, "_sidebar_ui"))(module))
    html <- paste(purrr::map_chr(purrr::compact(ui), as.character), collapse = "\n")
    ids <- regmatches(html, gregexpr("\\sid=\"[^\"]+\"", html))[[1]]
    list(html = html, ids = sub(paste0("^", module, "-"), "", sub("\\sid=\"([^\"]+)\"", "\\1", ids)))
}

radio_values <- function(ui, id) {
    radios <- regmatches(ui$html, gregexpr(paste0("<input type=\"radio\"[^>]*name=\"", id, "\"[^>]*>"), ui$html))[[1]]
    sort(sub(".*value=\"([^\"]*)\".*", "\\1", radios))
}

test_that("the controls that links set are in their tabs once, with the same values", {
    assign("config", list(light_version = FALSE), envir = globalenv())
    withr::defer(rm("config", envir = globalenv()))
    axes <- c("x_axis_type", "x_axis_var", "y_axis_type", "y_axis_var", "color_by_type", "color_by_var")
    projection <- c("color_proj", "color_proj_gene", "color_proj_metadata", "color_proj_gene_module")
    comparison <- c("mode", "metacell1_select", "metacell2_select", "switch_metacells", "filter_by_clipboard")
    ids <- list(
        gene_mc = c(axes, projection, "scatter_axis_proj", "show_legend_scatter", "show_legend_projection", "show_correlations"),
        manifold = c(projection, "show_legend_projection", "recompute", "reset", "genes_per_anchor", "random_seed", "download_graph"),
        annotate = c(axes, projection, comparison, "show_correlations"),
        gene_modules = c(axes, comparison),
        mc_mc = c(comparison, "projection_selectors", "projection_color_selectors", "show_diff_expr_table"),
        query = c(projection, "mode", "diff_select", "axis_type", "axis_var", "color_by_type", "color_by_var"),
        atlas = c(projection, "color_by_scale", "query_threshold", "metacell_selector", "cell_type_selector"),
        cell_type = c("boxplot_axis_type", "boxplot_axis_var", "x_axis_type", "facet_by", "plot_type", "coord_flip", "log_scale", "custom_ylim", "show_correlations"),
        samples = c(axes, "color_proj", "sample_types_ordering")
    )
    for (look in c("previous", "new")) {
        withr::local_options(mcview_new_look = look == "new")
        purrr::iwalk(ids, function(expected, module) {
            found <- tab_input_ids(module)$ids
            expect_equal(as.vector(table(factor(found[found %in% expected], levels = expected))), rep(1, length(expected)), info = paste(look, module))
        })
        expect_equal(radio_values(tab_input_ids("gene_mc"), "gene_mc-x_axis_type"), c("Gene", "Gene module", "Metadata"))
        expect_equal(radio_values(tab_input_ids("gene_mc"), "gene_mc-scatter_axis_proj"), c("x", "y"))
        expect_equal(radio_values(tab_input_ids("cell_type"), "cell_type-x_axis_type"), c("cell_types", "metadata"))
        expect_equal(radio_values(tab_input_ids("mc_mc"), "mc_mc-mode"), c("Groups", "MCs", "Types"))
    }
})

test_that("the sidebar of a heatmap has all its inputs, once", {
    withr::defer(rm("config", envir = globalenv()))
    ids <- function() {
        html <- as.character(tagList(heatmap_sidebar("h", checkboxInput("h-use_markers", "Use Markers"), show_fitted_filter = TRUE), heatmap_box("h")))
        found <- regmatches(html, gregexpr("\\sid=\"h-[^\"]+\"", html))[[1]]
        found <- sub(".*\"h-([^\"]+)\"", "\\1", found)
        expect_false(anyDuplicated(found) > 0)
        found
    }
    always <- c("cell_type_list", "metadata_list", "force_cell_type", "metadata_order_var", "metadata_order_cell_type_var", "enable_categorical_filter", "categorical_filter_ui", "selected_marker_genes", "download_genes", "download_matrix", "brush_action", "mat_value_ui", "use_markers")
    for (look in c("previous", "new")) {
        withr::local_options(mcview_new_look = look == "new")
        assign("config", list(light_version = TRUE), envir = globalenv())
        expect_in(always, ids())
        assign("config", list(light_version = FALSE), envir = globalenv())
        expect_in(c(always, "genes_to_add", "max_gene_num", "update_genes", "show_only_fitted", "include_lateral", "include_noisy", "include_metadata"), ids())
    }
})

test_that("the chosen cell types stay when only a color changes", {
    withr::local_options(mcview_new_look = TRUE)
    app <- local_toy_app()
    testServer(mod_cell_type_server, args = c(list(id = "cell_type"), app), {
        selected <- function() {
            html <- output$cell_type_selector_ui$html
            options <- regmatches(html, gregexpr("<option[^>]*>", html))[[1]]
            sub(".*value=\"([^\"]*)\".*", "\\1", options[grepl("selected", options)])
        }
        types <- as.character(cell_types_in_order(cell_type_colors(), metacell_types()$cell_type))
        session$setInputs(x_axis_type = "cell_types")
        expect_setequal(selected(), types)
        session$setInputs(boxplot_cell_types = types)
        session$setInputs(boxplot_cell_types = types[1])
        colors <- cell_type_colors()
        colors$color[1] <- "#123456"
        cell_type_colors(colors)
        session$flushReact()
        expect_match(output$cell_type_selector_ui$html, "#123456")
        expect_equal(selected(), types[1])
    })
})
