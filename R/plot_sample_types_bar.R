plot_sample_stacked_types <- function(dataset, globals, metacell_types, cell_type_colors, input) {
    plotly::renderPlotly({
        # wait for the "Order by" choices (set by the server)
        req(input$sample_types_ordering)
        validate(need(has_samples(dataset()), "This dataset has no samples."))
        samp_mc_count <- get_samp_mc_count(dataset())
        mc_types <- metacell_types() %>%
            select(metacell, cell_type) %>%
            deframe()
        mc_types <- mc_types[colnames(samp_mc_count)]
        # rowsum rather than tgs_matrix_tapply, which forks worker processes (see get_cell_types_mat)
        samp_mc_count <- t(rowsum(t(samp_mc_count), mc_types, na.rm = TRUE))

        samp_types <- samp_mc_count %>%
            as.data.frame() %>%
            rownames_to_column("Sample") %>%
            gather("cell_type", "n", -Sample) %>%
            group_by(Sample) %>%
            mutate(`Fraction` = n / sum(n)) %>%
            as_tibble()


        samp_types <- samp_types %>%
            mutate(
                `Cell type` = factor(cell_type, levels = cell_type_colors()$cell_type),
                `# of cells` = n
            )

        if (input$sample_types_ordering == "Default") {
            fracs_mat <- samp_mc_count / rowSums(samp_mc_count)
            ord <- slanter::slanted_orders(fracs_mat)
            samp_types <- samp_types %>%
                mutate(
                    Sample = factor(Sample, levels = rownames(fracs_mat)[ord$rows])
                )
            xlab <- "Sample"
        } else {
            samp_md <- get_samp_metadata(dataset())
            req(input$sample_types_ordering %in% colnames(samp_md))
            samp_ord <- samp_md %>%
                arrange(!!sym(input$sample_types_ordering)) %>%
                pull(samp_id)

            samp_types <- samp_types %>%
                mutate(
                    Sample = factor(Sample, levels = samp_ord),
                    # (the value of each bar's sample: this recycled the values in the order of samp_md)
                    `# of cells` = paste0(`# of cells`, paste0("\n", input$sample_types_ordering, ": ", samp_md[[input$sample_types_ordering]][match(Sample, samp_md$samp_id)]))
                )
            xlab <- input$sample_types_ordering
        }

        # bars of zero height are not drawn: don't send them (~half of the bars)
        p <- samp_types %>%
            filter(n > 0) %>%
            ggplot(aes(x = Sample, y = `Fraction`, fill = `Cell type`, customdata = Sample, tooltip_text = `# of cells`)) +
            geom_col() +
            scale_fill_manual(name = "", values = cell_type_colors() %>%
                select(cell_type, color) %>%
                deframe()) +
            theme(
                panel.grid.minor = element_blank(),
                panel.grid.major = element_blank(),
                axis.text.x = element_blank(),
                axis.ticks.x = element_blank()
            ) +
            scale_y_continuous(expand = c(0, 0)) +
            ylab("Fraction") +
            xlab(xlab) +
            guides(fill = "none")

        p <- plotly::ggplotly(p, source = "samp_types_plot") %>%
            sanitize_plotly_buttons() %>%
            sanitize_plotly_download(globals)

        return(p)
    }) %>% bindCache(dataset(), metacell_types(), cell_type_colors(), input$sample_types_ordering, globals$plotly_format, globals$plotly_width, globals$plotly_height, globals$plotly_scale)
}
