# This ugly code defines the titles for plotly subplots
get_plotly_subplot_title <- function(.x) {
    list(
        text = .x,
        font = list(size = 14),
        xref = "paper",
        yref = "paper",
        yanchor = "bottom",
        xanchor = "center",
        align = "center",
        x = 0.5,
        y = 1,
        showarrow = FALSE
    )
}


# Remove unnecessary atributes from plots that were created with ggplotly before converting to WebGL.
# See: see: https://stackoverflow.com/questions/62911241/ggplot2-to-plotly-webgl-warning-suppression-in-r-shiny
sanitize_for_WebGL <- function(p) {
    for (i in 1:length(p$x$data)) {
        if ("hoveron" %in% names(p$x$data[[i]])) {
            p$x$data[[i]]$hoveron <- NULL
        }
    }

    return(p)
}

# Draw the points of a plot that also has other traces (e.g. box plots) with WebGL, when it has many: plotly
# adds an SVG element to the page for every point otherwise (~2 s for 25K points). toWebGL() would also convert
# the lines and polygons, which look different in WebGL. With fewer points the plot stays SVG, so that its
# download as SVG has vector points.
points_to_WebGL <- function(fig, min_points = 5000) {
    is_points <- purrr::map_lgl(fig$x$data, ~ identical(.x$type, "scatter") && identical(.x$mode, "markers"))
    if (sum(purrr::map_int(fig$x$data[is_points], ~ length(.x$x))) >= min_points) {
        fig$x$data[is_points] <- purrr::map(fig$x$data[is_points], function(tr) {
            tr$type <- "scattergl"
            tr$hoveron <- NULL # not an attribute of WebGL traces
            tr
        })
    }
    fig
}

# plotly_build() repeats a trace's hoverinfo for every point (with NA for NA points). Send it
# once per trace. Needed for hoverinfo = "skip" to work, and smaller.
collapse_hoverinfo <- function(p) {
    p <- plotly::plotly_build(p)
    p$x$data <- purrr::map(p$x$data, function(tr) {
        h <- unique(tr$hoverinfo[!is.na(tr$hoverinfo)])
        if (length(tr$hoverinfo) > 1 && length(h) == 1) {
            tr$hoverinfo <- h
        }
        tr
    })
    p
}

# ggplotly writes the hover text of every point as one string ("label: value<br />label: value..."),
# so the labels are sent once per point. Send them once per trace instead, as a hovertemplate.
# The points' customdata must be df[[id]] (unique values). It is replaced by the point's values of
# c(id, fields) as strings, which `template` shows with %{customdata[0]}, %{customdata[1]}, ...
# (%{x:.3~r}, %{y} and %{fullData.name} for the trace name can be used too). Click and selection
# observers get the id with plotly_event_ids().
# `build`: FALSE when the figure is already built
set_hovertemplate <- function(fig, df, id, fields, template, build = TRUE) {
    if (build) {
        fig <- plotly::plotly_build(fig)
    }
    values <- do.call(cbind, lapply(df[c(id, fields)], as.character))
    with_customdata <- !purrr::map_lgl(fig$x$data, ~ is.null(.x$customdata))
    ids <- purrr::map(fig$x$data[with_customdata], ~ unlist(.x$customdata))
    # the rows of each trace's points, with one match() for all the traces (e.g. a trace per cell type)
    rows <- split(match(unlist(ids), df[[id]]), factor(rep(seq_along(ids), lengths(ids)), levels = seq_along(ids)))
    fig$x$data[with_customdata] <- purrr::map2(fig$x$data[with_customdata], rows, function(tr, rows) {
        customdata <- values[rows, , drop = FALSE]
        # the trace's own ids, also for points that aren't in df (their other values are NA)
        customdata[, 1] <- as.character(unlist(tr$customdata))
        # as paste() and glue() write them in hover texts
        customdata[is.na(customdata)] <- "NA"
        # a field with the same value for all the trace's points (e.g. the cell type of a trace
        # per cell type, or p-values that weren't computed) is written in its template instead,
        # unless plotly would read a part of it as a placeholder ("%{...}")
        constant <- c(FALSE, vapply(seq_len(ncol(customdata))[-1], function(j) {
            nrow(customdata) > 0 && all(customdata[, j] == customdata[1, j]) && !grepl("%{", customdata[1, j], fixed = TRUE)
        }, TRUE))
        index <- cumsum(!constant) - 1
        tr$hovertemplate <- template
        placeholders <- gregexpr("%\\{customdata\\[[0-9]+\\]\\}", template)
        regmatches(tr$hovertemplate, placeholders) <- lapply(regmatches(template, placeholders), function(ph) {
            j <- as.integer(gsub("\\D", "", ph)) + 1
            ifelse(constant[j], customdata[1, j], sprintf("%%{customdata[%d]}", index[j]))
        })
        tr$customdata <- customdata[, !constant, drop = FALSE]
        tr$text <- NULL
        tr$hoverinfo <- NULL
        tr
    })
    fig
}

# See https://github.com/plotly/plotly.js/issues/4999
arrange_2d_proj_tooltip <- function(fig) {
    if (fig$x$data[[1]]$mode == "lines") {
        fig$x$data[[1]]$hoverinfo <- "none"
        point_data <- fig$x$data[2:length(fig$x$data)]
        point_data_no_legend <- purrr::map(point_data, ~ {
            .x$showlegend <- FALSE
            .x
        })
        fig$x$data <- c(point_data, fig$x$data[1], point_data_no_legend)
    }
    return(fig)
}

rm_plotly_grid <- function(fig) {
    fig %>%
        plotly::layout(xaxis = list(showgrid = FALSE), yaxis = list(showgrid = FALSE))
}


sanitize_plotly_buttons <- function(p,
                                    buttons = c("select2d", "lasso2d", "hoverClosestCartesian", "hoverCompareCartesian", "toggleSpikelines"),
                                    ...) {
    p %>% plotly::config(
        displaylogo = FALSE,
        modeBarButtonsToRemove = buttons,
        ...
    )
}

# Plots with the same ... (what sets the axes) keep the user's zoom and drag mode when they are drawn again:
# see inst/app/www/keep_zoom.js
keep_zoom <- function(fig, ...) {
    fig$x$zoomKey <- rlang::hash(list(...))
    fig
}

sanitize_plotly_download <- function(p, globals) {
    to_image_options <- list(format = globals$plotly_format, width = globals$plotly_width, height = globals$plotly_height, scale = globals$plotly_scale)
    # (done here because all our plotly outputs pass through this function)
    attr(p$x, "TOJSON_FUNC") <- plotly_to_json
    # renderPlotly() builds the figure (plotly_build()), and the widget built it once more, to the same result,
    # when shiny wrote it: ~0.15 s for the points of 25K metacells
    p$preRenderHook <- NULL
    # By default plotly sends every hover, relayout and redraw of a plot to the server as an input,
    # and shiny goes over all the outputs of the session for each input it receives. Send only
    # the events that MCView observes (click, selection and restyle).
    for (event in c("plotly_hover", "plotly_relayout", "plotly_brushed", "plotly_brushing", "plotly_clickannotation", "plotly_doubleclick", "plotly_afterplot", "plotly_sunburstclick")) {
        p <- plotly::event_unregister(p, event)
    }
    p %>% plotly::config(
        toImageButtonOptions = to_image_options
    )
}

# plotly's own serializer (plotly:::to_JSON) writes numbers with 15-17 significant digits. 6 are
# plenty for drawing (hover texts are formatted in R), make the plots' JSON ~10% smaller and are
# faster to write.
# Neither shiny nor shiny-server compress what they send to the browser, and the plots of 25K metacells
# are 1.5-2.7 MB each. Send large ones compressed (3-4 times smaller, ~20 ms); inst/app/www/plot_data.js
# decompresses them.
plotly_to_json <- function(x, ..., min_gzip_bytes = 100000) {
    json <- jsonlite::toJSON(x, digits = I(6), auto_unbox = TRUE, force = TRUE, null = "null", na = "null", time_format = "%Y-%m-%d %H:%M:%OS6", ...)
    if (nchar(json, "bytes") < min_gzip_bytes || is.null(shiny::getDefaultReactiveDomain()) || !getShinyOption("mcview_compress_plots", TRUE)) {
        return(json)
    }
    # gzfile() rather than memCompress(), whose compression level can't be set: the default one takes 5 times longer
    file <- tempfile()
    on.exit(unlink(file))
    con <- gzfile(file, "wb", compression = 1)
    writeBin(charToRaw(enc2utf8(json)), con)
    close(con)
    base64 <- gsub("\n", "", jsonlite::base64_enc(readBin(file, "raw", file.size(file))), fixed = TRUE)
    jsonlite::toJSON(list(gzip = base64), auto_unbox = TRUE)
}

plotly_text_plot <- function(text) {
    p <- ggplot() +
        annotate("text",
            x = 1,
            y = 1,
            label = text
        ) +
        theme_void()
    return(plotly::ggplotly(p))
}
