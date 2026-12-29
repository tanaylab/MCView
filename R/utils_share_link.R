# The name of the tab that a link opens (see inst/app/www/share_link.js), or NULL when the link has no tab or the dataset has
# no data for it. url_search: the part of the URL from the "?"
link_tab <- function(url_search, dataset) {
    tab <- parseQueryString(url_search %||% "")$tab
    names(purrr::keep(tab_defs[available_tabs(dataset)], ~ identical(.x$module_name, tab))) %>% purrr::pluck(1)
}

# What the link says about an input of the tab, or NULL
link_param <- function(session, id) {
    params <- parseQueryString(isolate(session$clientData$url_search) %||% "")
    # (several values are given as several parameters of this name)
    if (identical(session$ns(id), paste0(params$tab, "-", id))) unlist(params[names(params) == id], use.names = FALSE)
}

# The value that the link gives to an input of the tab that is rendered with its choices, or default when it gives none or it
# is not one of the choices. (The other inputs are set by share_link.js.)
# An output that is cached (bindCache) must call it outside of its renderer, and have the result in its key: the renderer runs
# for one of the users, and only that user would be told that the link has something that is not in the app.
link_value <- function(session, id, choices, default) {
    value <- link_param(session, id)
    if (is.null(value)) {
        return(default)
    }
    # (rendered again before the browser sent its value, or in another mode: tell only the first time)
    first <- !(id %in% session$userData$link_values)
    session$userData$link_values <- union(session$userData$link_values, id)
    missing <- setdiff(value, choices)
    if (first && length(missing) > 0) {
        showNotification(glue("\"{paste(missing, collapse = '\", \"')}\", which is in the link, is not in this app"), type = "warning", duration = 8)
    }
    if (length(missing) < length(value)) intersect(value, choices) else default
}
