# Adapted from https://stefanengineering.com/2019/07/06/delete-rows-from-shiny-dt-datatable/

#' A column of delete buttons for each row in the data frame for the first column
#'
#' @param df data frame
#' @return A DT::datatable with escaping turned off that has the delete buttons in the first column and \code{df} in the other
#'
#' @noRd
delete_button_column <- function(df, id, ns, ...) {
    # function to create one action button as string
    f <- function(i) {
        # https://shiny.rstudio.com/articles/communicating-with-js.html
        as.character(actionButton(paste(id, i, sep = "_"),
            label = NULL, icon = icon("trash"),
            onclick = paste0('Shiny.setInputValue(\"', ns("delete_pressed"), '\",  this.id, {priority: "event"})')
        ))
    }

    delete_col <- unlist(lapply(df$metacell, f))

    # Return a data table
    DT::datatable(cbind(df, delete = delete_col),
        # Need to disable escaping for html as string to work
        escape = FALSE,
        options = list(
            columnDefs = list(list(targets = 2, sortable = FALSE)),
            pageLength = 20
        )
    )
}

dt_selector_column <- function(df, id, ns, choices, ...) {
    # function to create selector
    f <- function(i, selected) {
        selectInput(ns(paste(id, i, sep = "_")), choices = choices, selected = selected, width = "150px", label = "") %>% as.character()
    }

    select_col <- purrr::map2(df$metacell, df$cell_type, f) %>% unlist()

    return(cbind(df %>% select(-cell_type), select = select_col))
}


#' Server-side DT filter that does not return the indices of all filtered rows
#'
#' DT sends them on every draw and the browser sends them back as
#' input$<id>_rows_all. For tables with ~1M rows this is ~10MB per draw. Use only
#' for tables that don't use input$<id>_rows_all or multiple row selection.
#'
#' @noRd
dt_filter_without_rows_all <- function(data, params) {
    res <- tryCatch(utils::getFromNamespace("dataTablesFilter", "DT")(data, params), error = function(e) NULL)
    if (is.null(res)) {
        # dataTablesFilter is internal to DT: if it was renamed or changed, filter as renderDT does by default
        return(eval(formals(DT::renderDT)$funcFilter, asNamespace("DT"))(data, params))
    }
    res$DT_rows_all <- list()
    res
}

# DT options of a table that lists metacells: with more than 500 (e.g. a selection of a large projection) it is
# paged, because the browser needs seconds to add thousands of rows to the page
metacell_table_options <- function(n_metacells, empty_message, ...) {
    paged <- n_metacells > 500
    list(
        dom = if (paged) "tip" else "t",
        paging = paged,
        pageLength = 500,
        language = list(emptyTable = empty_message, info = "Showing _START_ to _END_ of _TOTAL_ metacells"),
        ...
    )
}

#' Extracts the row id number from the id string
#' @param idstr the id string formated as id_INDEX
#'
#' @noRd
#' @return INDEX from the id string id_INDEX
parse_delete_event <- function(idstr) {
    res <- as.integer(sub(".*_([0-9]+)", "\\1", idstr))
    if (!is.na(res)) res
}
