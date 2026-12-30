command_file_path <- function(path) {
    fs::path(path, "config", "IMPORT_COMMAND.R")
}

# The import commands without the user's login name and working directory, for the users of the app
read_import_command <- function(file) {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[!grepl('^setwd\\(".*"\\)$', lines)]
    sub("^# Command was run by .* at ([0-9: -]+)$", "# Command was run at \\1", lines)
}

#' Save function call to a file
#'
#' This helper function captures the calling function's arguments and
#' saves them to a specified file.
#'
#' @param command_file name or path of the file to save the command
#' @param call_depth integer specifying how many levels up the call stack to capture (default is 1, which captures the direct caller)
#' @param add_details logical specifying whether to add details about the user and time to the saved command
#'
#' @return invisibly returns the path to the saved file
#'
#' @examples
#' \dontrun{
#' # Inside another function:
#' save_function_call()
#' save_function_call("import.R")
#' }
#' @noRd
save_function_call <- function(command_file = "IMPORT_COMMAND", call_depth = 1, add_details = TRUE, project = NULL) {
    # Get the call from the specified depth in the call stack
    parent_call <- sys.call(-call_depth)

    # Convert to a string with a generous width to avoid unnecessary line breaks
    call_string <- deparse(parent_call, width.cutoff = 500)

    # Combine lines if it's a multi-line string
    if (length(call_string) > 1) {
        call_string <- paste(call_string, collapse = "\n")
    }

    call_string <- paste0("setwd(\"", getwd(), "\")\n", call_string)
    call_string <- paste0("library(MCView)\n\n", call_string)

    if (add_details) {
        call_string <- paste0(call_string, "\n\n# Command was run by ", Sys.info()["user"], " at ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n# MCView version: ", utils::packageVersion("MCView"))
        if (!is.null(project) && fs::file_exists(project_metacells_algorithm_file(project))) {
            mc_version <- readLines(project_metacells_algorithm_file(project))
            call_string <- paste0(call_string, "\n# Metacells algorithm version: ", mc_version)
        }
    }

    if (fs::file_exists(command_file)) {
        fs::file_delete(command_file)
    }

    writeLines(call_string, command_file)
    return(invisible(command_file))
}

# Read a tabular file, with the ids of metacells and samples as text: read as numbers, "007" becomes "7" and "1.10"
# becomes "1.1", and the sample ids 2, 3 index by position.
fread_ids <- function(file, id_columns = c("metacell", "cell_type", "samp_id", "most_similar"), drop = NULL) {
    columns <- names(tgutil::fread(file, nrows = 0))
    categorical_file <- fs::path(fs::path_dir(file), "metadata_categorical.txt")
    if (basename(file) == "metadata.tsv" && file.exists(categorical_file)) { # see serialize_shiny_data()
        id_columns <- c(id_columns, readLines(categorical_file))
    }
    id_columns <- intersect(id_columns, columns)
    df <- tgutil::fread(file, colClasses = list(character = id_columns), drop = intersect(drop, columns))
    df[id_columns] <- lapply(df[id_columns], function(x) replace(x, x == "", NA))
    as_tibble(df, .name_repair = "minimal")
}

# anndata::read_h5ad, failing early when the R anndata package could not convert the Python objects to R.
# This happens with Python anndata >= 0.13 or pandas >= 3.0 (both renamed their classes), and otherwise
# surfaces later as cryptic errors.
read_h5ad <- function(file) {
    adata <- anndata::read_h5ad(file)
    if (!inherits(adata, "AnnDataR6") || !is.data.frame(adata$obs) || !is.character(adata$obs_names)) {
        cli_abort(c(
            "Could not convert {.file {file}} to R objects.",
            "i" = "This happens when the Python used by {.pkg reticulate} has anndata >= 0.13 or pandas >= 3.0, which the R {.pkg anndata} package does not support.",
            "i" = "Install supported versions in that Python environment (e.g. {.code pip install \"anndata<0.13\" \"pandas<3\"}) and try again."
        ))
    }
    adata
}
