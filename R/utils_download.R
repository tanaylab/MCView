#' zip the current project
#'
#' The project is zipped in place, so several downloads can run at the same time.
#'
#' @return path to the zip file
#'
#' @noRd
download_project <- function(file, project) {
    project <- fs::path_abs(project)
    zip::zip(file,
        fs::path_file(project),
        root = fs::path_dir(project),
        include_directories = TRUE,
        recurse = TRUE,
        mode = "cherry-pick",
        compression_level = 1
    )

    invisible(file)
}
