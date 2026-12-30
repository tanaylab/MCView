#' zip the current project
#'
#' The project is zipped in place, so several downloads can run at the same time.
#'
#' @return path to the zip file
#'
#' @noRd
download_project <- function(file, project) {
    project <- fs::path_abs(project)

    # zip links to the project's files, without a data file that doesn't exist here (a broken link, which zip() fails on)
    # and with the import commands that the users of the app can see
    root <- withr::local_tempdir()
    copy <- fs::path(root, fs::path_file(project))
    fs::dir_create(fs::path(copy, "config"))
    files <- fs::dir_ls(project, all = TRUE)
    files <- c(files[fs::path_file(files) != "config"], fs::dir_ls(fs::path(project, "config"), all = TRUE, fail = FALSE))
    files <- files[file.exists(files) & files != command_file_path(project)]
    fs::link_create(files, fs::path(copy, fs::path_rel(files, project)))
    if (fs::file_exists(command_file_path(project))) {
        writeLines(read_import_command(command_file_path(project)), command_file_path(copy))
    }

    zip::zip(file,
        fs::path_file(project),
        root = root,
        include_directories = TRUE,
        recurse = TRUE,
        mode = "cherry-pick",
        compression_level = 1
    )

    invisible(file)
}
