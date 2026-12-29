download_modal_reactives <- function(input, output, session, globals) {
    dl_text <- glue("
    Then, run the following lines in R (make sure that you are at the download directory):

    ```r
    # install dependencies if needed
    if (!require('remotes')) install.packages('remotes')
    if (!require('MCView')) remotes::install_github('tanaylab/MCView', ref = remotes::github_release())

    # unzip the project
    zip::unzip('MCView-{basename(project)}.zip')

    # run the app
    MCView::run_app('{basename(project)}', launch.browser = TRUE)
    ```
    ")
    dl_text <- markdown::markdownToHTML(text = dl_text, fragment.only = TRUE)
    Encoding(dl_text) <- "UTF-8"
    dl_text <- HTML(dl_text)

    observeEvent(
        input$download_modal,
        showModal(modalDialog(
            title = "Run MCView locally",
            "To run this app on your own computer (Linux or Mac*, with R), download it with the button below:",
            br(),
            br(),
            downloadButton("download_bundle", "Download", style = "align-items: center;"),
            br(),
            br(),
            dl_text,
            "* It is possible to run on a windows machine using WSL",
            easyClose = TRUE
        ))
    )

    output$download_bundle <- downloadHandler(
        filename = function() {
            glue("MCView-{basename(project)}.zip")
        },
        content = function(file) {
            # in a forked process: zipping a large project takes tens of seconds, and would block the other sessions
            future_promise(download_project(file, project), seed = NULL)
        }
    )
}

download_data_modal_reactives <- function(input, output, session, globals) {
    # built when the dialog is opened: the import commands can be tens of MB, and converting them
    # to HTML took most of the session start in such apps
    observeEvent(input$download_data_modal, {
        creation_text <- ""
        if (fs::file_exists(command_file_path(project)) && !(!is.null(config$show_command) && !config$show_command) && !config$light_version) {
            cmd_text <- read_import_command(command_file_path(project))
            cmd_text <- paste0(cmd_text, collapse = "\n")
            cmd_text <- paste0("```r\n", cmd_text, "\n```")
            creation_text <- glue("The MCView app was created using the following commands:\n\n{cmd_text}")
            creation_text <- markdown::markdownToHTML(text = creation_text, fragment.only = TRUE)
            Encoding(creation_text) <- "UTF-8"
            creation_text <- HTML(creation_text)
        }

        if (file.exists(source_metacells_file_path(project))) {
            file_size <- fs::file_info(source_metacells_file_path(project), follow = TRUE)$size
            if (!is.na(file_size)) {
                dialog <- modalDialog(
                    title = "Download data",
                    "The metacells that this app was created from (the UMIs of each gene in each metacell, and annotations), as an AnnData (.h5ad) file, which can be read with the anndata package of Python:",
                    br(),
                    br(),
                    downloadButton("download_mc_data", glue("Download ({file_size})"), style = "align-items: center;"),
                    br(),
                    br(),
                    creation_text,
                    easyClose = TRUE
                )
            }
        } else {
            dialog <- modalDialog(
                title = "Download data",
                "The data file (metacells h5ad) is not included in this app.",
                br(),
                "(For the app's author: run the import commands with copy_source_file=TRUE to include it.)",
                br(),
                br(),
                creation_text,
                easyClose = TRUE
            )
        }

        showModal(dialog)
    })

    output$download_mc_data <- downloadHandler(
        filename = function() {
            glue("{basename(project)}_metacells.h5ad")
        },
        content = function(file) {
            fs::file_copy(source_metacells_file_path(project), file)
            invisible(file)
        }
    )
}
