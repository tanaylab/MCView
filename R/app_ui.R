#' The application User-Interface
#'
#' @param request Internal parameter for `{shiny}`.
#'     DO NOT REMOVE.
#' @import shiny
#' @noRd
app_ui <- function(request) {
    # the UI of the tabs that some dataset has the data for (or that the config lists): building and
    # rendering the UI of every tab took ~0.1 s per tab
    tabs <- union(config$tabs, unlist(purrr::map(dataset_ls(project), available_tabs)))
    modules <- purrr::map_chr(tab_defs[names(tab_defs) %in% tabs], "module_name")

    ui_sidebar_funcs <- purrr::map(modules, ~ {
        func_name <- glue("mod_{.x}_sidebar_ui")
        if (!exists(func_name)) {
            return(NULL)
        } else {
            return(get(func_name))
        }
    })

    cond_panels <- purrr::map2(
        modules,
        ui_sidebar_funcs,
        function(mod, func) {
            if (is.null(func)) {
                return(NULL)
            } else {
                # start hidden: shiny evaluates the condition only after it reports
                # which outputs are visible, so a visible panel would render all of
                # its outputs on page load
                conditionalPanel(
                    condition = glue("input.tab_sidebar == '{mod}'"),
                    func(mod),
                    style = "display: none;"
                )
            }
        }
    )

    sidebar <- do.call(
        shinydashboard::dashboardSidebar,
        c(
            list(div(
                id = "tab_sidebar_help",
                shinydashboard::sidebarMenuOutput("menu")
            )),
            list(tags$hr()),
            cond_panels
        )
    )

    right_sidebar <- shinydashboardPlus::dashboardControlbar(
        width = 400,
        skin = if (is_new_look()) "light" else "dark",
        shinydashboardPlus::controlbarMenu(
            shinydashboardPlus::controlbarItem(
                "Tabs",
                checkboxGroupInput(
                    "selected_tabs",
                    label = "Tabs",
                    choices = names(tab_defs)[names(tab_defs) %in% tabs],
                    selected = intersect(config$tabs, names(tab_defs)),
                ),
                actionButton("update_tabs", "Update Tabs")
            ),
            shinydashboardPlus::controlbarItem(
                "Datasets",
                selectInput("dataset", label = "Dataset", choices = dataset_ls(project), selected = dataset_ls(project)[1], multiple = FALSE, selectize = FALSE)
            ),
            shinydashboardPlus::controlbarItem(
                "Options",
                checkboxInput("expr_percent", "Expression in %", value = FALSE),
                helpText("For the images that the camera button of the plots downloads (it appears at the top of each plot). An empty width or height is the size on the screen."),
                selectInput("plotly_format", label = "Download format", choices = c("png", "svg", "jpeg", "webp"), selected = "svg"),
                numericInput("plotly_width", label = "Download width (px)", value = NULL, min = 700, max = 10000, step = 100),
                numericInput("plotly_height", label = "Download height (px)", value = NULL, min = 450, max = 10000, step = 100),
                numericInput("plotly_scale", label = "Download scale", value = 1, min = 0.1, max = 10, step = 0.1)
            ),
            shinydashboardPlus::controlbarItem(
                "Theme",
                shinydashboardPlus::skinSelector()
            )
        )
    )

    ui_funcs <- purrr::map(modules, ~ {
        func_name <- glue("mod_{.x}_ui")
        if (!exists(func_name)) {
            return(NULL)
        } else {
            return(get(func_name))
        }
    })

    tab_items <- div( # shinydashboard::tabItems
        class = "tab-content",
        purrr::map2(
            modules,
            ui_funcs,
            function(mod, func) {
                if (!is.null(func)) {
                    shinydashboard::tabItem(tabName = mod, func(mod))
                }
            }
        )
    )

    body <- shinydashboard::dashboardBody(
        tab_items
    )

    app_title <- config$title
    if (is.null(app_title) || app_title == "MCView") {
        if (length(dataset_ls(project)) == 1) {
            app_title <- dataset_ls(project)[1]
            config$title <- app_title
        } else {
            app_title <- glue("MCView {version}", version = utils::packageVersion("MCView"))
        }
    }

    app_footer <- glue("MCView {version}", version = utils::packageVersion("MCView"))
    if (!is.null(config$metacells_version)) {
        app_footer <- glue("{app_footer} | {config$metacells_version}")
    }

    dashboard_page <- shinydashboardPlus::dashboardPage(
        title = app_title,
        shinydashboardPlus::dashboardHeader(
            title = app_title,
            controlbarIcon = icon("gears", title = "Settings: tabs, dataset, format of downloaded plots and theme"),
            tags$li(
                class = "dropdown",
                style = if (is_new_look()) "margin: 8px 0;" else "margin-top: 7.5px; margin-bottom: 7.5px;",
                look_button(),
                header_button("copy_link", "Copy link", title = "Copy a link that opens this tab with the same dataset, genes, colors and comparison"),
                header_button("clipboard_modal", "Clipboard", title = "A list of metacells to filter or color plots by"),
                header_button("download_data_modal", "Download data", title = "Download the metacells data as an AnnData (h5ad) file"),
                header_button("download_modal", "Run locally", title = "Download the app and run it on your computer")
            )
        ),
        sidebar = sidebar,
        body = body,
        controlbar = right_sidebar,
        preloader = list(html = tagList(waiter::spin_1(), h4("Loading MCView..."), h5(config$title)), color = if (is_new_look()) "#eef2f5" else "#333e48"),
        footer = shinydashboardPlus::dashboardFooter(
            left = app_footer,
            right = glue("(C) Weizmann Institute of Science, 2020-{year}", year = format(Sys.time(), "%Y"))
        ),
    )

    screen_size_jscode <-
        '$(document).on("shiny:connected", function(e) {
         var screenWidth = screen.width;
         var screenHeight = screen.height;
        Shiny.onInputChange("screen_width", screenWidth)
        Shiny.onInputChange("screen_height", screenHeight)
        });
    '

    # Make the generic_box() boxes resizable, as shinyjqui::jqui_resizable() does, once shiny bound
    # the outputs of the page, and again when renderUI adds boxes
    resizable_boxes_jscode <- '(function() {
        var timer = null;
        $(document).on("shiny:bound", function() {
            if (timer) return;
            timer = setTimeout(function() {
                timer = null;
                shinyjqui.msgCallback({ui: ".jqui-resizable:not(.ui-resizable)", type: "interaction", func: "resizable", operation: "enable", options: {}});
            }, 10);
        });
    })();'

    profiler <- NULL
    if (!is.null(config$profile) && config$profile) {
        if (!requireNamespace("profvis", quietly = TRUE)) {
            stop("Please install profvis R package in order to use profiling")
        }
        profiler <- profvis::profvis_ui("profiler")
    }

    tagList(
        profiler,
        tags$script(screen_size_jscode),
        # (shinyjqui's scripts: those jqui_resizable() adds)
        htmltools::findDependencies(shinyjqui::jqui_resizable(tags$div())),
        tags$script(HTML(resizable_boxes_jscode)),
        shinyjs::useShinyjs(), # Set up shinyjs
        golem_add_external_resources(),
        if (is_new_look()) {
            shinybusy::add_busy_spinner(spin = "fading-circle", color = "#1f6391", position = "bottom-right", timeout = 100)
        } else {
            shinybusy::add_busy_spinner(spin = "breeding-rhombus", position = "bottom-right", timeout = 100)
        },
        dashboard_page
    )
}

header_button <- function(input_id, label, title) {
    if (is_new_look()) {
        return(actionButton(input_id, label, title = title))
    }
    tagAppendAttributes(shinyWidgets::actionBttn(
        inputId = input_id,
        label = label,
        icon = NULL,
        color = "default",
        size = "sm",
        block = FALSE,
        no_outline = FALSE
    ), title = title)
}

# The button that switches between the looks (see inst/app/www/look.js), and the input that tells the session which look
# its page has
look_button <- function() {
    tagList(
        div(style = "display: none;", tagAppendAttributes(textInput("look", NULL, value = if (is_new_look()) "new" else "previous"), autocomplete = "off", .cssSelector = "input")),
        if (is_new_look()) {
            header_button("switch_look", "Previous look", "Go back to the previous look of MCView. The same tab opens, with the same genes, colors and comparison")
        } else {
            tagList(
                header_button("switch_look", "New look", "Try the new look of MCView. The same tab opens, with the same genes, colors and comparison. You can go back at any time"),
                # (in a narrow window the buttons stay in one row)
                tags$style(HTML("
                    @media (max-width: 800px) { .main-header .bttn-unite.bttn-sm { padding: 5px 7px; } }
                    @media (max-width: 480px) { .main-header .bttn-unite.bttn-sm { padding: 5px 4px; margin: 0; font-size: 12px; } .main-header .navbar-custom-menu > .navbar-nav > li > a { padding-left: 6px; padding-right: 6px; } }
                    @media (max-width: 380px) { .main-header .bttn-unite.bttn-sm { padding: 5px 2px; font-size: 11px; } }
                "))
            )
        }
    )
}

#' Add external Resources to the Application
#'
#' This function is internally used to add external
#' resources inside the Shiny application.
#'
#' @import shiny
#' @importFrom golem add_resource_path activate_js favicon bundle_resources
#' @noRd
golem_add_external_resources <- function() {
    add_resource_path(
        "www", app_sys("app/www")
    )

    # the scripts of both looks, and the styles of the previous one (mcview.css)
    resources <- bundle_resources(path = app_sys("app/www"), app_title = config$title)
    if (is_new_look()) {
        add_resource_path("www_new_look", app_sys("app/www_new_look"))
        resources <- c(
            purrr::discard(resources, ~ inherits(.x, "shiny.tag")),
            list(tags$script(src = "www_new_look/sidebar_sections.js"), tags$script(src = "www_new_look/dialogs.js"), tags$script(src = "www_new_look/controls.js"), tags$link(href = "www_new_look/mcview.css", rel = "stylesheet"))
        )
    }

    tags$head(
        favicon(),
        resources
        # Add here other external resources
        # for example, you can add shinyalert::useShinyalert()
    )
}
