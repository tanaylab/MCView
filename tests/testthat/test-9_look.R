# The previous look and the new one, which users choose with a button

test_that("the look is the choice in the user's cookie, then the setting of the server, then the previous look", {
    look <- function(cookie = NULL) requested_look(list(HTTP_COOKIE = cookie))
    for (setting in list(NA, "", "false", "true", "TRUE")) {
        withr::local_envvar(MCVIEW_NEW_LOOK = setting)
        default <- if (setting %in% c("true", "TRUE")) "new" else "previous"
        expect_equal(look(), default)
        expect_equal(look("a=1; mcview_look_notice=1"), default)
        expect_equal(look("not_mcview_look=new; mcview_look=newer"), default)
        expect_equal(look("a=1; mcview_look=previous"), "previous")
        expect_equal(look("mcview_look=new"), "new")
        expect_equal(look("a=1; mcview_look=new; b=2"), "new")
    }
})

test_that("a session has the look of its page, also while a page of the other look is built", {
    expect_false(is_new_look())
    expect_true(with_look("new", is_new_look()))
    expect_false(is_new_look())
    for (look in c("previous", "new")) {
        in_module <- NULL
        testServer(function(input, output, session) {
            session$userData$look <- look
            moduleServer("x", function(input, output, session) in_module <<- is_new_look())
        }, {
            expect_equal(is_new_look(), look == "new")
            expect_equal(with_look("new", is_new_look()), look == "new")
        })
        expect_equal(in_module, look == "new")
    }
})

test_that("each look has its own button, scripts and styles", {
    withr::defer(rm("config", envir = globalenv()))
    assign("config", list(title = "x"), envir = globalenv())
    page <- function(look) with_look(look, htmltools::renderTags(tagList(look_button(), golem_add_external_resources())))
    text <- function(page) paste(page$head, page$html)
    scripts <- function(page) unlist(purrr::map(page$dependencies, "script"))
    previous <- page("previous")
    new <- page("new")
    expect_match(text(previous), ">New look<")
    expect_match(text(previous), "id=\"look\"[^>]*value=\"previous\"")
    expect_match(text(previous), "href=\"www/mcview.css\"", fixed = TRUE)
    expect_no_match(text(previous), "www_new_look")
    expect_match(text(new), "id=\"switch_look\"")
    expect_match(text(new), "id=\"look\"[^>]*value=\"new\"")
    expect_match(text(new), "www_new_look/mcview.css")
    expect_no_match(text(new), "\"www/mcview.css")
    for (p in list(previous, new)) expect_in(c("look.js", "share_link.js"), scripts(p))
})

test_that("the controls are below the plots and in the sidebar in the previous look, and above the plots in the new one", {
    withr::defer(rm("config", envir = globalenv()))
    assign("config", list(light_version = FALSE), envir = globalenv())
    ui <- function(look) {
        with_look(look, purrr::map_chr(list(
            genes = mod_gene_mc_ui("x"), manifold = mod_manifold_ui("x"), cell_type = mod_cell_type_ui("x"), mc_mc = mod_mc_mc_ui("x"),
            query = mod_query_ui("x"), atlas = mod_atlas_ui("x"), annotate = mod_annotate_ui("x"), heatmap = heatmap_box("x")
        ), as.character))
    }
    expect_false(any(grepl("mcv-controls", ui("previous"))))
    expect_true(all(grepl("mcv-controls", ui("new"))))
    expect_match(ui("previous")[["genes"]], "Select axes")
    expect_match(as.character(with_look("previous", mod_mc_mc_sidebar_ui("x"))), "Compare:")
    expect_null(with_look("new", mod_mc_mc_sidebar_ui("x")))
})

test_that("the help says where the controls are in each look", {
    help <- function(look, id) gsub("\\s+", " ", as.character(with_look(look, plot_help(id)$text)))
    expect_match(help("previous", "gene_gene"), "X axis below the plot")
    expect_match(help("new", "gene_gene"), "X axis above the plot")
    expect_match(help("previous", "cell_type"), "Advanced Options")
    expect_no_match(help("new", "cell_type"), "Advanced Options")
    expect_null(with_look("previous", plot_help("diff_expr")))
})

test_that("an about.Rmd that was not edited is shown in the text of the look, and an edited one in both", {
    project <- withr::local_tempdir()
    fs::dir_create(project, "config")
    fn <- fs::path(project, "config", "about.Rmd")
    default <- app_sys("default-config", "about.Rmd")
    new <- app_sys("default-config", "about_new_look.Rmd")
    expect_equal(project_about_file(project), default)
    expect_equal(project_about_file(project, new_look = TRUE), new)
    fs::file_copy(default, fn)
    expect_equal(project_about_file(project, new_look = TRUE), new)
    cat("My dataset\n", file = fn, append = TRUE)
    for (new_look in c(FALSE, TRUE)) expect_equal(as.character(project_about_file(project, new_look)), as.character(fn))
})

test_that("About starts with the text of the authors, if they wrote one", {
    local_toy_app()
    withr::local_options(mcview_new_look = TRUE)
    withr::local_envvar(TMPDIR = tempdir())
    config_dir <- fs::dir_create(withr::local_tempdir(), "config")
    local_mocked_bindings(project = fs::path_dir(config_dir))
    boxes <- function() stringr::str_extract_all(as.character(mod_about_ui("about")), 'id="about-(start|about)"')[[1]]
    expect_equal(boxes(), c('id="about-start"', 'id="about-about"'))
    writeLines("Our paper", fs::path(config_dir, "about.Rmd"))
    expect_equal(boxes(), c('id="about-about"', 'id="about-start"'))
})

test_that("the cached selectors of Query are those of the look of the session", {
    local_toy_app()
    withr::local_options(lifecycle_verbosity = "quiet")
    mc_data$toy$metadata$similar <- "similar"
    local_mocked_bindings(select_metacell_plotly_event_projection = function(...) NULL)
    types <- get_metacell_types_data("toy")
    colors <- get_cell_type_data("toy")
    for (looks in list(c("previous", "new"), c("new", "previous"))) {
        cache <- cachem::cache_mem()
        for (look in c(looks, looks)) {
            testServer(function(input, output, session) {
                session$userData$look <- look
                shinyOptions(cache = cache) # shared by the users
                metacell_selectors_mod_query(input, output, session, reactive("toy"), session$ns, reactive(types$metacell), reactive(rep("red", nrow(types))), reactive(types), reactive(colors), reactiveVal())
            }, {
                session$setInputs(mode = "Type")
                expect_equal(grepl("data-container=\"body\"", output$diff_select$html), look == "new")
            })
        }
    }
})

# run look.js in node: `steps` add to `out`, with a page in the previous look and no cookies
run_look_js <- function(steps, env = parent.frame()) {
    node <- Sys.which("node")
    skip_if(node == "", "node is not installed")
    file <- withr::local_tempfile(fileext = ".js", .local_envir = env)
    writeLines(c(
        'var ready = [], click, connect, later, opened = null, notes = 0, look = "previous", jar = {}, keep = true, out = [];
        global.window = global;
        global.document = {
            get cookie() { return Object.keys(jar).map(function(k) { return k + "=" + jar[k].split(";")[0]; }).join("; "); },
            set cookie(x) { if (keep) jar[x.split("=")[0]] = x.slice(x.indexOf("=") + 1); }
        };
        global.location = { assign: function(url) { opened = url; }, reload: function() { opened = "reload"; } };
        global.setTimeout = function(f) { later = f; };
        global.Shiny = { shinyapp: { $inputValues: { tab_sidebar: "gene_mc" } } };
        global.mcviewLink = function() { return "?tab=gene_mc"; };
        global.$ = function(x) {
            if (typeof x === "function") return ready.push(x);
            return { attr: function() { return look; }, on: function(event, id, f) { if (f) click = f; },
                append: function() { return this; }, prependTo: function() { notes++; }, one: function(event, f) { connect = f; } };
        };',
        readLines(app_sys("app/www/look.js")),
        steps,
        "console.log(JSON.stringify(out));"
    ), file)
    jsonlite::fromJSON(system2(node, file, stdout = TRUE))
}

test_that("the button sets the cookie, opens the link of the view, and is undone when the user stays in the page", {
    res <- run_look_js('ready[0](); out.push(document.cookie);
        click(); out.push(document.cookie, opened, jar.mcview_look);
        later(); out.push(document.cookie);
        look = "new"; ready[0](); out.push(document.cookie);
        click(); out.push(document.cookie);')
    expect_equal(res[c(1, 3)], c("", "?tab=gene_mc")) # no cookie until the user chooses
    expect_equal(res[4], "new; path=/; max-age=31536000; SameSite=Lax")
    expect_equal(res[c(2, 5:7)], paste0("mcview_look=", c("new", "previous", "new", "previous")))
})

test_that("a browser that gets the new look without choosing it is told once how to go back", {
    res <- run_look_js('function open() { ready[0](); connect(); out.push(notes); }
        open(); // the previous look
        look = "new"; open(); open(); // the new look, twice
        out.push(hasLook()); function hasLook() { return "mcview_look" in jar ? 1 : 0; } // still not a choice
        jar = { mcview_look: "new" }; open();
        jar = {}; keep = false; open(); // no cookies')
    expect_equal(res, c(0, 1, 1, 0, 1, 1))
})
