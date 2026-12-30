# The scripts of inst/app/www in node, with stand-ins for the parts of the page, jQuery and plotly that they use
run_www_js <- function(files, code) {
    node <- Sys.which("node")
    skip_if(node == "", "node is not installed")
    www <- purrr::map_chr(files, ~ paste(readLines(app_sys("app/www", .x)), collapse = "\n"))
    page <- '
        var handlers = {}, webgl = true, relayouts = [];
        global.window = global;
        global.$ = function(el) { return { on: function(name, f, g) { (handlers[name] = handlers[name] || []).push(g || f); },
            data: function() { return el.adapter; } }; };
        global.document = { createElement: function() { return { getContext: function(type) {
            return type === "webgl" ? (webgl ? {} : null) : { measureText: function(s) { return { width: 6 * s.length }; } }; } }; } };
        global.Plotly = { relayout: function(el, update) { relayouts.push(update); } };
        function classes() { return { contains: function(x) { return x === "plotly"; }, toggle: function() {}, remove: function() {} }; }
        function send(el, value) { handlers["shiny:value"].forEach(function(f) { f({ target: el, value: value }); }); }
    '
    file <- withr::local_tempfile(fileext = ".js")
    writeLines(c(page, www, code), file)
    jsonlite::fromJSON(system2(node, file, stdout = TRUE))
}

test_that("plots are drawn as SVG only in browsers without WebGL", {
    draw <- '
        function types(hasWebGL) {
            webgl = hasWebGL;
            var drawn, el = { classList: classes(), adapter: { binding: { renderValue: function(el, data) { drawn = data; } } } };
            var value = { x: { data: [{ type: "scattergl" }, { type: "box" }], layout: {} } };
            send(el, value);
            el.adapter.binding.renderValue(el, value);
            return drawn.x.data.map(function(trace) { return trace.type; });
        }
    '
    expect_equal(run_www_js("plot_data.js", c(draw, "console.log(JSON.stringify(types(true)))")), c("scattergl", "box"))
    expect_equal(run_www_js("plot_data.js", c(draw, "console.log(JSON.stringify(types(false)))")), c("scatter", "box"))
})

test_that("a plot that is drawn again keeps the zoom, and 'Reset axes' returns to the ranges that were sent", {
    res <- run_www_js("keep_zoom.js", '
        var el = { classList: classes() }, layout = { xaxis: { range: [0, 10] }, yaxis: { autorange: true } };
        send(el, { x: { zoomKey: "a", layout: layout } });
        // plotly writes the ranges into the layout
        handlers.plotly_relayout[0].call(el, {}, { "xaxis.range[0]": 2, "xaxis.range[1]": 3 });
        layout.xaxis.range = [2, 3]; layout.xaxis.autorange = false; layout.yaxis.range = [5, 6];
        window.mcviewRestoreZoom(el);
        var drawn = JSON.parse(JSON.stringify(layout));
        el.layout = layout; el._fullLayout = { xaxis: {} }; el.calcdata = [];
        setTimeout(function() { console.log(JSON.stringify({ drawn: drawn, relayouts: relayouts })); }, 100);
    ')
    expect_equal(res$drawn$xaxis, list(range = c(0, 10)))
    expect_equal(res$drawn$yaxis, list(autorange = TRUE))
    expect_equal(unlist(res$relayouts, use.names = FALSE), c(2, 3))
})

test_that("the automatic legend is below narrow plots, if there is room", {
    code <- '
        function legend(width, height) {
            var data = ["B", "NK", "T GZMK+ TRADD+ cells"].map(function(name) { return { name: name }; });
            var x = { autoLegend: true, data: data, layout: {} };
            window.mcviewSetLegend({ classList: classes(), offsetWidth: width, offsetHeight: height }, x);
            return x.layout.legend.orientation || "v";
        }
        console.log(JSON.stringify([legend(346, 591), legend(346, 300), legend(1000, 591)]));
    '
    expect_equal(run_www_js("legend_orientation.js", code), c("h", "v", "v"))
})
