// A plot that needs more height than its box (x.minHeight in px, see cell_type_plotly() in R) is as high as it needs, and
// scrolls in the element around it. Set before the plot is drawn.
(function() {
    window.mcviewSetMinHeight = function(el, x) {
        el.style.minHeight = x.minHeight ? x.minHeight + "px" : "";
    };

    // (a compressed plot has no x yet: plot_data.js calls mcviewSetMinHeight() when it is decompressed)
    $(document).on("shiny:value", function(e) {
        var el = e.target;
        if (!el || !el.classList || !el.classList.contains("plotly") || !e.value || !e.value.x) return;
        window.mcviewSetMinHeight(el, e.value.x);
    });
})();
