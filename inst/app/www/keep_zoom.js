// Shiny draws a plotly plot from scratch whenever its value changes, so assigning a cell type or changing
// the coloring zoomed out and turned the lasso back to a box. When the new plot has the same axes as the
// shown one (x.zoomKey, see keep_zoom() in R), zoom it as the user did and keep the drag mode the user chose.
(function() {
    // (a compressed plot has no x yet: plot_data.js calls mcviewKeepZoom() when it is decompressed)
    $(document).on("shiny:value", function(e) {
        var el = e.target;
        if (!el || !el.classList || !el.classList.contains("plotly") || !e.value || !e.value.x) return;
        window.mcviewKeepZoom(el, e.value.x);
    });

    window.mcviewKeepZoom = function(el, x) {
        var layout = x.layout || {};
        var last = el.mcviewZoom;
        // what was sent: plotly writes the user's zoom into the layout itself
        el.mcviewZoom = {
            key: x.zoomKey,
            layout: layout,
            sent: { x: axis(layout.xaxis), y: axis(layout.yaxis), dragmode: layout.dragmode }
        };
        if (!last || !x.zoomKey || last.key !== x.zoomKey) return;

        var update = {};
        var now = { x: axis(last.layout.xaxis), y: axis(last.layout.yaxis) };
        if (now.x !== last.sent.x || now.y !== last.sent.y) {
            ["xaxis", "yaxis"].forEach(function(name) {
                var ax = last.layout[name];
                if (ax && ax.range && ax.autorange !== true) update[name + ".range"] = ax.range.slice();
            });
        }
        // (unless the new plot starts with another mode, e.g. in the "Groups" mode)
        if (last.layout.dragmode !== last.sent.dragmode && layout.dragmode === last.sent.dragmode) {
            update.dragmode = last.layout.dragmode;
        }
        if (Object.keys(update).length === 0) return;

        // after the plot was drawn, so that "Reset axes" still shows all of it
        var tries = 0;
        (function apply() {
            if (el.mcviewZoom.layout !== layout) return; // another value came
            if (el.layout === layout && el._fullLayout && el._fullLayout.xaxis && el.calcdata) {
                window.Plotly.relayout(el, update);
            } else if (tries++ < 200) {
                setTimeout(apply, 25);
            }
        })();
    };

    function axis(ax) {
        return JSON.stringify(ax ? [ax.autorange === true ? null : ax.range] : null);
    }
})();
