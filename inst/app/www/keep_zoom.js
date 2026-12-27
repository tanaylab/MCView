// Shiny draws a plotly plot from scratch whenever its value changes, so assigning a cell type or changing
// the coloring zoomed out and turned the lasso back to a box. When the new plot has the same axes as the
// shown one (x.zoomKey, see keep_zoom() in R), zoom it as the user did and keep the drag mode the user chose.
// The ranges that the user chose are remembered (el.mcviewRanges): plotly extends the shown ranges of a 2D projection to
// the shape of the plot, so keeping the shown ones zoomed out further at every change of the shape (color bar, legend
// or window).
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
        // what was sent: plotly writes the user's choice into the layout itself
        el.mcviewZoom = {
            key: x.zoomKey,
            layout: layout,
            sent: { dragmode: layout.dragmode, xaxis: sentRange(layout.xaxis), yaxis: sentRange(layout.yaxis) }
        };
        if (!last || !x.zoomKey || last.key !== x.zoomKey) {
            el.mcviewRanges = {};
            return;
        }

        var update = ranges(el);
        // (unless the new plot starts with another mode, e.g. in the "Groups" mode)
        if (last.layout.dragmode !== last.sent.dragmode && layout.dragmode === last.sent.dragmode) {
            update.dragmode = last.layout.dragmode;
        }
        relayoutWhenDrawn(el, layout, update);
    };

    // The same value is drawn again (webgl_contexts.js): from the ranges that were sent, then zoomed as the user did.
    // Drawing it from the user's ranges made them those that "Reset axes" returns to.
    window.mcviewRestoreZoom = function(el) {
        var last = el.mcviewZoom;
        if (!last) return;
        ["xaxis", "yaxis"].forEach(function(name) {
            var axis = last.layout[name], sent = last.sent[name];
            if (!axis || !sent) return;
            delete axis.range;
            delete axis.autorange;
            Object.assign(axis, sentRange(sent));
        });
        relayoutWhenDrawn(el, last.layout, ranges(el));
    };

    function sentRange(axis) {
        var sent = {};
        if (axis && axis.range) sent.range = axis.range.slice();
        if (axis && axis.autorange !== undefined) sent.autorange = axis.autorange;
        return sent;
    }

    // after the plot was drawn, so that "Reset axes" still shows all of it
    function relayoutWhenDrawn(el, layout, update) {
        if (Object.keys(update).length === 0) return;
        var tries = 0;
        (function apply() {
            if (el.mcviewZoom.layout !== layout) return; // another value came
            if (el.layout === layout && el._fullLayout && el._fullLayout.xaxis && el.calcdata) {
                window.Plotly.relayout(el, update);
            } else if (tries++ < 200) {
                setTimeout(apply, 25);
            }
        })();
    }

    function ranges(el) {
        var update = {};
        Object.keys(el.mcviewRanges || {}).forEach(function(name) {
            update[name + ".range"] = el.mcviewRanges[name].slice();
        });
        return update;
    }

    // plotly triggers its events also with jQuery. A zoom, a pan and the buttons give "xaxis.range[0]", and a reset
    // "xaxis.autorange"; the relayout() calls of the app give neither.
    $(document).on("plotly_relayout", ".plotly", function(e, data) {
        var el = this;
        if (!data) return;
        el.mcviewRanges = el.mcviewRanges || {};
        ["xaxis", "yaxis"].forEach(function(name) {
            if (data[name + ".autorange"]) {
                delete el.mcviewRanges[name];
            } else if (name + ".range[0]" in data) {
                el.mcviewRanges[name] = [data[name + ".range[0]"], data[name + ".range[1]"]];
            }
        });
    });

    // The plot area of a 2D projection has another shape: show again what the user zoomed to
    $(document).on("plotly_afterplot", ".plotly", function() {
        var el = this, full = el._fullLayout;
        if (!full || !full._size || !full.yaxis || !full.yaxis.scaleanchor) return;
        var shape = Math.round(full._size.w) + "x" + Math.round(full._size.h);
        if (shape === el.mcviewShape) return;
        el.mcviewShape = shape;
        if (Object.keys(ranges(el)).length === 0) return;
        setTimeout(function() { // after plotly is done
            var update = ranges(el);
            if (el._fullLayout && el._fullLayout.xaxis && Object.keys(update).length > 0) window.Plotly.relayout(el, update);
        }, 0);
    });
})();
