// The legend of a 2D projection whose "Legend orientation" is "Automatic" (x.autoLegend, see set_legend_orientation()
// in R): right of the plot when all of it fits there and it leaves most of the width to the plot, otherwise below the plot, if all of it fits there and leaves enough
// room for the plot. When neither fits, it is at the right, with a scrollbar, or, when x.autoLegend is "optional", hidden.
// Chosen here, by the size of the plot in the page, and again when that size changes.
(function() {
    // as plotly draws a legend: rows of 19 px, 5 px around it, and 40 px for the symbol of an entry and its spaces
    var ROW = 19, PAD = 5, SYMBOL = 40;
    var MIN_PLOT_HEIGHT = 250;
    var canvas = document.createElement("canvas").getContext("2d");

    function textWidth(text) {
        return canvas.measureText(String(text).replace(/<[^>]*>/g, "")).width;
    }

    function choose(x, width, height) {
        var layout = x.layout, seen = {}, names = [];
        (x.data || []).forEach(function(trace) {
            var group = trace.legendgroup || trace.name;
            if (trace.showlegend === false || trace.visible === false || !trace.name || seen[group]) return;
            seen[group] = true;
            names.push(trace.name);
        });
        var optional = x.autoLegend === "optional";
        if ((layout.showlegend === false && !optional) || names.length === 0) return "v";

        canvas.font = '12px "Open Sans", verdana, arial, sans-serif';
        var widths = names.map(function(name) { return textWidth(name) + SYMBOL; });
        var margin = layout.margin || {};
        var plotHeight = height - (margin.t || 0) - (margin.b || 0);
        // (the title takes a row. Without the space under the last entry all of them are still shown)
        var fitsRight = (names.length + 1) * ROW + PAD <= plotHeight;
        // (in a narrow plot, e.g. on a phone, a legend at the right would take much of the width)
        if (fitsRight && Math.max.apply(null, widths) <= width * 0.4) return "v";

        var rows = 1, used = 0;
        widths.forEach(function(w) {
            if (used > 0 && used + w + PAD > width) {
                rows++;
                used = 0;
            }
            used += w + PAD;
        });
        var below = (rows + 1) * ROW + 2 * PAD;
        // plotly cuts a legend that takes more than half of the height, and leaves above it 10% of the plot's height
        return below <= height / 2 && (plotHeight - below) / 1.1 >= MIN_PLOT_HEIGHT ? "h" : optional ? null : "v";
    }

    var observer = typeof ResizeObserver === "undefined" ? null : new ResizeObserver(function(entries) {
        entries.forEach(function(entry) {
            var el = entry.target;
            clearTimeout(el.mcviewLegendTimer);
            // (after the plot has its new size, and once when the user drags the corner of a box)
            el.mcviewLegendTimer = setTimeout(function() { update(el); }, 200);
        });
    });

    function update(el) {
        var x = el.mcviewLegend;
        if (!x || el.offsetWidth === 0 || el.offsetHeight === 0) return;
        var orientation = choose(x, el.offsetWidth, el.offsetHeight);
        el.classList.toggle("mcv-legend-left-out", orientation === null);
        var legend = x.layout.legend || (x.layout.legend = {});
        if (x.autoLegend === "optional" && (x.layout.showlegend !== false) !== (orientation !== null)) {
            if (el.layout === x.layout && el._fullLayout && window.Plotly) {
                window.Plotly.relayout(el, { showlegend: orientation !== null });
            } else {
                x.layout.showlegend = orientation !== null;
            }
        }
        if (orientation === null) return;
        if ((legend.orientation || "v") === orientation) return;
        var side = orientation === "h" ? "top" : null;
        if (el.layout === x.layout && el._fullLayout && window.Plotly) {
            window.Plotly.relayout(el, { "legend.orientation": orientation, "legend.title.side": side });
        } else { // before the plot is drawn
            legend.orientation = orientation;
            legend.title = Object.assign({}, legend.title, { side: side });
        }
    }

    window.mcviewSetLegend = function(el, x) {
        el.mcviewLegend = x.autoLegend && x.layout ? x : null;
        if (!el.mcviewLegend) {
            el.classList.remove("mcv-legend-left-out");
            return;
        }
        update(el);
        if (observer) observer.observe(el);
    };

    // (a compressed plot has no x yet: plot_data.js calls mcviewSetLegend() when it is decompressed)
    $(document).on("shiny:value", function(e) {
        var el = e.target;
        if (!el || !el.classList || !el.classList.contains("plotly") || !e.value || !e.value.x) return;
        window.mcviewSetLegend(el, e.value.x);
    });
})();
