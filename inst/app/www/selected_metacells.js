// Annotate tab: the plots show the metacells that "Apply" will change. A plot shows by itself only the last box or lasso
// that was drawn in it, also when the metacells were added to those selected before, or in the other plot, and after
// "Reset Selection".
(function() {
    var selected = {}; // of each plot: a Set of metacells, or null when none are selected

    function mark(el) {
        if (!(el.id in selected) || !el.data || !el._fullLayout || !el.calcdata || !window.Plotly) return;
        var metacells = selected[el.id], marked = el.mcviewMarked;
        if (marked ? marked.data === el.data && marked.metacells === metacells : !metacells) return;
        el.mcviewMarked = { data: el.data, metacells: metacells };

        var traces = [], points = [];
        el.data.forEach(function(trace, i) {
            if (trace.customdata === undefined || trace.customdata === null) return; // e.g. the edges of the graph
            traces.push(i);
            if (!metacells) {
                points.push(null);
                return;
            }
            var rows = [];
            [].concat(trace.customdata).forEach(function(value, row) { // (the metacell is first, see set_hovertemplate())
                if (metacells.has(String([].concat(value)[0]))) rows.push(row);
            });
            points.push(rows);
        });
        // without the box or lasso: plotly would select by it again
        if (traces.length === 0) return;
        el.mcviewMarking = true; // (removing the box triggers "plotly_deselect")
        window.Plotly.update(el, { selectedpoints: points }, { selections: [] }, traces).finally(function() {
            el.mcviewMarking = false;
        });
    }

    Shiny.addCustomMessageHandler("mcview-selected-metacells", function(message) {
        var metacells = message.metacells.length > 0 ? new Set(message.metacells.map(String)) : null;
        message.plots.forEach(function(id) {
            selected[id] = metacells;
            var el = document.getElementById(id);
            if (el) mark(el);
        });
    });

    // a plot that was drawn again (plotly triggers its events also with jQuery)
    $(document).on("plotly_afterplot", ".plotly", function() {
        var el = this;
        if (el.id in selected) setTimeout(function() { mark(el); }, 0); // after plotly is done
    });

    // A double click, or a box without metacells, doesn't change the selection in the app
    $(document).on("plotly_deselect plotly_selected", ".plotly", function(e, data) {
        var el = this;
        if (!(el.id in selected) || el.mcviewMarking || (data && data.points && data.points.length > 0)) return;
        el.mcviewMarked = {};
        setTimeout(function() { mark(el); }, 0);
    });
})();
