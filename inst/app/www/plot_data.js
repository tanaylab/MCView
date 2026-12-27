// The plotly plots of large datasets arrive compressed (see plotly_to_json() in R/utils_plotly.R):
// {gzip: <base64>} instead of the plot's data. Decompress them before htmlwidgets draws the plot.
(function() {
    if (typeof DecompressionStream === "undefined") {
        // (browsers older than 2023): ask for uncompressed plots
        $(document).on("shiny:connected", function() {
            Shiny.setInputValue("no_plot_compression", true);
        });
        return;
    }

    function decompress(base64) {
        var bytes = Uint8Array.from(atob(base64), function(ch) { return ch.charCodeAt(0); });
        return new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"))).json();
    }

    // Browsers without WebGL (e.g. Firefox on a computer without graphics drivers) showed only a message instead of
    // the plots that use it: draw them as SVG, which is slower but the same.
    var webgl = null;

    function withoutWebGL(x) {
        if (!x || !(x.data || []).some(function(trace) { return trace.type === "scattergl"; })) return;
        if (webgl === null) webgl = !!document.createElement("canvas").getContext("webgl");
        if (webgl) return;
        x.data.forEach(function(trace) {
            if (trace.type === "scattergl") trace.type = "scatter";
        });
    }

    function wrap(binding) {
        var renderValue = binding.renderValue;
        binding.mcviewDecompress = true;
        binding.renderValue = function(el, data) {
            el.mcviewLast = data;
            if (!data || !data.gzip) {
                withoutWebGL(data && data.x);
                return renderValue.call(this, el, data);
            }
            // (shiny waits for the promise before it handles the next message)
            return decompress(data.gzip).then(function(value) {
                // in place, so that drawing the same value again (webgl_contexts.js) doesn't decompress it
                // again and keeps the user's zoom, which plotly writes in it
                delete data.gzip;
                Object.assign(data, value);
                // a newer value, or an error, can arrive meanwhile in shiny versions that don't wait
                if (el.mcviewLast !== data) return;
                if (window.mcviewKeepZoom && data.x) window.mcviewKeepZoom(el, data.x);
                if (window.mcviewSetLegend && data.x) window.mcviewSetLegend(el, data.x);
                if (window.mcviewSetMinHeight && data.x) window.mcviewSetMinHeight(el, data.x);
                withoutWebGL(data.x);
                return renderValue.call(binding, el, data);
            });
        };
    }

    // shiny triggers it just before it calls the binding of the output
    $(document).on("shiny:value", function(e) {
        var adapter = e.target.classList && e.target.classList.contains("plotly") && $(e.target).data("shiny-output-binding");
        if (adapter && adapter.binding && !adapter.binding.mcviewDecompress) wrap(adapter.binding);
    });
})();

// What plotly sends to the server when the user points at a plot or selects points in it.
$(document).on("shiny:inputchanged", function(e) {
    // plotly clears its hover input whenever the pointer leaves a point. MCView doesn't use that input
    // (see sanitize_plotly_download() in R/utils_plotly.R), and shiny goes over all the outputs for each message.
    if (e.name.startsWith("plotly_hover-")) {
        e.preventDefault();
    }
    // A selection has the coordinates and hover values of every point (2 MB for 15K metacells). Send only the
    // ids, the first value of customdata, in the format plotly_event_ids() in R/utils_plotly_observers.R reads.
    if (e.name.startsWith("plotly_selected-") && typeof e.value === "string") {
        var ids = JSON.parse(e.value)
            .map(function(point) { return [].concat(point.customdata)[0]; })
            .filter(function(id) { return id !== undefined && id !== null; });
        if (ids.length > 0) e.value = JSON.stringify({customdata: ids});
    }
});
