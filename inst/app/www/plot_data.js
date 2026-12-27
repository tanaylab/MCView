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

    function wrap(binding) {
        var renderValue = binding.renderValue;
        binding.mcviewDecompress = true;
        binding.renderValue = function(el, data) {
            el.mcviewLast = data;
            if (!data || !data.gzip) return renderValue.call(this, el, data);
            // (shiny waits for the promise before it handles the next message)
            return decompress(data.gzip).then(function(value) {
                // in place, so that drawing the same value again (webgl_contexts.js) doesn't decompress it
                // again and keeps the user's zoom, which plotly writes in it
                delete data.gzip;
                Object.assign(data, value);
                // a newer value, or an error, can arrive meanwhile in shiny versions that don't wait
                if (el.mcviewLast === data) return renderValue.call(binding, el, data);
            });
        };
    }

    // shiny triggers it just before it calls the binding of the output
    $(document).on("shiny:value", function(e) {
        var adapter = e.target.classList && e.target.classList.contains("plotly") && $(e.target).data("shiny-output-binding");
        if (adapter && adapter.binding && !adapter.binding.mcviewDecompress) wrap(adapter.binding);
    });
})();
