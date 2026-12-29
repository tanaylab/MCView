// "Copy link": a link that opens the app with the current tab, dataset and the main choices of the tab (genes, metadata,
// coloring and comparison). The parameters of the link are "tab", "dataset" and the ids of the inputs in the tab, without
// the prefix of the tab. The tab is opened by the server (see link_tab() in R), and the inputs are set here.
(function() {
    var RADIOS = ["mode", "x_axis_type", "y_axis_type", "color_by_type", "boxplot_axis_type", "axis_type", "color_proj", "scatter_axis_proj", "from_to"];
    var SELECTS = ["x_axis_var", "y_axis_var", "color_by_var", "boxplot_axis_var", "axis_var", "color_proj_gene", "color_proj_metadata", "color_proj_gene_module"];
    // the server renders these with the value of the link (see link_value() in R)
    var RENDERED = ["x_axis_metadata_var", "metadata_field", "metacell1", "metacell2", "display_select", "inspect_sub_manif", "spread_spatial", "display_select_type_smc", "display_select_tbin"];
    // (the same, with several values: a parameter of the link for each)
    var SEVERAL = ["metadata_cell_types", "display_select_sbin"];
    // the selectors that matter only for one choice of "color_proj"
    var ONLY_FOR = { color_proj_gene: "Gene", color_proj_metadata: "Metadata", color_proj_gene_module: "Gene module", scatter_axis_proj: "Scatter Axis" };

    function notify(text, type) {
        window.Shiny.notifications.show({ html: $("<span>").text(text).prop("outerHTML"), type: type, duration: 8000 });
    }

    // ---- making a link
    function link() {
        var values = window.Shiny.shinyapp.$inputValues, tab = values.tab_sidebar, params = new URLSearchParams();
        var datasets = document.getElementById("dataset");
        if (datasets && datasets.options.length > 1) params.set("dataset", datasets.value);
        params.set("tab", tab);
        RADIOS.concat(SELECTS, RENDERED).forEach(function(id) {
            var value = values[tab + "-" + id];
            if (typeof value !== "string" || value === "" || !document.getElementById(tab + "-" + id)) return;
            if (ONLY_FOR[id] && values[tab + "-color_proj"] !== ONLY_FOR[id]) return;
            if (id === "x_axis_metadata_var" && values[tab + "-x_axis_type"] !== "metadata") return;
            params.set(id, value);
        });
        SEVERAL.forEach(function(id) {
            if (document.getElementById(tab + "-" + id)) [].concat(values[tab + "-" + id] || []).forEach(function(value) { params.append(id, value); });
        });
        return location.origin + location.pathname + "?" + params.toString();
    }

    // (also used by look.js)
    window.mcviewLink = link;

    function copy(text) {
        if (navigator.clipboard) return navigator.clipboard.writeText(text);
        // (pages without https don't have it)
        var area = $("<textarea>").val(text).css({ position: "fixed", opacity: 0 }).appendTo("body")[0];
        area.select();
        var copied = document.execCommand("copy");
        area.remove();
        return copied ? Promise.resolve() : Promise.reject();
    }

    $(document).on("click", "#copy_link", function() {
        var url = link();
        copy(url).then(function() {
            notify("Link copied. It opens this tab with the same genes, colors and comparison. Your changes of the annotation and of the gene modules, the genes of the heatmaps and groups of metacells are not part of it.", "message");
        }, function() {
            notify("The browser didn't allow to copy. This is the link: " + url, "warning");
        });
    });

    // ---- opening a link
    var pending = {}; // the values of inputs that were not set yet, by the ids of the inputs
    var params = new URLSearchParams(location.search), tab = params.get("tab");
    if (tab) {
        RADIOS.concat(SELECTS).forEach(function(id) {
            if (params.has(id)) pending[tab + "-" + id] = params.get(id);
        });
    }

    function notFound(value) {
        notify("\"" + value + "\", which is in the link, is not in this app", "warning");
    }

    // Set radio buttons. (before shiny starts: without an event, so that the first value it reads is of the link)
    function setRadio(el, started) {
        var value = pending[el.id];
        if (value === undefined) return;
        var radios = Array.from(el.querySelectorAll("input[type='radio']"));
        var radio = radios.find(function(r) { return r.value === value; });
        if (!radio) return;
        delete pending[el.id];
        if (radio.checked) return;
        radios.forEach(function(r) {
            r.checked = r === radio;
            $(r).closest(".btn").toggleClass("active", r === radio); // (radioGroupButtons())
        });
        if (started) $(radio).trigger("change");
    }

    $(function() {
        Object.keys(pending).forEach(function(id) {
            var el = document.getElementById(id);
            if (el) setRadio(el, false);
        });
        var datasets = document.getElementById("dataset"), dataset = params.get("dataset");
        if (!datasets || !dataset) return;
        if (Array.from(datasets.options).some(function(o) { return o.value === dataset; })) {
            datasets.value = dataset;
        } else {
            $(document).one("shiny:connected", function() { notFound(dataset); });
        }
    });

    // radio buttons that the server renders
    $(document).on("shiny:bound", function(e) {
        if (e.target.id in pending) setRadio(e.target, true);
    });

    // Selectors whose choices are sent by the server: the first choices come with the value of the link instead of the default
    // one. (also called by gene_choices.js)
    window.mcviewLinkValue = function(id, message) {
        if (!(id in pending) || !message.options) return;
        var value = pending[id];
        delete pending[id];
        if (hasChoice(message.options.choices, value)) {
            message.value = value;
        } else {
            notFound(value);
        }
    };

    function hasChoice(choices, value) {
        if (choices === null || typeof choices !== "object") return choices === value;
        return Object.keys(choices).some(function(key) { return hasChoice(choices[key], value); });
    }

    $(document).on("shiny:updateinput", function(e) {
        window.mcviewLinkValue(e.target.id, e.message);
    });
})();
