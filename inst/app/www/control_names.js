// Names for the controls that are only an icon or whose text isn't linked to them: a tooltip for the mouse,
// and what screen readers say. Elements that have a name keep it.
(function() {
    function set(selector, name, tooltip) {
        document.querySelectorAll(selector).forEach(function(el) {
            if (el.title || el.getAttribute("aria-label")) return;
            var text = typeof name === "function" ? name(el) : name;
            if (!text) return;
            if (tooltip) el.title = text;
            el.setAttribute("aria-label", text);
        });
    }

    function boxTitle(el) {
        var title = el.closest(".box").querySelector(".box-title");
        return title ? title.textContent.trim() : "";
    }

    function setNames() {
        set(".box-header [data-widget='collapse']", "Collapse or expand", true);
        set(".box-header [data-widget='chat-pane-toggle']", function(el) { return "Settings: " + boxTitle(el); }, true);
        set(".main-header [data-toggle='control-sidebar']", "Tabs, datasets and options", true);
        set(".box-title button[id$='show_help']", "Help", true);
        set("a.shiny-download-link", function(el) { return el.textContent.trim() ? "" : "Download"; }, true);
        // the on/off switches of shinyWidgets
        set(".bootstrap-switch input", function(el) {
            var label = el.closest(".bootstrap-switch").querySelector(".bootstrap-switch-label");
            return label ? label.textContent.trim() : "";
        });
        set(".material-switch input, .pretty input", function(el) {
            var label = el.closest(".pretty, .material-switch").textContent;
            return el.labels && el.labels.length ? "" : label.trim();
        });
    }

    // when the page is ready, and when renderUI() adds controls
    var timer = null;
    $(document).on("shiny:bound", function() {
        if (timer) return;
        timer = setTimeout(function() {
            timer = null;
            setNames();
        }, 50);
    });
})();
