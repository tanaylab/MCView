// Ask before the page is refreshed or closed when the annotation or the gene modules were changed and not
// downloaded since: they are lost with the session (see unsaved_changes_reactives() in R).
(function() {
    var unsaved = false;
    $(function() {
        Shiny.addCustomMessageHandler("mcview-unsaved", function(value) {
            unsaved = value;
        });
    });
    // nothing is left to save
    $(document).on("shiny:disconnected", function() {
        unsaved = false;
    });
    window.addEventListener("beforeunload", function(e) {
        if (!unsaved) return;
        e.preventDefault();
        e.returnValue = "";
    });
})();
