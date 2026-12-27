// When the connection to the app is lost, shiny only grays the page out: say so, with a button to reload.
// (Servers such as Shiny Server show their own dialog: then this one is not shown.)
$(document).on("shiny:disconnected", function() {
    // later, as leaving the page also disconnects, and the server's dialog may take a moment
    setTimeout(function() {
        if ($("#ss-connect-dialog, #shiny-reconnect-dialog, #mcview-disconnected").length > 0) return;
        if (window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()) return;
        var changes = {
            kept: " Your changes of the annotation and gene modules are kept in this browser, and the app will ask whether to restore them.",
            lost: " Changes of the annotation and gene modules that were not downloaded are lost."
        }[mcviewUnsavedChanges.lastState] || "";
        $('<div id="mcview-disconnected" role="alertdialog" aria-labelledby="mcview-disconnected-title">' +
            '<h4 id="mcview-disconnected-title">Disconnected from the app</h4>' +
            "<p>The app stopped responding or was closed. Reload the page to start again." + changes + "</p>" +
            '<button type="button" class="btn btn-primary">Reload the page</button></div>')
            .appendTo("body")
            .find("button").on("click", function() { location.reload(); }).trigger("focus");
    }, 1000);
});
$(document).on("shiny:connected", function() {
    $("#mcview-disconnected").remove();
});
