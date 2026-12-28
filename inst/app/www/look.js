// The "New look" / "Previous look" button. The choice is kept in a cookie, which the server reads when it sends the page
// (see requested_look() in R), for all the apps of the server.
(function() {
    var STAY = 3000; // ms

    function setCookie(look) {
        document.cookie = "mcview_look=" + look + "; path=/; max-age=31536000; SameSite=Lax";
    }

    function pageLook() {
        return $("#look").attr("value");
    }

    $(function() {
        // for another year, and the look that is shown if the choice was undone below while this page was loading
        if (/(^|; *)mcview_look=/.test(document.cookie)) setCookie(pageLook());
    });

    // Open the same tab with the same choices. Changes that were not downloaded are kept by unsaved_changes.js, which also
    // asks before the page is left: when the user stays, undo the choice.
    $(document).on("click", "#switch_look", function() {
        var current = pageLook(), values = window.Shiny.shinyapp && window.Shiny.shinyapp.$inputValues;
        setCookie(current === "new" ? "previous" : "new");
        if (values && values.tab_sidebar) {
            location.assign(window.mcviewLink());
        } else {
            location.reload();
        }
        setTimeout(function() { setCookie(current); }, STAY);
    });
})();
