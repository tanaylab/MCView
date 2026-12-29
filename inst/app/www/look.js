// The "New look" / "Previous look" button. The choice is kept in a cookie, which the server reads when it sends the page
// (see requested_look() in R), for all the apps of the server.
(function() {
    var STAY = 3000; // ms

    function writeCookie(name, value) {
        document.cookie = name + "=" + value + "; path=/; max-age=31536000; SameSite=Lax";
    }

    function hasCookie(name) {
        return new RegExp("(^|; *)" + name + "=").test(document.cookie);
    }

    function setCookie(look) {
        writeCookie("mcview_look", look);
    }

    function pageLook() {
        return $("#look").attr("value");
    }

    $(function() {
        // for another year, and the look that is shown if the choice was undone below while this page was loading
        if (hasCookie("mcview_look")) setCookie(pageLook());
    });

    // The new look without a choice of the user is the default of the server: say once in a browser how to go back
    // (not in a browser that keeps no cookies, which would get it in every app)
    $(document).one("shiny:sessioninitialized", function() {
        if (pageLook() !== "new" || hasCookie("mcview_look") || hasCookie("mcview_look_notice")) return;
        writeCookie("mcview_look_notice", "1");
        if (!hasCookie("mcview_look_notice")) return;
        // (a line above the boxes and not a notification, which covers a corner of the plots until it is closed)
        $("<div id='look_notice' role='status'>MCView has a new look. To go back, click \"Previous look\" at the top of the page.</div>")
            .append($("<button type='button' class='btn btn-default btn-sm'>OK</button>").on("click", function() { $("#look_notice").remove(); }))
            .prependTo(".content");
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
