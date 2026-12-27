// Using the app with the keyboard only.
(function() {
    // Bootstrap's accessibility plugin takes a tab that is not shown any more out of the order of the Tab key, as the arrow
    // keys move between the tabs of a tab list. They don't in the sidebar, so the tabs that were visited couldn't
    // be reached again.
    $(document).on("shown.bs.tab", ".sidebar-menu a", function() {
        setTimeout(function() { $(".sidebar-menu a[data-value]").removeAttr("tabindex"); }, 0);
    });

    // After a dialog is closed the focus returns to the button that opened it: it was lost, and Tab started again from the
    // top of the page
    var opener = null;
    $(document).on("show.bs.modal", function(e) {
        var active = document.activeElement;
        if (active && active !== document.body && !active.closest(".modal")) opener = active;
        var title = e.target.querySelector(".modal-title");
        e.target.setAttribute("role", "dialog");
        e.target.setAttribute("aria-modal", "true");
        if (title && !e.target.hasAttribute("aria-label")) e.target.setAttribute("aria-label", title.textContent.trim());
    });
    $(document).on("hidden.bs.modal", function() {
        setTimeout(function() {
            var active = document.activeElement;
            if (opener && opener.isConnected && (!active || active === document.body)) opener.focus();
            if (!document.querySelector(".modal.in")) opener = null;
        }, 0);
    });

    // The settings of a plot and the control bar at the right: when they are opened with the keyboard the focus moves into
    // them, and Escape closes them and returns to their button. Their inputs come after those of the page
    // otherwise.
    function sidebarOf(button) {
        var isControlbar = button.dataset.toggle === "control-sidebar";
        var box = isControlbar ? document : button.closest(".box");
        return {
            el: box && box.querySelector(isControlbar ? ".control-sidebar" : ".direct-chat-contacts"),
            isOpen: function() {
                return isControlbar ? this.el.classList.contains("control-sidebar-open") : box.classList.contains("direct-chat-contacts-open");
            }
        };
    }

    var BUTTONS = "[data-widget='chat-pane-toggle'], [data-toggle='control-sidebar']";
    document.addEventListener("click", function(e) {
        var button = e.target.closest && e.target.closest(BUTTONS);
        if (!button || !e.isTrusted || !button.matches(":focus-visible")) return; // (not with the mouse)
        var tries = 0;
        setTimeout(function enter() {
            var sidebar = sidebarOf(button);
            if (!sidebar.el || !sidebar.isOpen()) return;
            var inputs = sidebar.el.querySelectorAll("a[href], button, input, select, .vscomp-wrapper");
            var first = Array.from(inputs).find(function(el) { return el.offsetParent !== null && !el.disabled && el.tabIndex >= 0; });
            if (first) first.focus();
            // (it can't get the focus until it is visible)
            if (first && document.activeElement !== first && tries++ < 10) setTimeout(enter, 50);
        }, 50);
    }, true);

    document.addEventListener("keydown", function(e) {
        if (e.key !== "Escape" || !e.target.closest) return;
        var el = e.target.closest(".direct-chat-contacts, .control-sidebar");
        // (Escape in an open menu closes only the menu)
        if (!el || e.target.closest(".open, .vscomp-wrapper:not(.closed), .vscomp-dropbox-container, .selectize-control.dropdown-active, .dropdown-active")) return;
        var button = el.classList.contains("control-sidebar") ? document.querySelector("[data-toggle='control-sidebar']") :
            el.closest(".box").querySelector("[data-widget='chat-pane-toggle']");
        if (!button || !sidebarOf(button).isOpen()) return;
        button.click();
        button.focus();
    });

    // "Reduce motion" of the operating system (see also mcview.css)
    if (window.matchMedia && matchMedia("(prefers-reduced-motion: reduce)").matches) $.fx.off = true;
})();
