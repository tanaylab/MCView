// The annotation and the gene modules live in the session (see unsaved_changes_reactives() in R). When some were
// changed and not downloaded since, ask before the page is refreshed or closed, and keep a copy of the changes in
// localStorage, to restore them when the app is opened again (see kept_changes_reactives() in R).
//
// Every open page writes only its own copy, so two tabs of the browser don't overwrite each other. A new page is
// offered the copies of the pages that are not open any more, or are disconnected from the app.
var mcviewUnsavedChanges = (function() {
    var unsaved = false;
    var connected = false;
    var id = Date.now().toString(36) + Math.random().toString(36).slice(2);
    var prefix = null;
    var copy = null; // what this page keeps (a string)
    var kept = false; // whether it was written
    var restored = null; // the copy that was restored in this page
    var openPages = {};
    var channel = null;
    var api = {lastState: null}; // at the last disconnection: null (nothing unsaved), "kept" or "lost"

    function remove(pageId) {
        try {
            localStorage.removeItem(prefix + pageId);
        } catch (e) {}
    }

    function store() {
        if (copy === null) {
            remove(id);
            kept = false;
        } else {
            // it fails when the storage is full or disabled
            try {
                localStorage.setItem(prefix + id, copy);
                kept = true;
            } catch (e) {
                kept = false;
                return;
            }
        }
        if (restored !== null) {
            remove(restored);
            restored = null;
        }
    }

    function findCopies() {
        var copies = [];
        try {
            for (var i = 0; i < localStorage.length; i++) {
                var key = localStorage.key(i);
                if (key.indexOf(prefix) !== 0) continue;
                var pageId = key.slice(prefix.length);
                if (pageId === id || openPages[pageId]) continue;
                try {
                    var value = JSON.parse(localStorage.getItem(key));
                    copies.push({id: pageId, time: value.time, when: new Date(value.time).toLocaleString(), datasets: value.datasets});
                } catch (e) {}
            }
        } catch (e) {}
        copies.sort(function(a, b) { return b.time - a.time; });
        if (copies.length > 0) Shiny.setInputValue("kept_changes", {copies: copies.slice(0, 10)}, {priority: "event"});
    }

    // ask the other pages which of them are open
    if (window.BroadcastChannel) {
        channel = new BroadcastChannel("mcview-pages");
        channel.onmessage = function(e) {
            if (e.data === "who") {
                if (connected) channel.postMessage({open: id});
            } else if (e.data && e.data.open) {
                openPages[e.data.open] = true;
            }
        };
    }

    $(function() {
        Shiny.addCustomMessageHandler("mcview-unsaved", function(value) {
            unsaved = value;
        });
        Shiny.addCustomMessageHandler("mcview-find-changes", function(project) {
            // (without the worker's directory that some servers add to the address)
            var path = location.pathname.replace(/_w_[^\/]+\//, "");
            prefix = "mcview-changes " + JSON.stringify([path, project]) + " ";
            if (channel) channel.postMessage("who");
            setTimeout(findCopies, 500);
        });
        Shiny.addCustomMessageHandler("mcview-keep-changes", function(datasets) {
            copy = !datasets ? null : JSON.stringify({time: Date.now(), datasets: datasets});
            store();
        });
        Shiny.addCustomMessageHandler("mcview-restored-changes", function(pageId) {
            restored = pageId;
        });
        Shiny.addCustomMessageHandler("mcview-forget-changes", remove);
    });

    // another page removed the copy of this one, which is still in use
    window.addEventListener("storage", function(e) {
        if (connected && copy !== null && e.key === prefix + id && e.newValue === null) store();
    });

    $(document).on("shiny:connected", function() {
        connected = true;
        if (copy !== null) store();
    });
    $(document).on("shiny:disconnected", function() {
        connected = false;
        api.lastState = !unsaved ? null : (kept || restored !== null ? "kept" : "lost");
        // nothing is left to save
        unsaved = false;
    });
    window.addEventListener("beforeunload", function(e) {
        if (!unsaved) return;
        e.preventDefault();
        e.returnValue = "";
    });
    return api;
})();
