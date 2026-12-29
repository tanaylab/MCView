// The folded parts of the sidebar (see sidebar_section() in R): tell shiny when one is opened or closed, so that it renders
// the outputs in it.
document.addEventListener("toggle", function(e) {
    if (e.target.classList && e.target.classList.contains("mcv-section")) {
        $(e.target).trigger(e.target.open ? "shown" : "hidden");
        // (after its outputs are rendered)
        if (e.target.open) setTimeout(function() { scrollToSection(e.target); }, 300);
    }
}, true);

// A part that opens below the end of the window: scroll the sidebar until all of it is shown, or its title is at the top
// (below the header, and the "Update Heatmap" button, which stays there)
function scrollToSection(section) {
    var sidebar = section.closest(".main-sidebar");
    if (!sidebar || !section.open) return;
    var box = section.getBoundingClientRect(), hidden = box.bottom + 10 - window.innerHeight;
    if (hidden > 0) sidebar.scrollBy({ top: Math.min(hidden, box.top - 115), behavior: "smooth" });
}

// The tabs share the scrollbar of the page: each tab opens at its top, or where the user left it, and not where the tab
// before it was scrolled to
var tabScroll = {};
$(document).on("hide.bs.tab", ".sidebar-menu a[data-value]", function() { tabScroll[this.dataset.value] = window.scrollY; });

$(document).on("shown.bs.tab", ".sidebar-menu a[data-value]", function() {
    window.scrollTo(0, tabScroll[this.dataset.value] || 0);

    // A tab that is opened with the keyboard gets the focus: its plots came after all the tabs and inputs of the sidebar
    var pane = document.getElementById("shiny-tab-" + this.dataset.value);
    if (!pane || this !== document.activeElement || !this.matches(":focus-visible")) return;
    pane.tabIndex = -1;
    pane.focus({ preventScroll: true });
});
