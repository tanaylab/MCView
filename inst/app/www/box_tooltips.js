// Tooltips of the buttons in the header of the boxes: shinydashboardPlus has "More" for the settings, and
// none for collapsing. Set when the mouse is about to enter a button (in the capture phase, before
// bootstrap's tooltips read them), so that boxes of renderUI() have them as well.
document.addEventListener("mouseover", function(e) {
    var button = e.target.closest && e.target.closest(".box-tools .btn-box-tool[data-widget]");
    if (!button || button.dataset.mcviewTooltip) return;
    button.dataset.mcviewTooltip = "true";
    if (button.dataset.widget === "chat-pane-toggle") {
        button.setAttribute("data-original-title", "Settings of this plot");
    } else if (button.dataset.widget === "collapse") {
        button.setAttribute("title", "Collapse or expand");
    }
}, true);
