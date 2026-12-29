// The tooltips of the buttons of a box (settings, collapse) are those of the browser: the ones of bootstrap are above the
// button and covered the header of the page. (In the capture phase, before bootstrap shows them)
document.addEventListener("mouseover", function(e) {
    var button = e.target.closest && e.target.closest(".box-tools [data-toggle='tooltip']");
    if (!button) return;
    button.title = button.getAttribute("aria-label") || button.title;
    button.removeAttribute("data-toggle");
}, true);

// Enter and Space open the menu of a picker, as the arrow keys do: the scripts of bootstrap-select opened it on the key, and
// closed it again on the click that the browser makes of the key
document.addEventListener("keydown", function(e) {
    var button = e.target.closest && e.target.closest(".bootstrap-select > button.dropdown-toggle[aria-expanded='false']");
    if (!button || (e.key !== "Enter" && e.key !== " ")) return;
    e.preventDefault();
    e.stopImmediatePropagation();
    button.click();
}, true);

// (see .mcv-narrow-plot in mcview.css)
$(document).on("plotly_afterplot", ".js-plotly-plot", function() {
    this.classList.toggle("mcv-narrow-plot", this.offsetWidth <= 560);
});

// The rows of controls by their width (.mcv-wide, .mcv-narrow in mcview.css). Not with container queries: with them the
// browser laid out the page again and again while the plots of a tab were drawn
$(function() {
    var observer = new ResizeObserver(function(entries) {
        entries.forEach(function(entry) {
            var width = entry.contentRect.width;
            entry.target.classList.toggle("mcv-wide", width >= 680);
            entry.target.classList.toggle("mcv-narrow", width > 0 && width <= 390);
        });
    });
    document.querySelectorAll(".mcv-controls").forEach(function(controls) { observer.observe(controls); });
});

// The bars of a heatmap (cell types, metadata) are out of its panel, where shiny gives the place of the mouse only in
// pixels: add the column, so that the hover text can say which metacell and cell type it is (`bar` in output$hover_info in
// utils_heatmap.R). Elsewhere out of the panel there is no hover text.
$(document).on("shiny:value", function(e) {
    if (/-heatmap$/.test(e.name) && e.value && e.value.coordmap) e.target.mcvPanel = e.value.coordmap.panels[0];
});
$(document).on("shiny:inputchanged", function(e) {
    var hover = e.value;
    if (!/-heatmap_hover$/.test(e.name) || !hover || hover.x !== undefined) return;
    var plot = document.getElementById(e.name.replace(/_hover$/, "")), panel = plot && plot.mcvPanel;
    var range = panel && panel.range, x = hover.coords_img.x, y = hover.coords_img.y;
    if (!range || x < range.left || x > range.right || y < range.bottom) {
        e.value = null;
        return;
    }
    hover.x = panel.domain.left + (x - range.left) / (range.right - range.left) * (panel.domain.right - panel.domain.left);
    hover.bar = true;
});
// (shiny keeps the last place when the mouse leaves such a plot. After the delay of the hover, see heatmap_box())
$(document).on("mouseleave", ".shiny-plot-output[id$='-heatmap']", function() {
    var id = this.id + "_hover";
    setTimeout(function() { Shiny.setInputValue(id, null); }, 300);
});
