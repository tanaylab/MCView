// The folded parts of the sidebar (see sidebar_section() in R): tell shiny when one is opened or closed, so that it renders
// the outputs in it.
document.addEventListener("toggle", function(e) {
    if (e.target.classList && e.target.classList.contains("mcv-section")) {
        $(e.target).trigger(e.target.open ? "shown" : "hidden");
    }
}, true);
