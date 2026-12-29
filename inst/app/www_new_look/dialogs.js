// The dialogs that ask for a name (a new cell type or gene module): its field has the focus when the dialog opens, and Enter
// is the main button of the dialog, its last one.
$(document).on("shown.bs.modal", function(e) {
    $(e.target).find("input.shiny-input-text:visible").first().trigger("focus");
});
$(document).on("keydown", ".modal input.shiny-input-text", function(e) {
    var button = $(this).closest(".modal").find(".modal-footer .btn").last();
    if (e.key !== "Enter" || !button.hasClass("action-button") || button.is("[data-dismiss]")) return;
    e.preventDefault();
    $(this).trigger("change"); // (shiny waits for the end of the typing, unless the value is final)
    button.trigger("click");
});
