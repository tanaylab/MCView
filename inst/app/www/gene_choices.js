// Gene choices of virtualSelect inputs (see update_gene_select in R/utils_selectors.R): the
// gene list is sent once per session and reused by every gene selector.
(function() {
    var choices = {};
    Shiny.addCustomMessageHandler("mcview-gene-choices", function(msg) {
        // the labels that differ from the gene name come by index
        var label = msg.genes.slice();
        for (var i in msg.labels) label[+i] = msg.labels[i];
        // the format shinyWidgets sends for named choices (its process_choices(), the same from
        // 0.7.0, the minimum in DESCRIPTION, to 0.9.1)
        choices[msg.key] = {type: "transpose", choices: {label: label, value: msg.genes}};
    });
    Shiny.addCustomMessageHandler("mcview-update-gene-select", function(msg) {
        var el = document.getElementById(msg.id);
        var binding = el && $(el).data("shiny-input-binding");
        if (!binding) {
            console.warn("mcview-update-gene-select: no bound input #" + msg.id);
            return;
        }
        var data = {};
        var options = choices[msg.key];
        if (options && msg.plain_names) {
            options = {type: "transpose", choices: {label: options.choices.value, value: options.choices.value}};
        }
        if (options) data.options = options;
        if (msg.hasOwnProperty("value")) data.value = msg.value;
        if (msg.hasOwnProperty("label")) data.label = msg.label;
        if (window.mcviewLinkValue) window.mcviewLinkValue(msg.id, data);
        binding.receiveMessage(el, data);
    });
})();

// The lists that search by the start of the name also find the start of each part of a name: Sox10 finds
// "AK215788;Sox10", and time finds "developmental_time". Names with a part that is exactly what was typed are
// first, and those where only a later part starts with it are last. The widget has no option for it, so two of its functions are extended, once, for all the lists
// (before the first search: its box gets the focus).
(function() {
    document.addEventListener("focusin", function extend() {
        var list = Array.from(document.querySelectorAll(".vscomp-ele")).find(function(el) { return el.virtualSelect; });
        if (!list) return;
        document.removeEventListener("focusin", extend);
        var widget = Object.getPrototypeOf(list.virtualSelect);
        var isOptionVisible = widget.isOptionVisible;
        var setVisibleOptions = widget.setVisibleOptions;
        if (!isOptionVisible || !setVisibleOptions) return;
        widget.isOptionVisible = function(args) {
            var result = isOptionVisible.call(this, args);
            var option = args.data;
            option.searchRank = result.isVisible && String(option.value).toLowerCase() === args.searchValue ? 0 : 1;
            if (result.isVisible || !args.searchByStartsWith || !args.searchValue || option.isGroupTitle) return result;
            var name = String(option.value).toLowerCase();
            for (var i = name.indexOf(args.searchValue, 1); i > 0; i = name.indexOf(args.searchValue, i + 1)) {
                if (";_ ".indexOf(name[i - 1]) >= 0) {
                    option.isVisible = result.isVisible = true;
                    // (T is first also when it is stored as "AK012345;T")
                    var end = name[i + args.searchValue.length];
                    option.searchRank = end === undefined || end === ";" ? 0 : 2;
                    if (option.searchRank === 0) break;
                }
            }
            return result;
        };
        widget.setVisibleOptions = function() {
            var all = this.sortedOptions;
            if (this.searchValue && this.searchByStartsWith && !this.hasOptionGroup) {
                var shown = all.filter(function(option) { return option.isVisible; });
                this.sortedOptions = [0, 1, 2].flatMap(function(rank) {
                    return shown.filter(function(option) { return option.searchRank === rank; });
                });
            }
            setVisibleOptions.apply(this, arguments);
            this.sortedOptions = all;
        };
    });
})();
