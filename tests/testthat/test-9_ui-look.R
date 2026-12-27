# The switches are in a box that opens collapsed, where the width of their labels can't be measured: without a set
# width the labels were written on up to four lines
test_that("the switches of the advanced options of Cell types have room for their labels", {
    html <- as.character(MCView:::mod_cell_type_ui("cell_type"))
    for (id in c("coord_flip", "log_scale")) {
        switch_tag <- regmatches(html, regexpr(paste0("<input[^>]*id=\"cell_type-", id, "\"[^>]*>"), html))
        expect_match(switch_tag, "data-label-width=\"100\"")
    }
})
