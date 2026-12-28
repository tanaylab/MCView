test_that("expression is written in scientific notation, or in percent when the user chose it", {
    x <- c(1e-5, 4e-4, 1e-3, 0.2)
    expect_equal(expr_number(x), scales::scientific(x))
    expect_equal(expr_number(x, percent = TRUE), c("0.001%", "0.04%", "0.1%", "20%"))
})

test_that("the names in the diff. expression plot are of the genes that differ the most, and don't overlap", {
    df <- tibble(
        gene = c("top", "over_top", "second", "lateral", "same", "low"),
        a = 2^c(-5, -5, -6, -4, -8, -14), b = 2^c(-13, -12.99, -11, -14, -8, -6)
    ) %>% mutate(
        diff = log2(a) - log2(b),
        col = factor(ifelse(diff > 1.5, "darkred", ifelse(diff < -1.5, "darkblue", "gray")), levels = c("gray", "darkred", "darkblue")),
        lateral = gene == "lateral"
    )
    limits <- list(x = c(-16, 0), y = c(-16, 0))
    expect_setequal(diff_expr_names(df, "a", "b", limits)$gene, c("top", "second", "low"))
    expect_setequal(diff_expr_names(df, "a", "b", limits, n = 1)$gene, c("top", "low"))
    expect_equal(nrow(diff_expr_names(filter(df, col == "gray"), "a", "b", limits)), 0)
})
