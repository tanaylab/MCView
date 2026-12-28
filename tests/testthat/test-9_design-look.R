test_that("mcview.css defines the variables that it uses", {
    css <- paste(readLines(MCView:::app_sys("app/www/mcview.css")), collapse = "\n")
    used <- unlist(regmatches(css, gregexpr("(?<=var\\()--mcv-[a-z0-9-]+", css, perl = TRUE)))
    defined <- unlist(regmatches(css, gregexpr("--mcv-[a-z0-9-]+(?=:)", css, perl = TRUE)))
    # (value_box_row() sets this one, and its use has a default)
    expect_setequal(setdiff(used, defined), "--mcv-value-box-min-width")
    expect_length(setdiff(defined, used), 0)
})
