# Make R/sysdata.rda: embryo_sbins, the polygons of the spatial bins in the model of the embryo at each age (E6.6 to E8.1),
# which the spatial tabs draw. The polygons are computed by the packages mingeom and spatula (tanaylab/eexplorer_ng), which
# the app doesn't need.
#
#   Rscript dev/embryo_sbins.R <directory with the sources of mingeom and spatula, and data/age.tsv>
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))))
setwd(commandArgs(TRUE)[1])
invisible(here::here()) # (spatula reads data/age.tsv relative to here(), which is set the first time)
devtools::load_all("mingeom")
devtools::load_all("spatula")
ages <- sprintf("%.1f", seq(6.6, 8.1, by = 0.1))
embryo_sbins <- lapply(setNames(ages, ages), function(age) as.data.frame(spatula::eeSbinsModel$new(paste0("s", age))$sbins))
save(embryo_sbins, file = file.path(root, "R", "sysdata.rda"), version = 2, compress = "xz")
