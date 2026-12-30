# MCView 0.3.0

## Before you update

* New look, which each user can turn on or off: "New look" at the top of the screen switches to it, and "Previous look" goes back. The choice is kept in the browser, for all the apps of a server. `MCVIEW_NEW_LOOK=true` in the environment makes it the default of a server.
* Projects with an atlas: the uncorrected expression is lower than before, because it is now the fraction of all the UMIs of a metacell, and not only of the genes that the atlas also has. All the genes of a metacell change by the same factor. In most of the projects that were checked the change was below 10%, and in the most affected one about 25%. Projects don't have to be imported again.
* All the correlations between genes are now of the log2 expression, as in the plots. Before, some were of the expression itself, so the same genes could have different correlations in different places. The lists of correlated genes change in many projects.

## The new look

* Genes, axes, colors and comparisons are chosen at the top of each plot, the sidebars are short, and the controls look and work the same in every tab.
* About starts with a gene/gene plot of two genes that you choose, the heatmap of the marker genes, and questions such as which genes differ between cell types. In a project with an `about.Rmd` of its own, that text comes first, with these beside it.
* Genes: a button swaps the axes. The chosen cell types are shown when their menu is closed.
* Heatmaps: "Find a gene" marks the row of a gene, or adds the gene.
* Query: a table shows which atlas cell types each cell type was matched to.
* A cell type can be compared to all the others, and buttons show the same gene in another tab.
* Manifold: a metacell can be compared to another one, and the genes of the shown gene module are listed.
* Diff. Expression: metacells A and B are marked in the 2D projection, the differences in the table are colored by the side that is higher, and groups can be cleared with a click.
* The lists of cell types are longer and say how many are chosen. The correlation of the gene/gene plot says of how many metacells it is.
* Heatmaps: the mouse over the bar of the cell types shows the cell type, and the legend has only the cell types that are shown. Inner-fold and Stdev-fold say what their colors mean.

## New in both looks

* Annotate: a loaded file can have cell types that the project doesn't have. They get colors, also when the file has no `color` column. Before, their metacells became "(Missing)".
* The gene lists also search the later parts of a name: "Sox10" finds `AK215788;Sox10`.
* Points of metacells are larger, and their size follows the size of the plot and the number of metacells. A size that is set in the config (`scatters_point_size`, `projection_point_size`) or by the user is kept.
* Diff. Expression: "Metadata" compares the metacells of two categories of a metadata field (e.g. treated and control), or of one and all the others, optionally only within chosen cell types.
* Diff. Expression: the plot names the genes that differ the most, marks lateral genes with hollow points, and shows with dashed lines how large a difference has to be. The hover text has the difference also as a ratio (e.g. 8x).
* Query: metacells can be selected in the type predictions by dragging or by cell type, compared with the atlas, copied and zoomed into (#124).
* Heatmaps: "Order by" also takes categorical metadata (e.g. time or condition). The field is shown as a bar, and the bars have a legend and colors that don't change with the zoom.
* Diff. Expression: when a cell type is compared to all the others, the table also shows the other type where each gene is highest, and the difference from it. A gene can be higher than in all the others together, and still not be specific to the type.
* The link of a gene opens a site that fits the project: GeneCards for human, MGI for mouse, and NCBI Gene for others. Before, it was always GeneCards.
* New option in config.yaml, `heatmap_metadata`: the metadata fields that the heatmaps show at the start.
* New option in the settings, "Expression in %". It is off by default.

## Fixed

* The text of the heatmaps' legend is sharper.
* Metacells without a value of a numeric metadata field had the color of the highest values. They are gray now.
* A click on a metacell doesn't clear the cell types that are compared in Annotate.
* Stdev-fold: the default genes are those that vary the most within metacells. They were those with any variation in the largest number of metacells, e.g. housekeeping genes.
* Inner-fold and Outliers: genes with a high fold in some metacells were missing when their folds sum to a negative number (e.g. GNLY and NKG7 in PBMC).
* Query: the red line of the correction factor was in the wrong place. Metacells whose cell type has no color in the atlas are shown, in gray. "Use corrected" says when a gene is not in the atlas, instead of showing zero.
* A cell type with two rows in the file of colors counted its metacells twice.
* Metadata from cells: a cell without a value removed the value of its whole metacell. Import the metadata again to correct it.
* Categories that look like numbers (e.g. clusters 0, 1, 10, or cell types 1.1 and 1.10) stay categories. Import them again to correct it. The import saves the names of these fields in `metadata_categorical.txt`.
* `import_dataset()` with `copy_source_file = TRUE` could overwrite the h5ad file of a previous import.
* `update_metacell_types()` with a file from Annotate keeps the order of the cell types, and the colors of those that are not in the file. The update functions refuse a dataset that doesn't exist.
* `import_dataset()` keeps metacells that the file of cell types lacks, refuses invalid colors, repeated metacells and repeated gene names, and warns about arguments that an existing project ignores.
* Bundles include a linked atlas, and self-contained bundles don't need a GitHub key.
* Bundles include the data file, so "Download data" also works on another server. Before, they had only a link to it. They are larger by the size of this file.
* "Run locally" failed when the data file was a link to a file that doesn't exist on the server.
* "Download data", "Run locally" and bundles don't show the login name and working directory of whoever imported the project.
* Annotate: "Change color" with an empty color, or a file with an empty or invalid color, broke the tab.
* Annotate and Gene modules: a double click on "OK", "Remove" or "Move" changed also the next cell type or gene.
* Changes of the annotation don't reset the filters of the cell types in the other tabs.
* Samples: cell types that were renamed can be chosen.
* Long names of metadata don't squeeze the plots.
* Corrected help texts and documentation, e.g. what a metacell is and what the 2D projection can't show.

# MCView 0.2.72

* "Copy link" at the top of the screen copies a link that opens the app in the same tab, with the same dataset, genes, metadata, coloring and comparison. Changes of the annotation and of the gene modules, the genes of the heatmaps and groups of metacells are not part of the link.

# MCView 0.2.71

* New look: white title bars, one color for everything that is selected or on, the open tab is marked in the sidebar, and notifications are not transparent.
* Cell types: readable with many cell types. Cell types with fewer than 12 metacells are shown as points only, categorical metadata has its own colors (`metadata_colors`), and the hover text shows the metacell or the statistics of the group.
* Heatmaps: the hover text stays inside the plot, "Reset zoom" and "Copy metacells" are in the title, the legend shows full names of many cell types, and a heatmap without metacells says why.
* Annotate: both plots mark all the selected metacells, and the changes from the project are listed. "Apply" is below the choice of the cell type.
* Heatmaps: "Order by" waits for "Update Heatmap", like the other choices.
* Gene modules: "Update" stands out when there are changes that were not saved, and "New module" is next to it.
* Projection QC: the names of the cell types in "Fitted genes per cell type" can be read. Gene correlation: gene names don't overlap.
* "Reset axes" works after coming back from another tab.
* Phones: the plots can be viewed (the page was blank).
* Plots are shown also in browsers without WebGL.
* Better use with the keyboard and with screen readers.

# MCView 0.2.70

* Annotations and gene modules that were not downloaded are kept in the browser: if the app disconnects or is closed, it asks whether to restore them when it is opened again.
* Heatmaps of large datasets (8,000 metacells or more) are clustered in the background: the other users and tabs keep responding, and the heatmap shows that it is being computed.
* The app opens on the About tab, unless the project starts with another tab than the default (QC).
* The default genes separate the cell types and differ from each other (when the config doesn't set `selected_gene1` and `selected_gene2`).
* 2D projections: the legend is below the plot when it is too long to be next to it and there is room (#17). "Legend orientation" sets it.
* 2D projections: the zoom stays the same when the colors, the legend or the size of the window change (it zoomed out a little each time).
* Cell type names with characters such as "<" are shown correctly in the tables of metacells and in the tooltip of the heatmaps.

# MCView 0.2.69

Results that change:

* Correlated genes: a gene is no longer in its own list when some of the cell types are selected.
* Diff. expression: "Use DE genes" leaves out the genes that are hidden in the plot. Query: "Show only fitted genes" also filters the table.
* Heatmaps include metacells without a cell type from the start.
* `import_dataset()`: the returned object doesn't have the matrices of the h5ad file that MCView doesn't use (`total_umis`, `umap_distances`).

New:

* Annotate: "Undo". A cell type has to be chosen before "Apply", which used to remove the cell type of the selected metacells.
* The browser asks before a refresh loses annotations or gene modules that were not downloaded, and both are kept when switching datasets.
* 2D projections and gene scatters keep the zoom and the selection tool when they are drawn again.
* Heatmaps show how many metacells are shown and why, and when the chosen options are not applied yet.
* Gene modules: "Update Heatmap", and unsaved changes can be saved after choosing another module.
* Diff. expression: the table says what is compared and is exported with the gene type. Atlas and Diff. expression: the legend can be horizontal, which shows all the cell types (#17).
* Query: gene metadata can be exported.
* QC, Manifold, Genes and Cell types have help buttons, and empty plots say what to select. The About tab explains metacells and where to start (projects with an edited About text keep it).
* A lost connection shows a message with a button to reload the page.

Layout:

* The sidebar scrolls separately, so the plots stay in view.
* Boxes are aligned in all the tabs, and are in one column in narrow windows; plot buttons no longer cover the titles of narrow plots.
* Better text contrast, visible keyboard focus, and names for icon buttons.
* Switching datasets or updating the tabs stays in the current tab.

Fixes:

* Manifold: "Add genes" without selected genes no longer disconnects the app.
* Correlated genes: the "Color" and "2D" buttons work for every axis.
* Atlas: the projection can be colored by the gene modules of the atlas.
* Gene modules: dragging on the heatmap zooms.
* Copying genes no longer replaces the metacells in the clipboard.
* Gene correlation: gene names are accepted in any case, and results are cleared when the dataset changes.
* Samples: full sample names, and messages instead of empty plots.
* Cell types: the chosen cell types are kept when an annotation edit doesn't change the list of cell types.

Performance:

* `import_dataset()` needs less than half the memory on large datasets (15K metacells x 20K genes: 27 to 12 GB) and is faster.
* Markers, Gene modules and the fold heatmaps open faster from the second time the app starts, and so do projects without default genes in the config: the app keeps the clusterings and the default genes in hidden files in the project, when it can write there.
* Plots of large datasets are sent compressed (2 to 5 times less data), and the first plot appears sooner.
* Large datasets: faster Cell types plots, clipboard, metacell lists, selection of many metacells, and coloring by cell type. Tables of more than 500 metacells are paged.
* Samples: faster reading of the cell metadata, and diff. expression of a few cell types.
* Projection QC and Atlas no longer load the expression matrices only for their names, which saves GBs with large atlases.

# MCView 0.2.68

Results that change:

* Diff. expression: p-values are computed relative to all the UMIs. They were relative only to the genes that passed the fold threshold, so some genes were wrongly shown as significant or not significant.
* Samples: with numeric sample ids, plots showed the expression of other samples; cell type percentages were 100 times too high when coloring; samples without the cell type are shown as 0.
* 2D projections and scatter plots: the color scale follows the chosen limits.
* Heatmaps: "Local" enrichment follows the clipboard and categorical filters; "Download matrix" with metadata gave metacells the values of other metacells; "Update genes" no longer adds genes that are not markers; a missing metadata value no longer moves its cell type to the end.
* Gene correlation: the heatmap follows the cell type filter, "Mask low correlations" works again, and the exported header describes the calculation.
* Correlated genes of gene modules and metadata follow the cell type filter.
* Cell types: the cell type filter also applies with metadata on the x axis, edited cell type colors are used, and custom Y axis limits no longer change the box plots.
* QC: zero-fold values are labelled as natural log (ln).
* Flow: gene trajectories are drawn at the correct times.

Import and bundles:

* `import_dataset()`: a failed import keeps the previous dataset; importing from the project's own `metacells.h5ad` no longer deletes it.
* `create_bundle()` no longer deletes the project when the bundle has the project's path.
* `create_bundle(self_contained = TRUE)` used the code of version 0.2.9 instead of the latest release, and the app didn't start.
* `dataset_rm()` and re-importing a linked dataset no longer delete the files it links to.
* Importing a query with an atlas failed when the projected folds were sparse.
* `update_metacell_types()`: metacells that are not in the file keep their cell type. `update_metadata()` no longer drops metacells missing from the previous metadata.
* Metacells and samples named by numbers (e.g. "007", "1.10") keep their names.
* `import_cell_metadata()` ignores cells whose metacell is not in the dataset, and reports duplicated cells.
* `import_dataset()`: `gene_names` works with the QC tables, `layout` can be given without `default_graph`, `metacell_graphs` accepts tibbles, h5ad files without lateral or marker genes can be imported, and less memory is used.

Other fixes:

* Annotate: "Reset" no longer hides metacells after cell types were renamed, merged or deleted; loading a file keeps the order of the cell types; cell types can be moved after one was deleted.
* Gene modules: moving a new gene to its own module no longer deletes it; empty modules show a message.
* Diff. expression: clicking a metacell in another tab no longer clears the chosen cell types; "Use DE genes" no longer loads the genes of a previous comparison.
* Genes: "Filter by clipboard" works when coloring by the clipboard.
* Outliers: "Update genes" with "Local" no longer disconnects the app.
* Metadata fields and gene modules can have any name, such as `x` or `cell_type`; logical metadata fields can be compared with cell types.
* Atlas: clicks no longer change the selection in the Query tab.
* Plots are no longer blank when a collapsed box is expanded after visiting another tab.
* Switching datasets keeps the plot download options and the chosen tabs.

Performance:

* Correlations of a gene, gene module or metadata field with all the genes are 3 to 9 times faster on large datasets.
* "Run locally": downloading the project no longer blocks the other users.
* Samples: the first plot of an app with many cells appears about 3 seconds sooner.
* Manifold: 2D layouts and graphs load faster.

# MCView 0.2.67

* `import_dataset()` computes the metacell distances of the default markers in time quadratic rather than cubic in the
  metacells (hours at about 38,000 metacells), with the same result.
* The distances of `cor_dist()` carry the `method` attribute of `tgs_dist()` ("euclidian" in some tgstat versions), so they
  are identical to `tgs_dist(tgs_cor())`.

# MCView 0.2.66

* Heatmaps: "Update genes" with Local values is several times faster on large datasets.
* `import_dataset()` no longer deletes the project's other datasets, and a failed import no longer leaves a broken dataset.

# MCView 0.2.65

Fixes:

* Annotate: "Apply" and "Create New Cell Type" could change other metacells than those selected in the table; a rejected selection no longer creates an empty cell type.
* Metacells without a cell type were hidden from the projection and the scatter of the Genes, Annotate and Gene modules tabs.
* Heatmaps: stayed blank after a cell type was renamed, merged or deleted; without "Force cell type", metacells with few non-zero genes were dropped and the others shifted; the legend of the cell types was cut and the genes legend was not shown; the color bar now says what the values are.
* Plots came back blank after visiting several tabs (the browser ran out of WebGL contexts).
* Clipboard: "Remove selected" removed another metacell.
* Atlas: coloring the projection by a metadata field of the atlas failed when the query doesn't have that field.
* Samples: coloring by a gene failed with a single sample; coloring metacells by a gene without counts failed.
* Diff. expression: an annotation edit reset the chosen metacells or cell types; lasso selections were not added to a non-empty group B; empty groups show a message.
* Gene modules: a gene could be added twice to a module; genes of a loaded file that are not in the dataset broke the module views; projections colored by a module follow its edits.
* Gene correlation: the cell type filter follows the session's annotation; a gene without counts got noise correlations on some platforms; more than 30 correlations per gene can be requested; the exported file keeps its header.
* Cell types: "Facet by: Cell type" failed with cell types on the x axis; the cell types are shown in their defined order, and cell types named by numbers are ordered 1, 2, ..., 10 (also in projects imported before).
* Annotate: the metacells of a deleted cell type are shown as "(Missing)" and can be annotated again; the tab is usable in a narrow window; editing gene modules no longer resets the gene, metadata field or module that other plots show.
* Flow: gene trajectories used a wrong time window when the flow didn't start at the first time bin.
* Query: "(dissimilar)" labels and the comparison with a previous projection are matched by metacell; "Show only fitted genes" of a group uses the group's cell types.
* Samples: diff. expression with a sample that lacks the chosen cell types shows a message instead of failing.
* `update_metadata_colors(overwrite = FALSE)` discarded the previous colors; `update_metadata()` failed when `metacell` was not the first column; `light_version` did not exclude the Gene correlation tab; the `update_*()` functions support old bundles with a `project` directory.
* QC: the value boxes, the percentile labels and the hover texts are readable at every window width; the ECDF axis label matches the curve. The control bar's tabs, the Gene correlation buttons, the Annotate color codes, the projection and scatter legends and the plot settings sidebars were fixed for narrow windows and many cell types. The Stdev-fold heatmap has a color scale that shows its values.

Performance:

* Heatmaps are drawn ~5 times faster, and are not drawn again when an unrelated input changes.
* Diff. expression of cell types and groups no longer copies the expression matrix; the comparison, its scatter and the projections of the Annotate, Diff. Expression and Query tabs are cached; selecting a row of the table highlights the gene without redrawing the scatter.
* Faster gene correlations, default markers, lookups of stored correlations and projections colored by cell type; sparse matrices stored as triplets are read as compressed columns.
* Default point sizes are rounded, so that users with different screens share the cached plots.
* The names of the genes and metacells are stored next to the expression matrix (`mc_dimnames`; written at import, and at the first start of projects imported before, when their directory is writable). Apps read the matrix while the page renders, or, when the config sets the default genes (`selected_gene1`, `selected_gene2`), not until a tab needs it (1.3 GB for 33K genes x 5.3K metacells).
* Heatmaps: "Update genes" with local enrichment is 2 to 4 times faster and uses a fraction of the memory.
* The top correlated genes of a gene, the default colors of metadata fields and the gene labels are computed once per process.
* Diff. expression: the metacell selectors send ~3.5 times less data and no longer add an element per metacell to the page.

# MCView 0.2.64

* Apps open 2 to 3 s faster when they start.
* `MCVIEW_SHINY_CACHE_DIR` (or `shiny_cache_dir` in the config) keeps an app's plots across restarts, so it opens faster after one.

# MCView 0.2.63

* Projects imported before June 2023: the QC tab's max inner-fold and zero-fold plots work again, and projects imported with MCView 0.2.7 to 0.2.9 that have metadata no longer disconnect.

# MCView 0.2.62

Performance:

* Apps start about twice as fast and use 2 to 6 times less memory.
* Tabs load when first opened and send much less data to the browser.
* Heatmaps open without clustering the metacells (`update_default_clusterings()` for existing projects; `MCVIEW_CLUSTERING_CACHE_DIR` shares clusterings between a server's apps).
* Faster gene correlations, diff. expression, and cell type and sample comparisons.
* Recomputing the 2D projection no longer blocks the other users of the app.
* Restart a running app after re-importing its project or calling an `update_*()` function.

Fixes:

* Query tab: metacell mode tested the dataset's first metacell instead of the chosen one.
* Gene correlation tab: Module mode ignored the cell type filter, and "Individual genes" failed for a gene without counts.
* Samples tab: the sample types plot failed (since 0.2.48), diff. expression could fail or show stale results, and changing the projection coloring reset the chosen samples.
* Heatmaps: "Order by" was reset when the markers changed, zooming re-clustered the metacells, and the Markers heatmap failed when the project wasn't writable.
* Atlas tab: coloring by query cell type drew stacked duplicate points and didn't follow annotation edits.
* A failed 2D projection recompute, a zero-size plot, or a browser reconnecting after a restart could break the app.
* The clipboard-colored projection didn't refresh, and hovers on "Age" metadata showed the first metacell's age.
* Import stops with a clear message when Python anndata >= 0.13 or pandas >= 3 is installed.
* Multi-dataset projects: heatmaps, Annotate colors and the Genes metadata choices now follow a dataset switch.

# MCView 0.2.55

* Made `qs` an optional (`Suggests`) dependency instead of a hard requirement. New projects are serialized with `qs2`; `qs` is only needed to read legacy `.qs` caches from pre-0.2.54 projects, and a clear message now points to re-importing (or installing `qs`) when it is missing. This removes the archived-from-CRAN `qs` (and its `stringfish` build conflict) from the default install and the Docker image.
* Docker: fixed `start_app.R` file permissions so the container runs under an arbitrary non-root UID (Kubernetes / OpenShift). The launcher is now owned by `root:0` with group/world read+execute, avoiding `cannot open file './start_app.R': Permission denied`.

# MCView 0.2.54

* Switched serialization from `qs` to `qs2` (`qs` was removed from CRAN). New cache files are saved in `.qs2` format. Existing projects with `.qs` cache files are still supported via the legacy `qs` package (installed from GitHub).

# MCView 0.2.53

* Fix: stroke was not working in the atlas tab.
* Fix: "Gene", "Gene module" and "Metadata" selectors were not working in the atlas tab.

# MCView 0.2.52

* Fix: 's' was considered as a new line character in gene list input in the 'Gene correlation' tab.

# MCView 0.2.51

* Added categorical filtering to the Markers tab.
* Added sina/violin plots to the Cell types tab and added the option to set x axis to categorical metadata. 
* Added facets to the Cell types tab.

# MCView 0.2.50

* Added "Gene correlation" tab.

# MCView 0.2.49

* Added "Apply" button (and apply behaviour) to the 'Markers' tab. 

# MCView 0.2.48

* Added controls for plotly download format, width, height and scale.
* Fix: new cell types loaded from annotation file were not updated in all tabs.

# MCView 0.2.47

* Fix: diff. expr. crashed when comparing metacells.

# MCView 0.2.46

* Added "Move up" and "Move down" buttons to the 'Cell types' tab.
* Added "Random seed" input to the 'Manifold' tab.

# MCView 0.2.45

* Reorder boxplot in cell types tab by cell type colors table. 
* Added "Show correlations" button, and compute correlation based on selected cell types in the 'Cell types' tab.

# MCView 0.2.44

* Added "Use DE genes" button to the 'Markers' tab, that uses the significantly differentially expressed genes from the 'Diff. Expr.' tab.

# MCView 0.2.43

* Added "Highlight selected genes" option to the 'Markers' tab.
* Added help for the 'Markers' tab.
* Fix: changing `force_cell_type` did not update the heatmap when in zoom mode.
* Fix: show "Enrichment type" toggle when filtering by clipboard, and allow updating genes.
* Added profiling mode for debug purposes.

# MCView 0.2.42 

* Fix: apps did not start when `light_version` was TRUE.

# MCView 0.2.41

* Projects are now deployment-ready by default. An app.R file is automatically added during dataset import.
* Unified the project and bundle structures - no need for a separate bundle creation step for basic deployment.
* Added "Download data" button.
* Keep the creation command in the config directory.
* Added `copy_source_file` parameter to import_dataset to optionally copy the source h5ad file instead of creating a symlink.
* Improved project directory handling with streamlined overwrite logic.
* Added missing dataset name detection in import_dataset.

# MCView 0.2.40 

* Show metadata in markers heatmap tooltip.
* Added search to cell type selectors.
* Reset on apply by default in `Annotate` tab.

# MCView 0.2.39

* Added `log2` option to the scatter plots.
* Fix: 'Stroke' was not working in the 2D projection plots.

# MCView 0.2.38

* Show GeneCards buttons also when Show-Correlations is off.

# MCView 0.2.36

* Fix: Metadata/Gene correlations were not shown.

# MCView 0.2.35

* Changed default of 'Show correlations' to FALSE.

# MCView 0.2.34

* Added an option to view corrected gene expression in the 'Genes' tab (discussion #170).
* Added cell type selectors to the 'Annotate' tab.
* Turn off the correlations on the 'Genes' tab by default when selecting a subset of the cell types. 

# MCView 0.2.33

* Added cell type selector to the 'Genes' tab.
* Added correlation between the genes/metadata shown in the 'Genes' tab.
* Fix: rescale metadata colors on zoom in 'Markers' tab.
* Fix: Adding new cell type prevented the use of diff. expression tab.
* Disabled 'select all' in 'Markers' gene selector.

# MCView 0.2.32

* Search genes by `startsWith` instead of `contains`.
* Slightly larger default point size in gene/gene plots.
* Do not show cell types with no metacells in the 'Markers' tab (issue #161).

# MCView 0.2.31 

* Do not reorder tabs when they are set in the config file.

# MCView 0.2.30

* Added an option to include metadata when downloading marker heatmap.

# MCView 0.2.29 

* Added "Enrichment type" toggle to the 'Markers' tab.

# MCView 0.2.28

* Added an option to show only fitted genes in the projected fold tab.
* Moved "Order by" and "Force cell type" to left sidebar in the 'Markers' tab.
* Added "Order cell types by" option to the 'Markers' tab.
* Fix: legend did not appear in the 'Markers' tab when using `ggplot 3.5.0`.

# MCView 0.2.27

* Added an option to order by metadata when 'force cell type' is FALSE.
* Added lateral/noisy labels to gene selectors.

# MCView 0.2.26 

* Multiple fixes:
- Fix: loading of light_version bundles was broken.
- Fix: `projection_point_size` and `scatters_point_size` were not detected when added in `other_params`. 
- Fix: import warned when there were metacells withour an edge when providing `default_graph` parameter.

* `About` tab is now the first in light-version bundles. 

# MCView 0.2.25 

* Added an option to exclude lateral and noisy genes from marker heatmap.

# MCView 0.2.24

* Added 'Load genes' and 'Save genes' buttons to the 'Markers' tab.
* Added 'Top correlated' widgets to metadata and gene modules.
* Added some missing package imports.

# MCView 0.2.23

* Fix: plot limits were sometimes too low in differential expression plots.

# MCView 0.2.22

* Added an option to sort gene heatmaps by metadata within each cell type. 
* In 'Projection QC' tab, changed percentage of 'similar' to percentage of 'dissimilar' metacells.

# MCView 0.2.21

* Fixed gene name colors in the 'Gene modules' tab. 

# MCView 0.2.20 

* Fixed metadata colors at 2D projections (previously the breaks were simply ignored)

# MCView 0.2.19

* Added an option to use disk for shiny caching (`see shiny_cache_dir` and `shiny_cache_max_size` parameters in `create_bundle`)
* Fix: sidebar still showed spaces for excluded tabs.

# MCView 0.2.18

* Added 'overwrite' parameter to `import_dataset`.
* Fixed an edge case in which a cell type was not continuous in the markers heatmap order.

# MCView 0.2.17

* Fix: atlas tab was not working after the new UMAP feature.
* Use corrected expression in the differential expression in the Query tab. 
* Mark dissimilar metacells in metacell selectors.

# MCView 0.2.16

* Added gene colors legend to the 'Markers' tab.

# MCView 0.2.15

* Added 'any' cell type to gene metadata table at Query tab.
* Added a value box with % of fitted genes out of atlas markers.

# MCView 0.2.14

* Query tab improvements: added a correction factor line and an option to show only fitted genes.

# MCView 0.2.13 

* Added UMAP computation given anchor genes to the 'Manifold' tab.

# MCView 0.2.12

* Added `Sample types` plot to the `Samples` tab.
* Fixed a few bugs in the `Samples` tab.

# MCView 0.2.11

* Fix: fitted gene plot was not shown when 'corrected_factor' was missing from the input data.

# MCView 0.2.10

* Changed zero-fold per gene plot to show expression vs zero-fold. 
* Added two static plots to About tab.
* Added "top-correlated" panel to "Cell types" tab.
* Added "inner-std" plot to QC panel. 
* Added "Stdev-fold" tab.
* Added "Projection QC" tab
* Fix: differential expression between metacells did not work with most recent version of `qs`.
* Added Lasso selection in Annotation and Differential Expression tabs.
* Added "# of metacells with significant inner-fold" to the "QC" tab.
* Filter lateral/noisy genes from diff expression plots.
* Annotate genes with their lateral/noisy status + gene modules.

# MCView 0.2.9

* Fixed import according to newest metacells version.

# MCView 0.2.8

* Added the 'QC' tab. Please re-import your dataset in order to enable it.
* Moved some of 'gene/gene' and 'projection' controls to below the plot. 
* Added 'excluded_tabs' to the config file.
* Added a footer with MCView and metacells versions.
* Some modifications to the 'Genes' tab layout. 
* Added an option to color the 2D projection by an axis from the Gene/Gene plot. 

# MCView 0.2.7

* Added QC metrics to the manifold tab.
* Fix: import_cell_metadata was overwriting existing metadata
* Fix: import crashed when metacell_types had missing colors

# MCView 0.2.6

* Use new `metacells` version. Note that old `anndata` objects will not work with this version without conversion.
* Added an option to bundle a 'light' version without the option to change the genes on heatmaps.
* Fixed resolution of heatmap plots.
* Added a 'rename' modal to the 'Annotate' tab.
* Fixed order of negative correlations in the left panels. Fixes #127.
* Added an option to use 'gene_names' parameter with atlas projection. 
* Use the name of the dataset as title by default.
* Rasterized Type Prediction plot.

# MCView 0.2.5

* Added tab selector. 
* Runtime optimizations: load tabs only on click.
* Some css fixes.
* Changed default 'about' document.
* Added preloader spinner.
* Allow using `run_app` with the bundle folder.
* Added cell metadata support for metacell1 import. 
* Fix: clicking on a cell type on the manifold legend was sometimes not aligned with the gene/gene plot. 
* Fix: categorical metadata tooltip was wrong in projection plots.
* Changed metacell selectors to search with "contains" instead of "startWith" behaviour. 

# MCView 0.2.4

* Add an option to add metacells to clipboard by number 
* runtime optimizations: use virtualSelectInput 

# MCView 0.2.3

* Added support for gene modules ('Gene modules' tab). 
* Added 'Outliers' tab.
* Added Clipboard functionality.
* Added support for alternative gene names. 
* Added control over the number of clusters / whether to cluster at all in the import phase.
* Added new selection controls to Annotate tab ('Gears' symbol on the upper right of 'Metacell Annotation' box).
* Bug fix: heatmaps crashed when only a single gene was chosen.  
* Bug fix: automatically color cell types missing from cell type colors file.
* Bug fix: Diff expr. crashed when there was only a single cell type.
* Bug fix: Wrong tooltip in metadata/metadata scatter plot. 
* Bug fix: Annotation colors in markers heatmap were scaled relative to current zoom.
* Added control for marker selection parameters in `import_dataset`.
# MCView 0.2.2

* Added support for atlas projections ('Atlas', 'Query' and 'Projected-fold' tabs)
* Added tooltip and interactive clicks to heatmaps ('Markers' and 'Projected-fold' tabs)
* Added zoom for heatmaps. 
* Homogenize Annotate, Diff. Expr and Genes tabs. 
* Added 'Cell types' tab. 
* Added support for cell metadata using the 'Samples' tab. 
* Allow coloring by categorical metadata annotations. 
* Moved flow graphs to their own tab named 'Flow'. 
* `create_project` and `import_dataset` now accept the config file parameters. 
* Added option to force x and y limits to be the same in gene/gene plots.
* Added an option to show x=y line in gene/gene plots.

# MCView 0.2.1

* Added Metadata tab.
* Added Markers tab.
* Added inner-fold matrix to markers tab. 
* Added an option to compare cell types on Metacell tab. 
* Added a download button.
* Added a busy spinner. 
* `create_project` now only takes a path (instead of path + project name)
* implicitly create a project when importing
* import cell type annotation using a single file that contains both metacell types and cell type colors. 
* Bug fixes: issues #48, #51, #52, #60, #62 and more. 
* Changed gene selectors on the manifold tab to be on-demand (to reduce initialization time).
* Added (some) caching.

# MCView 0.2.1

* A few bug fixes. See issues #36, #37, #38, #40, #41 and #42. 

# MCView 0.2.0

* First stable version.


