#' BEATLE FLOW UI Function
#'
#' @description A shiny Module.
#'
#' @param id,input,output,session Internal parameters for {shiny}.
#'
#' @noRd
#'
#' @importFrom shiny NS tagList
mod_beatle_flow_ui <- function(id) {
    ns <- NS(id)
    tagList(
        generic_column(
            width = 12,
                generic_box(
                    title = "Type composition",
                    width = 12,
                    plotOutput(ns("Type_composition_beatle_flow"), height = "200px"),
                    status = "primary",
                    solidHeader = TRUE
                )
        ),
        fluidRow(
            generic_column(
                width = 5,
                generic_box(
                    title = "spatio-temporal flow, spatial view",
                    plotOutput(ns("st_flow_spat"), height = "300px"),
                    status = "primary",
                    solidHeader = TRUE
                )
            ),
            generic_column(
                width = 12,
                generic_box(
                    title = "spatio-temporal contributions, spatial view",
                    plotOutput(ns("st_flow_spat_contribs"), height = "300px"),
                    status = "primary",
                    solidHeader = TRUE
                )
            )
        )
    )
}


mod_beatle_flow_sidebar_ui <- function(id) {
    ns <- NS(id)
    tagList(
        list(
            div(
                # id = ns("sidebar_select"),
                shinyWidgets::radioGroupButtons(
                    inputId = ns("mode"),
                    label = "Select display:",
                    choices = c(
                        "Types",
                        "SMCs"
                    ),
                    selected = "Types",
                    justified = TRUE
                ),
                shinyWidgets::radioGroupButtons(
                    inputId = ns("from_to"),
                    label = "Select direction:",
                    choices = c(
                        "To",
                        "From"
                    ),
                    selected = "To",
                    justified = TRUE
                ),
                uiOutput(ns("display_select_type_smc_ui")),
                uiOutput(ns("display_select_tbin_ui")),
                uiOutput(ns("display_select_sbin_ui"))
            )
        )
    )
}


mod_beatle_flow_server <- function(id, dataset, metacell_types, cell_type_colors, gene_modules, globals) {
    moduleServer(
        id,
        function(input, output, session) {
            ns <- NS(id)

            metacell_names <- metacell_names_reactive(dataset)
            metacell_colors <- metacell_colors_reactive(dataset, metacell_names, metacell_types, cell_type_colors)
            display_selector_spat_type(input, output, session, dataset, ns, metacell_names, metacell_colors, metacell_types, cell_type_colors)
            data <- spatial_flows_reactive(dataset, min_flow = 1e-7)

            display_selector_tbin(input, output, session, reactive(sort(as.numeric(unique(data()$f_sm_sb_tb$time_bin)))), ns)
            display_selector_sbin(input, output, session, reactive(unique(data()$f_sm_sb_tb$sbin)), ns)

            output$st_flow_spat <- renderPlot({
                g = beatle_flow_plot(input, data(), dataset, metacell_names, metacell_types, cell_type_colors, main = T)
                grid::grid.draw(g)
            })

            output$Type_composition_beatle_flow = renderPlot({plot_type_composition_beatle_flow(input, output, session, dataset, data(), metacell_types, metacell_names, cell_type_colors)})

            f_th = 0.1
            output$st_flow_spat_contribs <- renderPlot({
                g = beatle_flow_plot(input, data(), dataset, metacell_names, metacell_types, cell_type_colors, f_th)
                grid::grid.draw(g)
            }, height = function(){300*n_contribs(input, data(), metacell_names, metacell_types, f_th)})

    })
}


# The spatial data with only the flows above min_flow, which are a small part of them
spatial_flows_reactive <- function(dataset, min_flow) {
    data <- spatial_data_reactive(dataset)
    reactive({
        flows <- data()
        flows$ed <- flows$ed[flows$ed$flow > min_flow,]
        flows
    })
}

plot_type_composition_beatle_flow = function(input, output, session, dataset, data, metacell_types, metacell_names, cell_type_colors){
    
    req(input$mode)

    metacell_types_df = metacell_types()

    if(input$mode == 'Types'){
            req(input$display_select_type_smc %in% metacell_types_df$cell_type)
            selected = input$display_select_type_smc
    }else if(input$mode == 'SMCs'){
            req(input$display_select_type_smc %in% metacell_names())
            smc = input$display_select_type_smc
            selected = metacell_types_df[metacell_types_df$metacell == smc,]$cell_type
    }

    flow = data$f_sm_sb_tb
    flow = flow[flow$cell_type == selected,] %>% group_by(smc, time_bin) %>% summarise(f = sum(f))
    flow_total = flow %>% group_by(smc) %>% summarise(f = sum(f))
    relevant_smcs = flow_total[flow_total$f > 0,]$smc
    flow = flow[flow$smc %in% relevant_smcs,]
    flow$time_bin = factor(flow$time_bin, levels = as.character(sort(as.numeric(unique(flow$time_bin)))))

    if(input$mode == 'SMCs'){
        flow$selected = flow$smc == smc
    }else{
        flow$selected = FALSE
    }

    ctype_color = metacell_types_df$mc_col
    names(ctype_color) = metacell_types_df$metacell

    g = ggplot(flow, aes(y=f, x=smc, fill = smc)) + 
            geom_bar(stat = "identity", aes(color = selected), linewidth = 1.5) + 
            facet_wrap(~time_bin, nrow = 1) + 
            scale_fill_manual(values=ctype_color) + 
            scale_color_manual(values = c("TRUE" = "black", "FALSE" = "white")) +
            guides(color = "none") +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
                    legend.title = element_blank(),
                    axis.title = element_blank(),   
                    axis.text = element_text(size = 16),
                    legend.text = element_text(size = 18),
                    plot.title = element_text(size = 20, face = "bold"),
                    strip.text = element_text(size = 18)) + ggtitle(selected) + guides(fill="none")

    return(g)

}

summarise_flow_spatial = function(data, to_plot, tb, sb, metacell_types, metacell_names, from = TRUE){

    flow = data$ed

    if(to_plot %in% metacell_types()$cell_type){

        flow = flow[,c('type1', 'type2', 'sbin1', 'sbin2', 'time_bin','flow')]
        colnames(flow) = c('ent1', 'ent2', 'sbin1', 'sbin2', 'time_bin','flow')

    }else if(to_plot %in% metacell_names()){

        flow = flow[,c('smc1', 'smc2', 'sbin1', 'sbin2', 'time_bin','flow')]
        colnames(flow) = c('ent1', 'ent2', 'sbin1', 'sbin2', 'time_bin','flow')

    }

    if(length(sb) == 1){
        if(sb == 'ALL'){
            sb = unique(flow$sbin2)
        }
    }

    plot_focus = flow[flow$ent2 == to_plot & flow$sbin2 %in% sb & flow$time_bin == tb, ]
    plot_focus = plot_focus %>% group_by(ent2, sbin2) %>% summarise(flow = sum(flow))

    if(from){

        plot_dynamics = flow[flow$ent1 == to_plot & flow$sbin1 %in% sb & flow$time_bin == as.character(as.numeric(tb)+1), ]
        plot_dynamics = plot_dynamics %>% group_by(ent1, ent2, sbin1, sbin2) %>% summarise(flow = sum(flow))
        
    }else{

        plot_dynamics = flow[flow$ent2 == to_plot & flow$sbin2 %in% sb & flow$time_bin == tb, ]
        plot_dynamics = plot_dynamics %>% group_by(ent1, ent2, sbin1, sbin2) %>% summarise(flow = sum(flow))

    }

    return(list(plot_focus = plot_focus, plot_dynamics = plot_dynamics))
}

n_contribs = function(input, data, metacell_names, metacell_types, f_th){
    
    metacell_types_l = metacell_types()$cell_type
    names(metacell_types_l) = metacell_types()$metacell
    data$ed$type1 = metacell_types_l[data$ed$smc1]
    data$ed$type2 = metacell_types_l[data$ed$smc2]
    
    if(input$mode == 'Types'){
        req(input$display_select_type_smc %in% metacell_types()$cell_type)
    }else if(input$mode == 'SMCs'){
        req(input$display_select_type_smc %in% metacell_names())
    }

    tbin_time = unique(data$f_sm_sb_tb[,c('time_bin', 'age')])$age
    names(tbin_time) = unique(data$f_sm_sb_tb[,c('time_bin', 'age')])$time_bin

    to_plot = input$display_select_type_smc

    tb = input$display_select_tbin
    sb = input$display_select_sbin

    flow_plot = summarise_flow_spatial(data, to_plot, tb, sb, metacell_types, metacell_names, from = input$from_to == 'From')

    if(input$from_to == 'From'){
        to_flows = unique(flow_plot$plot_dynamics$ent2)

        idx = 0
        for(to_flow in to_flows){
            plot_focus_to_flow = flow_plot$plot_dynamics[flow_plot$plot_dynamics$ent2 == to_flow,] %>% group_by(sbin2) %>% summarise(flow = sum(flow))
            if(sum(plot_focus_to_flow$flow)/sum(flow_plot$plot_focus$flow) >= f_th){
                idx = idx + 1
            }
        }
    }else{

        from_flows = unique(flow_plot$plot_dynamics$ent1)

        idx = 0
        for(from_flow in from_flows){
            plot_focus_from_flow = flow_plot$plot_dynamics[flow_plot$plot_dynamics$ent1 == from_flow,] %>% group_by(sbin1) %>% summarise(flow = sum(flow))
            if(sum(plot_focus_from_flow$flow)/sum(flow_plot$plot_focus$flow) >= f_th){
                idx = idx + 1
            }
        }
    }

    return(idx)
}

beatle_flow_plot = function(input, data, dataset, metacell_names, metacell_types, cell_type_colors, f_th, main = F){
    
    metacell_types_l = metacell_types()$cell_type
    names(metacell_types_l) = metacell_types()$metacell
    data$ed$type1 = metacell_types_l[data$ed$smc1]
    data$ed$type2 = metacell_types_l[data$ed$smc2]
    
    if(input$mode == 'Types'){
        req(input$display_select_type_smc %in% metacell_types()$cell_type)
    }else if(input$mode == 'SMCs'){
        req(input$display_select_type_smc %in% metacell_names())
    }
    g = NULL

    tbin_time = unique(data$f_sm_sb_tb[,c('time_bin', 'age')])$age
    names(tbin_time) = unique(data$f_sm_sb_tb[,c('time_bin', 'age')])$time_bin

    to_plot = input$display_select_type_smc

    if(input$mode == 'Types'){
        cell_type_colors_tab = cell_type_colors()
        color = cell_type_colors_tab[cell_type_colors_tab$cell_type == to_plot,]$color
    }else if(input$mode == 'SMCs'){
        metacell_types_tab = metacell_types()
        color = metacell_types_tab[metacell_types_tab$metacell == to_plot,]$mc_col
    }

    tb = input$display_select_tbin
    sb = input$display_select_sbin

    flow_plot = summarise_flow_spatial(data, to_plot, tb, sb, metacell_types, metacell_names, from = input$from_to == 'From')
    plot_focus = flow_plot$plot_focus[,c('sbin2', 'flow')]
    plot_dynamics = flow_plot$plot_dynamics

    tbin_time = unique(data$f_sm_sb_tb[,c('time_bin', 'age')])$age
    names(tbin_time) = unique(data$f_sm_sb_tb[,c('time_bin', 'age')])$time_bin
    tbin_time_l = paste0(names(tbin_time), ' ~E',tbin_time)
    names(tbin_time_l) = names(tbin_time)

    if(main){
        
        bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus, color)
        bp = flow_arrow_plot(bp, data, tb, plot_dynamics)
        bp = bp + gg_theme() + ggtitle(sprintf('%s \n time bin %s ~E%s, %s', to_plot, tb, unname(tbin_time_l[tb]), ifelse(sb == 'ALL', '', sprintf('\n %s', sb))))

        return(bp)

    }else{

        p = list()
        idx = 1

        if(input$from_to == 'From'){

            to_flows = unique(plot_dynamics$ent2)
            to_flows = c(to_plot, to_flows[to_flows != to_plot])

            flow_frac = sum(plot_focus$flow)

            for(to_flow in to_flows){
                # "to flow" related to focus
                plot_focus_to_flow = plot_dynamics[plot_dynamics$ent2 == to_flow,] %>% group_by(sbin2) %>% summarise(flow = sum(flow))

                if(sum(plot_focus_to_flow$flow)/flow_frac >= f_th){

                    # focus related to "to flow"
                    plot_focus = plot_dynamics[plot_dynamics$ent2 == to_flow,] %>% group_by(sbin1) %>% summarise(flow = sum(flow))

                    bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus, color)
                    bp = flow_arrow_plot(bp, data, tb, plot_dynamics[plot_dynamics$ent2 == to_flow,])
                    bp = bp + gg_theme() + 
                        ggtitle(sprintf('[%s]->%s \n time bin [%s] -> %s %s', 
                                to_plot, to_flow, tb, as.character(as.numeric(tb)+1), ifelse(sb == 'ALL', '', sprintf('\n %s', sb))))
                    p[[idx]] = bp

                    # "to flow" related to focus
                    flow_plot = summarise_flow_spatial(data, to_flow, as.character(as.numeric(tb)+1), sb, metacell_types, metacell_names, from = F)
                    plot_dynamics_to_flow = flow_plot$plot_dynamics
                    plot_dynamics_to_flow = plot_dynamics_to_flow[plot_dynamics_to_flow$ent1 == to_plot,]

                    if(input$mode == 'Types'){
                        cell_type_colors_tab = cell_type_colors()
                        color2 = cell_type_colors_tab[cell_type_colors_tab$cell_type == to_flow,]$color
                    }else if(input$mode == 'SMCs'){
                        metacell_types_tab = metacell_types()
                        color2 = metacell_types_tab[metacell_types_tab$metacell == to_flow,]$mc_col
                    }

                    bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus_to_flow, color2)
                    bp = flow_arrow_plot(bp, data, tb, plot_dynamics_to_flow)
                    bp = bp + gg_theme() +
                        ggtitle(sprintf('%s->[%s] \n time bin [%s] -> %s %s', 
                                    to_plot, to_flow, tb, as.character(as.numeric(tb)+1), ifelse(sb == 'ALL', '', sprintf('\n %s', sb)))) 
                    p[[idx + 1]] = bp

                    # general to flow
                    plot_focus_to_flow_tot = flow_plot$plot_focus[,c('sbin2', 'flow')]
                    bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus_to_flow_tot, color2)
                    bp = bp + gg_theme() + 
                        ggtitle(sprintf('%s \n time bin %s %s', 
                                        to_flow, as.character(as.numeric(tb)+1), ifelse(sb == 'ALL', '', sprintf('\n %s', sb)))) 
                    p[[idx + 2]] = bp

                    idx  = idx + 3
                }
                    
            }
        }else{
            from_flows = unique(plot_dynamics$ent1)
            from_flows = c(to_plot, from_flows[from_flows != to_plot])

            flow_frac = sum(plot_focus$flow)

            for(from_flow in from_flows){
                # "to flow" related to focus
                plot_focus_from_flow = plot_dynamics[plot_dynamics$ent1 == from_flow,] %>% group_by(sbin1) %>% summarise(flow = sum(flow))

                if(sum(plot_focus_from_flow$flow)/flow_frac >= f_th){

                    # focus related to "to flow"
                    plot_focus = plot_dynamics[plot_dynamics$ent1 == from_flow,] %>% group_by(sbin2) %>% summarise(flow = sum(flow))

                    bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus, color)
                    bp = flow_arrow_plot(bp, data, tb, plot_dynamics[plot_dynamics$ent1 == from_flow,])
                    bp = bp + gg_theme() + 
                        ggtitle(sprintf('[%s]->%s \n time bin %s -> [%s] %s', 
                                from_flow, to_plot, as.character(as.numeric(tb)-1), tb, ifelse(sb == 'ALL', '', sprintf('\n %s', sb))))
                    p[[idx + 2]] = bp

                    # "to flow" related to focus
                    plot_focus_from_flow = plot_dynamics[plot_dynamics$ent1 == from_flow,] %>% group_by(sbin1) %>% summarise(flow = sum(flow))

                    if(input$mode == 'Types'){
                        cell_type_colors_tab = cell_type_colors()
                        color2 = cell_type_colors_tab[cell_type_colors_tab$cell_type == from_flow,]$color
                    }else if(input$mode == 'SMCs'){
                        metacell_types_tab = metacell_types()
                        color2 = metacell_types_tab[metacell_types_tab$metacell == from_flow,]$mc_col
                    }

                    bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus_from_flow, color2)
                    bp = flow_arrow_plot(bp, data, tb, plot_dynamics[plot_dynamics$ent1 == from_flow,])
                    bp = bp + gg_theme() +
                        ggtitle(sprintf('%s->[%s] \n time bin %s -> [%s] %s', 
                                    from_flow, to_plot, as.character(as.numeric(tb)-1), tb, ifelse(sb == 'ALL', '', sprintf('\n %s', sb)))) 
                    p[[idx + 1]] = bp

                    # general from flow
                    flow_plot = summarise_flow_spatial(data, from_flow, as.character(as.numeric(tb)-1), sb, metacell_types, metacell_names, from = F)
                    plot_focus_from_flow_tot = flow_plot$plot_focus[,c('sbin2', 'flow')]

                    bp = scatter_beatle_plot(input, data, tbin_time, tb, plot_focus_from_flow_tot, color2)
                    bp = bp + gg_theme() + 
                        ggtitle(sprintf('%s \n time bin %s %s', 
                                        from_flow, as.character(as.numeric(tb)-1), ifelse(sb == 'ALL', '', sprintf('\n %s', sb)))) 
                    p[[idx]] = bp

                    idx  = idx + 3
                }   
            }
        }
    
        g = gridExtra::arrangeGrob(grobs = lapply(p, ggplotGrob), ncol = 3,
                        top = sprintf('%s %s %s', to_plot, tb, ifelse(sb == 'ALL', '', sb)))

        return(g)
    }
    
}

scatter_beatle_plot = function(input, data, tbin_time, tb, to_plot_scatter, color, N = 10000, only_points = F){

    spat_model = round(data$tbin_time[[as.character(tb)]],1)
    sbins <- get_sbins(spat_model)

    colnames(to_plot_scatter) = c('sbin', 'f')
    to_plot_scatter = to_plot_scatter %>% complete(sbin = unique(data$ed$sbin2), fill = list(f = 0))

    n_plot = to_plot_scatter$f
    names(n_plot) = to_plot_scatter$sbin
    n_plot[is.na(n_plot)] = 0
    n_plot = round(n_plot*N)

    poly_list <- split(sbins, sbins$sbin)
    
    points_list = data.frame(x = double(), y = double())
    points_df <- Map(generate_points_in_poly, poly_list, n_plot)
    points_df = do.call(rbind, points_df)

    if(only_points){
        p = geom_point(data = points_df, aes(x = x, y = y), colour = color, alpha = 0.25)
    }else{
        p = plot_sbins(spat_model, fill = "white") + geom_point(data = points_df, aes(x = x, y = y), colour = color, alpha = 0.25)
    }

    return(p)
}

# n random points in a polygon
runif_polygon <- function(n, poly) {
    pts <- data.frame(x = runif(n * 2, min(poly$x), max(poly$x)), y = runif(n * 2, min(poly$y), max(poly$y)))
    pts <- pts[in_polygon(pts, poly), ]
    if (nrow(pts) < n) {
        return(bind_rows(pts, runif_polygon(n - nrow(pts), poly)))
    }
    pts[seq_len(n), ]
}

# Whether each of the points is inside a polygon: whether a ray from it crosses an odd number of edges
in_polygon <- function(points, poly) {
    inside <- rep(FALSE, nrow(points))
    prev <- nrow(poly)
    for (i in seq_len(nrow(poly))) {
        # (an edge between two points of the same height is never crossed)
        crosses <- (poly$y[i] > points$y) != (poly$y[prev] > points$y)
        inside <- xor(inside, crosses & points$x < (poly$x[prev] - poly$x[i]) * (points$y - poly$y[i]) / (poly$y[prev] - poly$y[i]) + poly$x[i])
        prev <- i
    }
    inside
}

generate_points_in_poly = function(df, n) {
    coords <- as.matrix(rbind(df[, c("x", "y")], df[1, c("x", "y")]))
    points = runif_polygon(n, as.data.frame(coords))
    return(points)            
}

flow_arrow_plot = function(p, data, tb, plot_dynamics, N = 10000){ 

        spat_model = round(data$tbin_time[[as.character(tb)]],1)

        sbin_centers = get_sbins(spat_model) %>% group_by(sbin) %>% summarise(x = (max(x)+min(x))/2, y = (max(y)+min(y))/2)
        sbin_centers[sbin_centers$sbin == 'L1',]$x = sbin_centers[sbin_centers$sbin == 'L2',]$x - 0.02
        sbin_centers[sbin_centers$sbin == 'L6',]$x = sbin_centers[sbin_centers$sbin == 'L5',]$x + 0.02
        sbin_centers[sbin_centers$sbin == 'M6',]$x = sbin_centers[sbin_centers$sbin == 'L3',]$x - 0.02
        sbin_centers[sbin_centers$sbin == 'M7',]$x = sbin_centers[sbin_centers$sbin == 'L4',]$x + 0.02
        sbin_centers[sbin_centers$sbin == 'X1_1',]$y = 0.07
        sbin_centers[sbin_centers$sbin == 'X1_4',]$y = 0.07
        
        flow_dir = plot_dynamics %>% group_by(sbin1, sbin2) %>% summarise(flow = sum(flow))
        flow_dir = flow_dir[!flow_dir$sbin1 == flow_dir$sbin2 & flow_dir$flow > 1e-4,]

        x_from = c()
        x_to = c()
        y_from = c()
        y_to = c()

        if(nrow(flow_dir) > 0){
            for(row in seq(1, nrow(flow_dir))){

                x_from = c(x_from, sbin_centers[sbin_centers$sbin == flow_dir[row,]$sbin1, ]$x)
                y_from = c(y_from, sbin_centers[sbin_centers$sbin == flow_dir[row,]$sbin1, ]$y)
                x_to = c(x_to, sbin_centers[sbin_centers$sbin == flow_dir[row,]$sbin2, ]$x)
                y_to = c(y_to, sbin_centers[sbin_centers$sbin == flow_dir[row,]$sbin2, ]$y)

                dx = ifelse(x_to > x_from, 1, -1)
                dy = ifelse(y_to > y_from, 1, -1)

                # x_from = x_from + 0.001*dx
                # x_to = x_to - 0.005*dx
                # y_from = y_from + 0.001*dy
                # y_to = y_to - 0.005*dy

            }       
            color_scales = round(flow_dir$flow*N)
            colors_range = colorRampPalette(c("white", "blue"))(max(color_scales))

            p = p + geom_segment(aes(x =x_from, y = y_from, xend = x_to, yend = y_to, colour = color_scales), 
            arrow = grid::arrow(length = unit(0.4, 'cm'), type = 'closed')) + theme(legend.position = "none")
            scale_colour_gradient(low = "white", high = "darkblue")
        }
        return(p)
}

display_selector_spat_type <- function(input, output, session, dataset, ns, metacell_names, metacell_colors, metacell_types, cell_type_colors) {
    output$display_select_type_smc_ui <- renderUI({
        req(dataset())
        req(input$mode)
        if(input$mode == "Types"){
            req(cell_type_colors())
            req(metacell_types())
            types_df <- cell_type_colors() %>% filter(cell_type %in% metacell_types()$cell_type)
            cell_types_hex <- col2hex(types_df$color)
            cell_types <- types_df$cell_type
            tagList(
                shinyWidgets::pickerInput(ns("display_select_type_smc"), "Cell Type",
                    choices = cell_types,
                    selected = link_value(session, "display_select_type_smc", cell_types, 'Epiblast'),
                    multiple = FALSE,
                    options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE),
                    choicesOpt = list(
                        style = paste0("color: ", cell_types_hex, ";")
                    )
                )
            )
        } else if (input$mode == "SMCs") {
            req(metacell_colors())
            req(metacell_names())
            cell_types_hex <- col2hex(metacell_colors())
            # add 'similar' annotation
            md <- get_mc_data(dataset(), "metadata")
            if (!is.null(md) && has_name(md, "similar")) {
                choices <- metacell_names()
                names(choices) <- ifelse(md$similar == "dissimilar", paste0(metacell_names(), " (dissimilar)"), metacell_names())
            } else {
                choices <- metacell_names()
            }
            shinyWidgets::pickerInput(ns("display_select_type_smc"), "Smc",
                choices = choices,
                selected = link_value(session, "display_select_type_smc", choices, 'M267.82'),
                multiple = FALSE,
                options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE),
                choicesOpt = list(
                    style = paste0("color: ", cell_types_hex, ";")
                )
            )
        }
    })}

    display_selector_tbin <- function(input, output, session, time_bins, ns) {
        output$display_select_tbin_ui <- renderUI({
            tagList(
                shinyWidgets::pickerInput(ns("display_select_tbin"), "time bin",
                    selected = link_value(session, "display_select_tbin", time_bins(), time_bins()[2]),
                    choices = time_bins(),
                    multiple = FALSE,
                    options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE),
                )
            )
    })}

    display_selector_sbin <- function(input, output, session, sbins, ns) {
        output$display_select_sbin_ui <- renderUI({
            tagList(
                shinyWidgets::pickerInput(ns("display_select_sbin"), "spatial bin",
                    selected = link_value(session, "display_select_sbin", c('ALL', sbins()), 'ALL'),
                    choices = c('ALL', sbins()),
                    multiple = TRUE,
                    options = shinyWidgets::pickerOptions(liveSearch = TRUE, liveSearchNormalize = TRUE, liveSearchStyle = "contains", dropupAuto = FALSE),
                )
            )
    })}