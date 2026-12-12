####### UI #######
ui_colour_picker <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::h1("Change discrete colour scheme"),
        shiny::splitLayout(
            cellWidths = c("20%", "80%"),
            if (system.file(package = "colourpicker") != "") {
                colourpicker::colourInput(
                    inputId = ns("colour_picker"),
                    label = "Pick a colour to get the hexcode",
                    value = "red",
                    allowTransparent = TRUE,
                    closeOnClick = TRUE
                )
            },
            shiny::tagList(
                shiny::h3("Qualpalr palette generator"),
                shiny::splitLayout(
                    cellWidths = c("120px", "170px", "220px", "220px", "220px"),
                    shiny::numericInput(
                        inputId = ns("n_colours"),
                        label = "Number of colours",
                        value = 10,
                        min = 1,
                        max = 99,
                        width = "100px",
                    ),
                    shiny::selectInput(
                        inputId = ns("preset"),
                        label = "Preset",
                        choices = c("pretty", "pretty_dark", "pastels", "pastels_dark"),
                        width = "150px"
                    ),
                    shiny::sliderInput(
                        inputId = ns("hue"),
                        label = "Hue",
                        min = -360, max = 360,
                        value = c(0, 360),
                        width = "200px"
                    ),
                    shiny::sliderInput(
                        inputId = ns("saturation"),
                        label = "Saturation",
                        min = 0, max = 1,
                        value = c(0.1, 0.3),
                        width = "200px"
                    ),
                    shiny::sliderInput(
                        inputId = ns("lightness"),
                        label = "Lightness",
                        min = 0, max = 1,
                        value = c(0.3, 0.6),
                        width = "200px"
                    )
                ),
                shiny::splitLayout(
                    cellWidths = c("15%", "85%"),
                        shiny::actionButton(
                            inputId = ns("generate_palette"),
                            label = "Generate palette",
                            style = "font-size:20px;",
                            class = "btn-success"
                        ),
                        shiny::verbatimTextOutput(ns("palette_output"))
                )
            )
        ),
        shiny::h3("Update colour palette for a given number of groups"),
        shiny::p("If you select the recursive update, the palette with lower number of clusters will be updated as well using the ordering provided."),
        shiny::splitLayout(
            shinyWidgets::prettySwitch(
                inputId = ns("recursive_update"),
                label = "Recursive update",
                status = "success"
            ),
            shiny::textAreaInput(
                inputId = ns("colours_input"),
                label = "Enter hexcodes of colours, separated by commas",
                value = "",
                width = "100%"
            )
        ),
        shiny::plotOutput(ns("palette_plot"), height = "auto"),
        shiny::actionButton(
            inputId = ns("update_colours"),
            label = "Update colours for ngroups",
            style = "font-size:20px;",
            class = "btn-danger",
            width = "270px"
        ),
        shiny::tagList(
            shiny::h3("Save the current colour configurations"),
            shiny::downloadButton(ns("download_colours"), "Download current colours (JSON format)"),
            shiny::h3("Update colour configuration from an uploaded file"),
            shiny::p("The files should follow the JSON format, where the keys are the number of groups and the values are the hexcodes of the colours."),
            shiny::fileInput(ns("upload_colours"), "Upload a file with colour configurations (JSON format)", accept = ".json")
        )
    )

}

ui_sandbox_config_choice <- function(id, draw_line) {
    ns <- shiny::NS(id)
    style <- ifelse(draw_line, "border-right:5px solid", "")

    shinyWidgets::panel(
        style = style,
        shinyWidgets::dropMenu(shinyWidgets::circleButton(ns("Info_Sandoboxs"), status = "success", icon = shiny::icon("info"), size = "sm"),
            shiny::h3(shiny::strong("Compare any two configurations")),
            shiny::div(
                style = "white-space: pre-wrap; /* css-3 */
                                                                      white-space: -moz-pre-wrap; /* Mozilla, since 1999 */
                                                                      white-space: -pre-wrap; /* Opera 4-6 */
                                                                      white-space: -o-pre-wrap; /* Opera 7 */
                                                                      word-wrap: break-word; /* Internet Explorer 5.5+ */",
                shiny::h5("In this section you can compare any configuration to another. Here, you can also colour each configuration by the ECC, clusters, as well as any other metadata features that you have previously specified. You should choose the number of clusters that makes the most sense to you. Please note that this tab should not be used to select a final configuration. We encourage you to go throught the inital tabs to find the most suitable configuration for your study.")
            ),
            shiny::h5("For more information please go to:"),
            shiny::tagList("", shiny::a("https://github.com/Core-Bioinformatics/ClustAssess", href = "https://github.com/Core-Bioinformatics/ClustAssess", target = "_blank")),
            placement = "right",
            arrow = F,
            maxWidth = "700px"
        ),
        shiny::div(style = "width:90%;", shiny::verticalLayout(
            shiny::h1("Select a configuration"),
            shiny::splitLayout(
                cellWidths = c("50%", "50%"),
                shiny::verticalLayout(
                    shiny::uiOutput(ns("sandbox_sel_fset_render")),
                    shiny::uiOutput(ns("sandbox_sel_steps_render"))
                ),
                shiny::verticalLayout(
                    shiny::uiOutput(ns("sandbox_clustering_method_render")),
                    shinyWidgets::pickerInput(
                        inputId = ns("sandbox_select_n_clusters"),
                        label = "Select a number of clusters",
                        choices = NULL,
                        inline = FALSE,
                        options = list(
                            `actions-box` = TRUE,
                            title = "Select/deselect clusters",
                            size = 10,
                            width = "50%",
                            `selected-text-format` = "count > 3"
                        ),
                        multiple = TRUE
                    )
                )
            )
        )),
        shiny::actionButton(ns("fix_config"),
            "Fix Configuration",
            style = "font-size:20px;",
            class = "btn-danger"
        )
    )
}

ui_sandbox_metadata_panel <- function(id, draw_line) {
    ns <- shiny::NS(id)
    style <- ifelse(draw_line, "border-right:5px solid", "")

    shinyWidgets::panel(
        style = style,
        shiny::selectizeInput(
            inputId = ns("metadata"),
            label = "Metadata",
            choices = NULL
        ),
        shiny::verticalLayout(
            shiny::splitLayout(
                cellWidths = c("40px", "40px"),
                gear_umaps(ns, "metadata"),
                gear_download(ns, "metadata", "metadata")
            ),
            shinyWidgets::pickerInput(
                inputId = ns("select_groups"),
                choices = NULL,
                inline = FALSE,
                options = list(
                    `actions-box` = TRUE,
                    title = "Select/deselect groups",
                    size = 10,
                    width = "90%",
                    `selected-text-format` = "count > 3"
                ),
                multiple = TRUE
            )
        ),
        shiny::plotOutput(ns("umap_metadata"), height = "auto")
    )
}

ui_sandbox_gene_panel <- function(id, draw_line) {
    ns <- shiny::NS(id)
    style <- ifelse(draw_line, "border-right:5px solid", "")

    shinyWidgets::panel(
        style = style,
        shiny::verticalLayout(
            shiny::selectizeInput(
                inputId = ns("gene_expr"),
                choices = NULL,
                label = "Gene name(s)",
                width = "95%",
                multiple = TRUE
            ),
            shiny::sliderInput(
                inputId = ns("expr_threshold"),
                label = "Gene expression threshold",
                min = 0, max = 10, value = 0,
                width = "95%"
            )
        ),
        shiny::splitLayout(
            cellWidths = c("40px", "40px"),
            gear_umaps(ns, "gene"),
            gear_download(ns, "gene", "gene"),
        ),
        shiny::plotOutput(ns("umap_gene"), height = "auto")
    )
}

ui_sandbox_jsi_panel <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::h1("Jaccard Simmilarity Index (JSI)/Cells per cluster"),
        shinyWidgets::dropMenu(shinyWidgets::circleButton(ns("Info"), status = "success", icon = shiny::icon("info"), size = "sm"),
            shiny::h3(shiny::strong("Jaccard Simmilarity Index (JSI) between clusters")),
            shiny::br(),
            shiny::h5("This plot aims to showcase the behaviour of the individual clusters on the different partitions. JSI is calculated for the cell barcodes for every cluster, in both configurations, in a pair-wise manner."),
            shiny::h1("\n"),
            shiny::h5("For more information please go to:"),
            shiny::tagList("", shiny::a("https://github.com/Core-Bioinformatics/ClustAssess", href = "https://github.com/Core-Bioinformatics/ClustAssess", target = "_blank")),
            placement = "right",
            arrow = FALSE,
            maxWidth = "700px"
        ),
        shinyWidgets::dropdownButton(
            label = "",
            icon = shiny::icon("download"),
            status = "success",
            size = "sm",
            shiny::em("Note: Use one of the following extensions: PDF, PNG, SVG."),
            shiny::textInput(ns("filename_heatmap"), "File name:", width = "80%"),
            shiny::numericInput(ns("width_heatmap"), "Width (in):", 7, 3, 100, 0.1),
            shiny::numericInput(ns("height_heatmap"), "Height (in):", 7, 3, 100, 0.1),
            shiny::selectInput(ns("heatmap_filetype"), "Filetype", choices = c("PDF", "PNG", "SVG"), selected = "PDF", width = "100%"),
            shiny::downloadButton(ns("download_heatmap"), label = "Download Plot")
        ),
        shinyWidgets::dropdownButton(
            label = "",
            icon = shiny::icon("cog"),
            status = "success",
            size = "sm",
            shiny::radioButtons(ns("heatmap_type"), "Calculate similarity", choices = c("JSI", "Cells per cluster"), width = "100%")
        ),
        shiny::selectizeInput(
            inputId = ns("jsi_k_1"),
            label = "Select the number of clusters (k) for the first comparison",
            choices = NULL
        ),
        shiny::selectizeInput(
            inputId = ns("jsi_k_2"),
            label = "Select the number of clusters (k) for the second comparison",
            choices = NULL
        ),
        shiny::plotOutput(ns("barcode_heatmap"), height = "auto")
    )
}

#' UI - Sandbox module
#'
#' @description Creates the UI interface for the sandbox module inside
#' the ClustAssess Shiny application.
#'
#' @param id The id of the module, used to identify the UI elements.
#'
#' @note This function should not be called directly, but in the context of the
#' app that is created using the `write_shiny_app` function.
#'
#' @export
ui_sandbox <- function(id) {
    require_optional_packages(c("shiny", "shinyWidgets", "shinyjs"), "ui_sandbox()")
    ns <- shiny::NS(id)
    shiny::tabPanel(
        "Sandbox",
        ui_colour_picker(ns("colour_picker")),
        shiny::fluidRow(
            shiny::h1("Compare your current configuration", style = "margin-bottom:10px ")
        ),
        shiny::splitLayout(
            cellWidths = c("48%", "48%"),
            ui_sandbox_config_choice(ns("config_choice_left"), TRUE),
            ui_sandbox_config_choice(ns("config_choice_right"), FALSE)
        ),
        shiny::splitLayout(
            cellWidths = c("48%", "48%"),
            ui_sandbox_metadata_panel(ns("sbx_metadata_panel_left"), TRUE),
            ui_sandbox_metadata_panel(ns("sbx_metadata_panel_right"), FALSE)
        ),
        shiny::splitLayout(
            cellWidths = c("48%", "48%"),
            ui_sandbox_gene_panel(ns("sbx_gene_panel_left"), TRUE),
            ui_sandbox_gene_panel(ns("sbx_gene_panel_right"), FALSE)
        ),
        ui_sandbox_jsi_panel(ns("sbx_jsi")),
        style = "margin-left: 25px;margin-top:130px; margin-bottom:70px;"
    )
}
####### SERVER #######
server_colour_picker <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            shiny::observe({
                chosen_preset <- input$preset

                if (chosen_preset == "pretty") {
                    shiny::updateSliderInput(session, "hue", value = c(0, 360))
                    shiny::updateSliderInput(session, "saturation", value = c(0.1, 0.5))
                    shiny::updateSliderInput(session, "lightness", value = c(0.5, 0.85))
                    return()
                }

                if (chosen_preset == "pretty_dark") {
                    shiny::updateSliderInput(session, "hue", value = c(0, 360))
                    shiny::updateSliderInput(session, "saturation", value = c(0.1, 0.5))
                    shiny::updateSliderInput(session, "lightness", value = c(0.2, 0.4))
                    return()
                }

                if (chosen_preset == "pastels") {
                    shiny::updateSliderInput(session, "hue", value = c(0, 360))
                    shiny::updateSliderInput(session, "saturation", value = c(0.2, 0.4))
                    shiny::updateSliderInput(session, "lightness", value = c(0.8, 0.9))
                    return()
                }

                shiny::updateSliderInput(session, "hue", value = c(0, 360))
                shiny::updateSliderInput(session, "saturation", value = c(0.1, 0.3))
                shiny::updateSliderInput(session, "lightness", value = c(0.3, 0.6))
            }) %>% shiny::bindEvent(input$preset)

            shiny::observe({
                require_optional_packages("qualpalr", "Generating custom colour palettes")
                pallette <- qualpalr::qualpal(
                    n = input$n_colours,
                    colorspace = list(
                        h = input$hue,
                        s = input$saturation,
                        l = input$lightness
                    )
                )$hex

                output$palette_output <- shiny::renderPrint({
                    paste(pallette, collapse = ",")
                })
            }) %>% shiny::bindEvent(input$generate_palette)

            selected_palette <- shiny::reactive({
                input_hexcodes <- input$colours_input
                shiny::req(input_hexcodes, length(input_hexcodes) > 0)
                return(strsplit(input_hexcodes, ",")[[1]])
            })

            shiny::observe({
                plt_width <- env$dimension()[1]
                output$palette_plot <- shiny::renderPlot(
                    height = 400, 
                    width = plt_width,
                    expr = {
                        current_palette <- selected_palette()
                        shiny::req(current_palette, length(current_palette) > 0, cancelOutput = TRUE)
                        graphics::par(mar = c(0, 0, 0, 0))
                        graphics::barplot(
                            height = rep(1, length(current_palette)),
                            col = current_palette,
                            axes = FALSE,
                            space = 0,
                            border = NA
                        )
                    }
                )
            }) %>% shiny::bindEvent(selected_palette())

            shiny::observe({
                current_palette <- selected_palette()
                ngroups <- length(current_palette)
                do_recursive <- input$recursive_update
                discrete_colors <- env$discrete_colors

                discrete_colors[[as.character(ngroups)]] <- current_palette
                if (do_recursive && ngroups > 1) {
                    for (i in seq_len(ngroups - 1)) {
                        discrete_colors[[as.character(i)]] <- current_palette[seq_len(i)]
                    }
                }
                add_env_variable("discrete_colors", discrete_colors, session)
            }) %>% shiny::bindEvent(input$update_colours)

            output$download_colours <- shiny::downloadHandler(
                filename = function() {
                    "clustassess_app_discrete_colours.json"
                },
                content = function(file) {
                    require_optional_packages("jsonlite", "Exporting colour palettes")
                    jsonlite::write_json(env$discrete_colors, file, pretty = TRUE)
                }
            )

            shiny::observe({
                shiny::req(input$upload_colours)
                shiny::req(input$upload_colours$datapath)
                require_optional_packages("jsonlite", "Importing colour palettes")

                discrete_colors <- env$discrete_colors
                new_discrete_colors <- jsonlite::read_json(input$upload_colours$datapath)
                for (discrete_col in names(new_discrete_colors)) {
                    new_discrete_colors[[discrete_col]] <- as.character(new_discrete_colors[[discrete_col]])
                }

                for (discrete_col in names(new_discrete_colors)) {
                    discrete_colors[[discrete_col]] <- new_discrete_colors[[discrete_col]]
                }
                add_env_variable("discrete_colors", discrete_colors, session)
            }) %>% shiny::bindEvent(input$upload_colours)
        }
    )
}

get_sandbox_side_state <- function(env, side) {
    rv_name <- paste0("sandbox_confirmed_", side, "_rv")
    if (is.function(env[[rv_name]])) {
        val <- env[[rv_name]]()
        if (!is.null(val)) {
            return(val)
        }
    }
    env[[paste0("stab_obj_", side)]]
}

make_sandbox_jsi_choices <- function(k_vals, discrete_cols) {
    k_vals <- as.character(k_vals)
    cluster_choices <- stats::setNames(paste0("cluster::", k_vals), paste0("k = ", k_vals))
    meta_choices <- if (length(discrete_cols) > 0L) {
        stats::setNames(paste0("meta::", discrete_cols), discrete_cols)
    } else {
        character(0)
    }
    c(cluster_choices, meta_choices)
}

resolve_sandbox_jsi_vec <- function(choice, side_state, metadata_df) {
    choice_chr <- as.character(choice)
    if (length(choice_chr) != 1L || is.na(choice_chr) || !nzchar(choice_chr)) {
        shiny::req(FALSE)
    }
    if (startsWith(choice_chr, "cluster::")) {
        k_key <- sub("^cluster::", "", choice_chr)
        shiny::req(!is.null(side_state), !is.null(side_state$mbs), k_key %in% names(side_state$mbs))
        return(as.vector(side_state$mbs[[k_key]]))
    }
    if (startsWith(choice_chr, "meta::")) {
        m_key <- sub("^meta::", "", choice_chr)
        shiny::req(!is.null(metadata_df), m_key %in% colnames(metadata_df))
        return(metadata_df[[m_key]])
    }
    if (!is.null(side_state) && !is.null(side_state$mbs) && choice_chr %in% names(side_state$mbs)) {
        return(as.vector(side_state$mbs[[choice_chr]]))
    }
    if (!is.null(metadata_df) && choice_chr %in% colnames(metadata_df)) {
        return(metadata_df[[choice_chr]])
    }
    shiny::req(FALSE)
}

read_sandbox_cluster_colors <- function(k, env) {
    k_int <- as.integer(k)
    cols <- tryCatch(
        rhdf5::h5read("stability.h5", paste0("colors/", k_int)),
        error = function(e) NULL
    )
    if (is.null(cols) || length(cols) < k_int) {
        cols <- get_discrete_colours(k_int, env)
    }
    cols
}

server_sandbox_config_choice <- function(id, side) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            side_opt_key <- paste0("clustering_options_", side)
            side_clustering_options <- shiny::reactiveVal(NULL)

            output$sandbox_sel_fset_render <- shiny::renderUI({
                ns <- session$ns
                shiny::selectInput(
                    inputId = ns("sandbox_sel_fset"),
                    label = "Select feature - set:",
                    choices = names(env$fsets$fsets),
                    selected = names(env$fsets$fsets)[1],
                    multiple = FALSE
                )
            })


            output$sandbox_sel_steps_render <- shiny::renderUI({
                ns <- session$ns
                shiny::req(input$sandbox_sel_fset)
                shiny::selectInput(
                    inputId = ns("sandbox_sel_steps"),
                    label = "Select feature - size:",
                    choices = env$fsets$fsets[input$sandbox_sel_fset][[1]],
                    selected = env$fsets$fsets[input$sandbox_sel_fset][[1]][1],
                    multiple = FALSE
                )
            })

            shiny::observeEvent(list(input$sandbox_sel_fset, input$sandbox_sel_steps), {
                shiny::req(input$sandbox_sel_fset)
                shiny::req(input$sandbox_sel_steps)
                valid_steps <- as.character(env$fsets$fsets[[input$sandbox_sel_fset]])
                shiny::req(as.character(input$sandbox_sel_steps) %in% valid_steps)
                opts <- list(
                    clustering_options = rhdf5::h5read("stability.h5", paste(input$sandbox_sel_fset, input$sandbox_sel_steps, "clustering_stability/split_by_k/structure_list", sep = "/"))
                )
                side_clustering_options(opts)
                add_env_variable(side_opt_key, opts, session)
                add_env_variable("clustering_options", opts, session)
            })

            output$sandbox_clustering_method_render <- shiny::renderUI({
                shiny::req(input$sandbox_sel_fset)
                shiny::req(input$sandbox_sel_steps)
                opts <- side_clustering_options()
                shiny::req(opts)
                ns <- session$ns
                shiny::radioButtons(
                    inputId = ns("sandbox_clustering_method"),
                    label = "Select clustering Method:",
                    choices = names(opts$clustering_options),
                    selected = names(opts$clustering_options)[1],
                    width = "50%"
                )
            })

            toListen <- shiny::reactive(
                list(
                    input$sandbox_sel_fset,
                    input$sandbox_sel_steps,
                    input$sandbox_clustering_method,
                    side_clustering_options()
                )
            )

            shiny::observeEvent(toListen(), {
                shiny::req(input$sandbox_clustering_method)
                opts <- side_clustering_options()
                shiny::req(opts)
                k_values <- opts$clustering_options[input$sandbox_clustering_method][[1]]
                shiny::req(length(k_values) > 0L)
                shinyWidgets::updatePickerInput(
                    session = session,
                    inputId = "sandbox_select_n_clusters",
                    choices = k_values,
                    selected = k_values[1]
                )
            })
            confirm_version <- shiny::reactiveVal(0L)
            user_choice <- shiny::eventReactive(input$fix_config, {
                shiny::req(input$fix_config)
                shiny::req(input$sandbox_sel_fset)
                shiny::req(input$sandbox_sel_steps)
                shiny::req(input$sandbox_select_n_clusters)
                shiny::req(input$sandbox_clustering_method)
                opts <- side_clustering_options()
                shiny::req(opts, input$sandbox_clustering_method %in% names(opts$clustering_options))
                valid_k <- as.character(opts$clustering_options[[input$sandbox_clustering_method]])
                chosen_k <- intersect(as.character(input$sandbox_select_n_clusters), valid_k)
                shiny::req(length(chosen_k) > 0L)
                list(
                    fset = input$sandbox_sel_fset,
                    fsize = input$sandbox_sel_steps,
                    k_vals = chosen_k,
                    c_method = input$sandbox_clustering_method,
                    side = side
                )
            })
            shiny::observeEvent(input$fix_config, {
                uc <- user_choice()
                shiny::req(uc)
                ver <- confirm_version() + 1L
                confirm_version(ver)
                ecc_keys <- paste(sprintf("%06d", as.integer(uc$k_vals)), uc$c_method, sep = ";")
                confirmed_obj <- list(
                    fset = uc$fset,
                    fsize = uc$fsize,
                    k_vals = uc$k_vals,
                    c_method = uc$c_method,
                    side = uc$side,
                    version = ver,
                    mbs = rhdf5::h5read("stability.h5", paste(uc$fset, uc$fsize, "clustering_stability", "split_by_k", "mbs", uc$c_method, sep = "/"))[uc$k_vals],
                    ecc = rhdf5::h5read("stability.h5", paste(uc$fset, uc$fsize, "clustering_stability", "split_by_k", "ecc", sep = "/"))[ecc_keys],
                    ecc_order = rhdf5::h5read("stability.h5", paste(uc$fset, uc$fsize, "clustering_stability", "split_by_k", "ecc_order", sep = "/"))[ecc_keys],
                    umap = rhdf5::h5read("stability.h5", paste(uc$fset, uc$fsize, "umap", sep = "/"))
                )
                if (uc$side == "left") {
                    add_env_variable("stab_obj_left", confirmed_obj, session)
                    add_env_variable("selected_kvals_left", uc$k_vals, session)
                    if (is.function(env$sandbox_confirmed_left_rv)) {
                        env$sandbox_confirmed_left_rv(confirmed_obj)
                    }
                } else {
                    add_env_variable("stab_obj_right", confirmed_obj, session)
                    add_env_variable("selected_kvals_right", uc$k_vals, session)
                    if (is.function(env$sandbox_confirmed_right_rv)) {
                        env$sandbox_confirmed_right_rv(confirmed_obj)
                    }
                }
            })
        }
    )
}

server_sandbox_metadata_panel_left <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            plt_height <- shiny::reactive(
                floor(min(env$height_ratio * env$dimension()[2], env$dimension()[1] * 0.43))
            )
            shiny::observe({
                is_cluster <- stringr::str_detect(input$metadata, "stable_[0-9]+_clusters")
                is_ecc <- stringr::str_detect(input$metadata, "ecc_[0-9]+")

                if (is_cluster || is_ecc) {
                    if (is_cluster) {
                        k_value <- as.numeric(strsplit(input$metadata, "_")[[1]][2])
                        shinyjs::show(id = "select_groups")
                        shinyWidgets::updatePickerInput(
                            session,
                            inputId = "select_groups",
                            choices = seq_len(k_value),
                            selected = seq_len(k_value)
                        )
                    } else {
                        shinyjs::hide(id = "select_groups")
                    }

                    return()
                }

                mtd_names <- env$metadata_unique[[input$metadata]]
                if (is.null(mtd_names)) {
                    shinyjs::hide(id = "select_groups")
                } else {
                    shinyjs::show(id = "select_groups")
                    shinyWidgets::updatePickerInput(
                        session,
                        inputId = "select_groups",
                        choices = mtd_names,
                        selected = mtd_names
                    )
                }
            }) %>% shiny::bindEvent(input$metadata)

            metadata_legend_height <- shiny::reactive({
                unique_values <- env$metadata_unique[[input$metadata]]
                with_plot_device(
                    grDevices::pdf,
                    NULL,
                    width = plt_height(),
                    height = plt_height(),
                    {
                        if (is.null(unique_values)) {
                            graphics::par(mai = c(0.1, 0, 0.1, 0))
                            text_height <- graphics::strheight("TE\nXT\n", units = "inches", cex = input$metadata_text_size)
                            text_height * ppi * 1.25
                        } else {
                            graphics::par(mar = c(0, 0, 0, 0))
                            predicted_width <- graphics::strwidth(c(" ", unique_values), units = "inches", cex = input$metadata_text_size) * ppi
                            space_width <- predicted_width[1]
                            predicted_width <- predicted_width[2:length(predicted_width)]

                            number_columns <- min(
                                max(
                                    plt_height() %/% (5 * space_width + max(predicted_width)),
                                    1
                                ),
                                length(unique_values)
                            )
                            number_rows <- ceiling(length(unique_values) / number_columns)

                            text_height <- graphics::strheight(
                                paste(
                                    rep("TEXT", number_rows + 1),
                                    collapse = "\n"
                                ),
                                units = "inches",
                                cex = input$metadata_text_size
                            )

                            text_height * ppi * 1.25
                        }
                    }
                )
            })

            plot_data <- shiny::reactive({
                shiny::req(input$metadata)
                side_state <- get_sandbox_side_state(env, "left")
                shiny::req(!is.null(side_state), !is.null(side_state$umap))

                is_cluster <- stringr::str_detect(input$metadata, "stable_[0-9]+_clusters")
                is_ecc <- stringr::str_detect(input$metadata, "ecc_[0-9]+")

                if (is_cluster || is_ecc) {
                    k <- strsplit(input$metadata, "_")[[1]][2]
                    if (is_ecc) {
                        cl_method <- strsplit(names(side_state$ecc)[1], ";")[[1]][2]
                        ecc_key <- paste(sprintf("%06d", as.integer(k)), cl_method, sep = ";")
                        shiny::req(ecc_key %in% names(side_state$ecc))
                        unique_values <- NULL
                        color_values <- NULL
                        color_info <- side_state$ecc[[ecc_key]][side_state$ecc_order[[ecc_key]]]
                    } else {
                        shiny::req(k %in% names(side_state$mbs))
                        color_values <- read_sandbox_cluster_colors(k, env)
                        unique_values <- seq_len(as.integer(k))
                        color_info <- side_state$mbs[[k]]
                    }
                } else {
                    shiny::req(input$metadata %in% colnames(env$metadata))
                    unique_values <- env$metadata_unique[[input$metadata]]
                    color_values <- if (is.null(unique_values)) NULL else get_discrete_colours(length(unique_values), env)
                    color_info <- env$metadata[[input$metadata]]
                }

                list(
                    unique_values = unique_values,
                    color_values = color_values,
                    color_info = color_info,
                    embedding = side_state$umap
                )
            })

            output$umap_metadata <- shiny::renderPlot(
                height = function() {
                    plt_height() + metadata_legend_height()
                },
                width = function() {
                    plt_height()
                },
                {
                    pd <- plot_data()
                    shiny::req(pd)
                    color_plot2(
                        embedding = pd$embedding,
                        color_info = pd$color_info,
                        color_values = pd$color_values,
                        unique_values = pd$unique_values,
                        plt_height = plt_height(),
                        plt_width = plt_height(),
                        display_legend = TRUE,
                        predicted_height = (metadata_legend_height() - 1) / ppi,
                        pch = ifelse(input$metadata_pt_type == "Pixel", ".", 19),
                        pt_size = input$metadata_pt_size,
                        text_size = input$metadata_text_size,
                        axis_size = input$metadata_axis_size,
                        axis_titles_only = input$metadata_axis_titles_only,
                        labels = input$metadata_labels,
                        groups_highlight = input$select_groups
                    )
                }
            )

            output$download_metadata <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_metadata, ".", tolower(input$filetype_metadata))
                },
                content = function(file) {
                    pd <- plot_data()
                    shiny::req(pd, input$metadata, input$width_metadata, input$height_metadata)
                    with_plot_device(
                        filetypes[[input$filetype_metadata]],
                        file,
                        width = input$width_metadata,
                        height = input$height_metadata,
                        color_plot2(
                            embedding = pd$embedding,
                            color_info = pd$color_info,
                            color_values = pd$color_values,
                            unique_values = pd$unique_values,
                            plt_height = input$height_metadata * ppi,
                            plt_width = input$width_metadata * ppi,
                            pch = ifelse(input$metadata_pt_type == "Pixel", ".", 19),
                            pt_size = input$metadata_pt_size,
                            text_size = input$metadata_text_size,
                            axis_size = input$metadata_axis_size,
                            axis_titles_only = input$metadata_axis_titles_only,
                            legend_text_size = input$metadata_legend_size,
                            labels = input$metadata_labels,
                            groups_highlight = input$select_groups,
                            display_legend = TRUE
                        )
                    )
                }
            )
        }
    )
}
server_sandbox_metadata_panel_right <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            plt_height <- shiny::reactive(
                floor(min(env$height_ratio * env$dimension()[2], env$dimension()[1] * 0.43))
            )
            shiny::observe({
                is_cluster <- stringr::str_detect(input$metadata, "stable_[0-9]+_clusters")
                is_ecc <- stringr::str_detect(input$metadata, "ecc_[0-9]+")

                if (is_cluster || is_ecc) {
                    if (is_cluster) {
                        k_value <- as.numeric(strsplit(input$metadata, "_")[[1]][2])
                        shinyjs::show(id = "select_groups")
                        shinyWidgets::updatePickerInput(
                            session,
                            inputId = "select_groups",
                            choices = seq_len(k_value),
                            selected = seq_len(k_value)
                        )
                    } else {
                        shinyjs::hide(id = "select_groups")
                    }

                    return()
                }

                mtd_names <- env$metadata_unique[[input$metadata]]
                if (is.null(mtd_names)) {
                    shinyjs::hide(id = "select_groups")
                } else {
                    shinyjs::show(id = "select_groups")
                    shinyWidgets::updatePickerInput(
                        session,
                        inputId = "select_groups",
                        choices = mtd_names,
                        selected = mtd_names
                    )
                }
            }) %>% shiny::bindEvent(input$metadata)

            metadata_legend_height <- shiny::reactive({
                unique_values <- env$metadata_unique[[input$metadata]]
                with_plot_device(
                    grDevices::pdf,
                    NULL,
                    width = plt_height(),
                    height = plt_height(),
                    {
                        if (is.null(unique_values)) {
                            graphics::par(mai = c(0.1, 0, 0.1, 0))
                            text_height <- graphics::strheight("TE\nXT\n", units = "inches", cex = input$metadata_text_size)
                            text_height * ppi * 1.25
                        } else {
                            graphics::par(mar = c(0, 0, 0, 0))
                            predicted_width <- graphics::strwidth(c(" ", unique_values), units = "inches", cex = input$metadata_text_size) * ppi
                            space_width <- predicted_width[1]
                            predicted_width <- predicted_width[2:length(predicted_width)]

                            number_columns <- min(
                                max(
                                    plt_height() %/% (5 * space_width + max(predicted_width)),
                                    1
                                ),
                                length(unique_values)
                            )
                            number_rows <- ceiling(length(unique_values) / number_columns)

                            text_height <- graphics::strheight(
                                paste(
                                    rep("TEXT", number_rows + 1),
                                    collapse = "\n"
                                ),
                                units = "inches",
                                cex = input$metadata_text_size
                            )

                            text_height * ppi * 1.25
                        }
                    }
                )
            })

            plot_data <- shiny::reactive({
                shiny::req(input$metadata)
                side_state <- get_sandbox_side_state(env, "right")
                shiny::req(!is.null(side_state), !is.null(side_state$umap))

                is_cluster <- stringr::str_detect(input$metadata, "stable_[0-9]+_clusters")
                is_ecc <- stringr::str_detect(input$metadata, "ecc_[0-9]+")

                if (is_cluster || is_ecc) {
                    k <- strsplit(input$metadata, "_")[[1]][2]
                    if (is_ecc) {
                        cl_method <- strsplit(names(side_state$ecc)[1], ";")[[1]][2]
                        ecc_key <- paste(sprintf("%06d", as.integer(k)), cl_method, sep = ";")
                        shiny::req(ecc_key %in% names(side_state$ecc))
                        unique_values <- NULL
                        color_values <- NULL
                        color_info <- side_state$ecc[[ecc_key]][side_state$ecc_order[[ecc_key]]]
                    } else {
                        shiny::req(k %in% names(side_state$mbs))
                        color_values <- read_sandbox_cluster_colors(k, env)
                        unique_values <- seq_len(as.integer(k))
                        color_info <- side_state$mbs[[k]]
                    }
                } else {
                    shiny::req(input$metadata %in% colnames(env$metadata))
                    unique_values <- env$metadata_unique[[input$metadata]]
                    color_values <- if (is.null(unique_values)) NULL else get_discrete_colours(length(unique_values), env)
                    color_info <- env$metadata[[input$metadata]]
                }

                list(
                    unique_values = unique_values,
                    color_values = color_values,
                    color_info = color_info,
                    embedding = side_state$umap
                )
            })

            output$umap_metadata <- shiny::renderPlot(
                height = function() {
                    plt_height() + metadata_legend_height()
                },
                width = function() {
                    plt_height()
                },
                {
                    pd <- plot_data()
                    shiny::req(pd)
                    color_plot2(
                        embedding = pd$embedding,
                        color_info = pd$color_info,
                        color_values = pd$color_values,
                        unique_values = pd$unique_values,
                        plt_height = plt_height(),
                        plt_width = plt_height(),
                        display_legend = TRUE,
                        predicted_height = (metadata_legend_height() - 1) / ppi,
                        pch = ifelse(input$metadata_pt_type == "Pixel", ".", 19),
                        pt_size = input$metadata_pt_size,
                        text_size = input$metadata_text_size,
                        axis_size = input$metadata_axis_size,
                        axis_titles_only = input$metadata_axis_titles_only,
                        labels = input$metadata_labels,
                        groups_highlight = input$select_groups
                    )
                }
            )

            output$download_metadata <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_metadata, ".", tolower(input$filetype_metadata))
                },
                content = function(file) {
                    pd <- plot_data()
                    shiny::req(pd, input$metadata, input$width_metadata, input$height_metadata)
                    with_plot_device(
                        filetypes[[input$filetype_metadata]],
                        file,
                        width = input$width_metadata,
                        height = input$height_metadata,
                        color_plot2(
                            embedding = pd$embedding,
                            color_info = pd$color_info,
                            color_values = pd$color_values,
                            unique_values = pd$unique_values,
                            plt_height = input$height_metadata * ppi,
                            plt_width = input$width_metadata * ppi,
                            pch = ifelse(input$metadata_pt_type == "Pixel", ".", 19),
                            pt_size = input$metadata_pt_size,
                            text_size = input$metadata_text_size,
                            axis_size = input$metadata_axis_size,
                            axis_titles_only = input$metadata_axis_titles_only,
                            legend_text_size = input$metadata_legend_size,
                            labels = input$metadata_labels,
                            groups_highlight = input$select_groups,
                            display_legend = TRUE
                        )
                    )
                }
            )
        }
    )
}

server_sandbox_gene_panel_left <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            expr_matrix <- shiny::reactive({
                if ("genes" %in% names(env)) {
                    index_gene <- env$genes[input$gene_expr]
                    index_gene <- index_gene[!is.na(index_gene)] # not necesarry most probably

                    return(rhdf5::h5read("expression.h5", "expression_matrix", index = list(index_gene, NULL)))
                }

                # for backward-compatibility purposes
                index_interest <- env$genes_of_interest[input$gene_expr]
                index_interest <- index_interest[!is.na(index_interest)]

                index_others <- env$genes_others[input$gene_expr]
                index_others <- index_others[!is.na(index_others)]

                rbind(
                    rhdf5::h5read("expression.h5", "matrix_of_interest", index = list(index_interest, NULL)),
                    rhdf5::h5read("expression.h5", "matrix_others", index = list(index_others, NULL))
                )
            }) %>% shiny::bindEvent(input$gene_expr)

            max_level_expr <- shiny::reactive(max(expr_matrix()))

            shiny::observe({
                shiny::updateSliderInput(session,
                    inputId = "expr_threshold",
                    max = round(max_level_expr(), 3),
                    step = round(max_level_expr() / 10, 3)
                )
            }) %>% shiny::bindEvent(input$gene_expr)

            plt_height <- shiny::reactive(
                floor(min(env$height_ratio * env$dimension()[2], env$dimension()[1] * 0.43))
            )

            gene_legend_height <- shiny::reactive({
                with_plot_device(
                    grDevices::pdf,
                    NULL,
                    width = plt_height(),
                    height = plt_height(),
                    {
                        graphics::par(mai = c(0.1, 0, 0.1, 0))
                        text_height <- graphics::strheight("TE\nXT\n", units = "inches", cex = input$gene_text_size)
                        (0.2 + text_height) * ppi
                    }
                )
            })

            output$umap_gene <- shiny::renderPlot(
                height = function() {
                    plt_height() + gene_legend_height()
                },
                width = function() {
                    plt_height()
                },
                {
                    side_state <- get_sandbox_side_state(env, "left")
                    shiny::req(side_state, side_state$umap, input$expr_threshold, input$gene_expr, expr_matrix())

                    unique_values <- NULL
                    used_matrix <- expr_matrix()
                    color_values <- function(n) {
                        grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                    }
                    if (length(input$gene_expr) > 1) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- matrixStats::colSums2(used_matrix >= input$expr_threshold) == length(input$gene_expr)
                    } else if (input$expr_threshold > 0) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- used_matrix >= input$expr_threshold
                    }

                    color_plot2(
                        embedding = side_state$umap,
                        color_info = used_matrix,
                        plt_height = plt_height(),
                        plt_width = plt_height(),
                        predicted_height = (gene_legend_height() - 1) / ppi,
                        display_legend = TRUE,
                        unique_values = unique_values,
                        color_values = color_values,
                        pch = ifelse(input$gene_pt_type == "Pixel", ".", 19),
                        pt_size = input$gene_pt_size,
                        text_size = input$gene_text_size,
                        axis_titles_only = input$gene_axis_titles_only
                    )
                }
            )

            output$download_gene <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_gene, ".", tolower(input$filetype_gene))
                },
                content = function(file) {
                    side_state <- get_sandbox_side_state(env, "left")
                    shiny::req(side_state, side_state$umap, input$expr_threshold, input$gene_expr, input$width_gene, input$height_gene, expr_matrix())
                    unique_values <- NULL
                    used_matrix <- expr_matrix()
                    color_values <- function(n) {
                        grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                    }
                    if (length(input$gene_expr) > 1) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- matrixStats::colSums2(used_matrix >= input$expr_threshold) == length(input$gene_expr)
                    } else if (input$expr_threshold > 0) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- used_matrix >= input$expr_threshold
                    }

                    with_plot_device(
                        filetypes[[input$filetype_gene]],
                        file,
                        width = input$width_gene,
                        height = input$height_gene,
                        color_plot2(
                            embedding = side_state$umap,
                            color_info = used_matrix,
                            plt_height = input$height_gene * ppi, #- gene_legend_height(),
                            plt_width = input$width_gene * ppi,
                            predicted_height = (gene_legend_height() - 1) / ppi,
                            unique_values = unique_values,
                            color_values = color_values,
                            pch = ifelse(input$gene_pt_type == "Pixel", ".", 19),
                            pt_size = input$gene_pt_size,
                            text_size = input$gene_text_size,
                            legend_text_size = input$gene_legend_size,
                            axis_size = input$gene_axis_size,
                            axis_titles_only = input$gene_axis_titles_only,
                            display_legend = TRUE
                        )
                    )
                }
            )
        }
    )
}
server_sandbox_gene_panel_right <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            expr_matrix <- shiny::reactive({
                if ("genes" %in% names(env)) {
                    index_gene <- env$genes[input$gene_expr]
                    index_gene <- index_gene[!is.na(index_gene)] # not necesarry most probably

                    return(rhdf5::h5read("expression.h5", "expression_matrix", index = list(index_gene, NULL)))
                }

                # for backward-compatibility purposes
                index_interest <- env$genes_of_interest[input$gene_expr]
                index_interest <- index_interest[!is.na(index_interest)]

                index_others <- env$genes_others[input$gene_expr]
                index_others <- index_others[!is.na(index_others)]

                rbind(
                    rhdf5::h5read("expression.h5", "matrix_of_interest", index = list(index_interest, NULL)),
                    rhdf5::h5read("expression.h5", "matrix_others", index = list(index_others, NULL))
                )
            }) %>% shiny::bindEvent(input$gene_expr)

            max_level_expr <- shiny::reactive(max(expr_matrix()))

            shiny::observe({
                shiny::updateSliderInput(session,
                    inputId = "expr_threshold",
                    max = round(max_level_expr(), 3),
                    step = round(max_level_expr() / 10, 3)
                )
            }) %>% shiny::bindEvent(input$gene_expr)

            plt_height <- shiny::reactive(
                floor(min(env$height_ratio * env$dimension()[2], env$dimension()[1] * 0.43))
            )

            gene_legend_height <- shiny::reactive({
                with_plot_device(
                    grDevices::pdf,
                    NULL,
                    width = plt_height(),
                    height = plt_height(),
                    {
                        graphics::par(mai = c(0.1, 0, 0.1, 0))
                        text_height <- graphics::strheight("TE\nXT\n", units = "inches", cex = input$gene_text_size)
                        (0.2 + text_height) * ppi
                    }
                )
            })

            output$umap_gene <- shiny::renderPlot(
                height = function() {
                    plt_height() + gene_legend_height()
                },
                width = function() {
                    plt_height()
                },
                {
                    side_state <- get_sandbox_side_state(env, "right")
                    shiny::req(side_state, side_state$umap, input$expr_threshold, input$gene_expr, expr_matrix())

                    unique_values <- NULL
                    used_matrix <- expr_matrix()
                    color_values <- function(n) {
                        grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                    }
                    if (length(input$gene_expr) > 1) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- matrixStats::colSums2(used_matrix >= input$expr_threshold) == length(input$gene_expr)
                    } else if (input$expr_threshold > 0) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- used_matrix >= input$expr_threshold
                    }

                    color_plot2(
                        embedding = side_state$umap,
                        color_info = used_matrix,
                        plt_height = plt_height(),
                        plt_width = plt_height(),
                        predicted_height = (gene_legend_height() - 1) / ppi,
                        display_legend = TRUE,
                        unique_values = unique_values,
                        color_values = color_values,
                        pch = ifelse(input$gene_pt_type == "Pixel", ".", 19),
                        pt_size = input$gene_pt_size,
                        text_size = input$gene_text_size,
                        axis_titles_only = input$gene_axis_titles_only
                    )
                }
            )

            output$download_gene <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_gene, ".", tolower(input$filetype_gene))
                },
                content = function(file) {
                    side_state <- get_sandbox_side_state(env, "right")
                    shiny::req(side_state, side_state$umap, input$expr_threshold, input$gene_expr, input$width_gene, input$height_gene, expr_matrix())
                    unique_values <- NULL
                    used_matrix <- expr_matrix()
                    color_values <- function(n) {
                        grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                    }
                    if (length(input$gene_expr) > 1) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- matrixStats::colSums2(used_matrix >= input$expr_threshold) == length(input$gene_expr)
                    } else if (input$expr_threshold > 0) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                        used_matrix <- used_matrix >= input$expr_threshold
                    }

                    with_plot_device(
                        filetypes[[input$filetype_gene]],
                        file,
                        width = input$width_gene,
                        height = input$height_gene,
                        color_plot2(
                            embedding = side_state$umap,
                            color_info = used_matrix,
                            plt_height = input$height_gene * ppi, #- gene_legend_height(),
                            plt_width = input$width_gene * ppi,
                            predicted_height = (gene_legend_height() - 1) / ppi,
                            unique_values = unique_values,
                            color_values = color_values,
                            pch = ifelse(input$gene_pt_type == "Pixel", ".", 19),
                            pt_size = input$gene_pt_size,
                            text_size = input$gene_text_size,
                            legend_text_size = input$gene_legend_size,
                            axis_size = input$gene_axis_size,
                            axis_titles_only = input$gene_axis_titles_only,
                            display_legend = TRUE
                        )
                    )
                }
            )
        }
    )
}

server_sandbox_jsi <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            plt_width <- shiny::reactive(
                env$dimension()[1]
            )

            plt_height <- shiny::reactive(
                floor(env$height_ratio * env$dimension()[2])
            )

            barcode_heatmap <- shiny::reactive({
                shiny::req(input$jsi_k_1, input$jsi_k_2)
                left_state <- get_sandbox_side_state(env, "left")
                right_state <- get_sandbox_side_state(env, "right")
                vec_1 <- resolve_sandbox_jsi_vec(input$jsi_k_1, left_state, env$metadata)
                vec_2 <- resolve_sandbox_jsi_vec(input$jsi_k_2, right_state, env$metadata)

                levels_1 <- as.character(sort(unique(vec_1[!is.na(vec_1)])))
                levels_2 <- as.character(sort(unique(vec_2[!is.na(vec_2)])))
                shiny::req(length(levels_1) > 0L, length(levels_2) > 0L)
                f1 <- factor(as.character(vec_1), levels = levels_1)
                f2 <- factor(as.character(vec_2), levels = levels_2)
                shared <- unclass(table(f2, f1, useNA = "no"))
                dimnames(shared) <- list(levels_2, levels_1)

                if (input$heatmap_type == "JSI") {
                    n1 <- as.numeric(tabulate(f1, nbins = length(levels_1)))
                    n2 <- as.numeric(tabulate(f2, nbins = length(levels_2)))
                    denom <- outer(n2, n1, "+") - shared
                    mat <- ifelse(denom > 0, shared / denom, 0)
                    dimnames(mat) <- list(levels_2, levels_1)
                    label <- "JSI"
                } else {
                    mat <- shared
                    label <- "Shared cells"
                }
                df_mat <- melt_matrix(mat, preserve_dimnames = TRUE)

                ggplot2::ggplot(df_mat, ggplot2::aes(as.factor(.data$Var1), as.factor(.data$Var2))) +
                    ggplot2::geom_tile(ggplot2::aes(fill = .data$value)) +
                    ggplot2::geom_text(ggplot2::aes(label = round(.data$value, 2))) +
                    ggplot2::scale_fill_gradient2(
                        low = if (requireNamespace("scales", quietly = TRUE)) scales::muted("darkred") else "#832424",
                        mid = "white",
                        high = if (requireNamespace("scales", quietly = TRUE)) scales::muted("green") else "#248324",
                        midpoint = 0
                    ) +
                    ggplot2::theme(
                        panel.background = ggplot2::element_rect(fill = "white"),
                        axis.text.x = ggplot2::element_text(hjust = 1, vjust = 1, size = 10, face = "bold"),
                        axis.text.y = ggplot2::element_text(size = 10, face = "bold"),
                        axis.title = ggplot2::element_text(size = 14, face = "bold"),
                        axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 20, l = 30)),
                        axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 20, b = 30))
                    ) +
                    ggplot2::xlab("Clusters in Configuration 2") +
                    ggplot2::ylab("Clusters in Configuration 1") +
                    ggplot2::labs(fill = label)
            })

            output$barcode_heatmap <- shiny::renderPlot(
                {
                    if (!shiny::isTruthy(input$jsi_k_1) | !shiny::isTruthy(input$jsi_k_2)) {
                        return(ggplot2::ggplot() +
                            ggplot2::theme_void())
                    } else {
                        barcode_heatmap()
                    }
                },
                height = function() plt_height(),
                width = function() plt_width()
            )

            heatmap_filetype <- shiny::reactive({
                if (input$heatmap_filetype == "PDF") {
                    filename <- paste0(input$filename_heatmap, ".pdf")
                    return(filename)
                } else if (input$heatmap_filetype == "PNG") {
                    filename <- paste0(input$filename_heatmap, ".png")
                    return(filename)
                } else {
                    filename <- paste0(input$filename_heatmap, ".svg")
                    return(filename)
                }
            })

            output$download_heatmap <- shiny::downloadHandler(
                filename = function() {
                    heatmap_filetype()
                },
                content = function(file) {
                    ggplot2::ggsave(file, barcode_heatmap(),
                        width = input$width_heatmap,
                        height = input$height_heatmap,
                        units = "in",
                        limitsize = FALSE
                    )
                }
            )
        }
    )
}

#' Server - Sandbox module
#'
#' @description Creates the backend interface for the sandbox module inside
#' the ClustAssess Shiny application.
#'
#' @param id The id of the module, used to acess the UI elements.
#'
#' @note This function should not be called directly, but in the context of the
#' app that is created using the `write_shiny_app` function.
#'
#' @export
server_sandbox <- function(id) {
    require_optional_packages(c("shiny", "shinyWidgets", "shinyjs", "rhdf5"), "server_sandbox()")
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            server_colour_picker("colour_picker")

            add_env_variable("fsets", list(
                fsets = rhdf5::h5read("stability.h5", "feature_ordering/stable")
            ), session)
            if (!("genes" %in% names(env)) && !("genes_of_interest" %in% names(env))) {
                h5_names <- rhdf5::h5ls("expression.h5")$name
                if ("genes" %in% h5_names) {
                    genes <- rhdf5::h5read("expression.h5", "genes")
                    index <- seq_along(genes)
                    names(index) <- genes
                    add_env_variable("genes", index, session)
                } else {
                    genes <- rhdf5::h5read("expression.h5", "genes_of_interest")
                    index <- seq_along(genes)
                    names(index) <- genes
                    add_env_variable("genes_of_interest", index, session)
                    genes <- rhdf5::h5read("expression.h5", "genes_others")
                    index <- seq_along(genes)
                    names(index) <- genes
                    add_env_variable("genes_others", index, session)
                }
            }
            gene_names <- if ("genes" %in% names(env)) {
                names(env$genes)
            } else {
                c(names(env$genes_of_interest), names(env$genes_others))
            }


            if (!is.function(env$sandbox_confirmed_left_rv)) {
                env$sandbox_confirmed_left_rv <- shiny::reactiveVal(NULL)
            }
            if (!is.function(env$sandbox_confirmed_right_rv)) {
                env$sandbox_confirmed_right_rv <- shiny::reactiveVal(NULL)
            }

            discrete <- c()
            for (category in colnames(env$metadata)) {
                if (length(unique(env$metadata[, category])) < 20) {
                    discrete <- append(discrete, category)
                }
            }

            server_sandbox_config_choice("config_choice_left", "left")
            shiny::observeEvent(env$sandbox_confirmed_left_rv(), {
                confirmed_left <- env$sandbox_confirmed_left_rv()
                shiny::req(confirmed_left, length(confirmed_left$k_vals) > 0L)
                shiny::updateSelectizeInput(
                    session,
                    inputId = "sbx_metadata_panel_left-metadata",
                    server = FALSE,
                    choices = c(colnames(env$metadata), paste0("stable_", confirmed_left$k_vals, "_clusters"), paste0("ecc_", confirmed_left$k_vals)),
                    selected = paste0("stable_", confirmed_left$k_vals[1], "_clusters")
                )

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("sbx_gene_panel_left-gene_expr"),
                    choices = gene_names,
                    selected = gene_names[1],
                    server = TRUE,
                    options = list(
                        maxOptions = 7,
                        create = TRUE,
                        persist = TRUE
                    )
                )

                jsi_choices <- make_sandbox_jsi_choices(confirmed_left$k_vals, discrete)
                shiny::updateSelectizeInput(
                    session = session,
                    inputId = "sbx_jsi-jsi_k_1",
                    choices = jsi_choices,
                    selected = unname(jsi_choices[1])
                )
            })

            server_sandbox_config_choice("config_choice_right", "right")
            shiny::observeEvent(env$sandbox_confirmed_right_rv(), {
                confirmed_right <- env$sandbox_confirmed_right_rv()
                shiny::req(confirmed_right, length(confirmed_right$k_vals) > 0L)
                shiny::updateSelectizeInput(
                    session,
                    inputId = "sbx_metadata_panel_right-metadata",
                    server = FALSE,
                    choices = c(colnames(env$metadata), paste0("stable_", confirmed_right$k_vals, "_clusters"), paste0("ecc_", confirmed_right$k_vals)),
                    selected = paste0("stable_", confirmed_right$k_vals[1], "_clusters")
                )

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("sbx_gene_panel_right-gene_expr"),
                    choices = gene_names,
                    selected = gene_names[1],
                    server = TRUE,
                    options = list(
                        maxOptions = 7,
                        create = TRUE,
                        persist = TRUE
                    )
                )

                jsi_choices <- make_sandbox_jsi_choices(confirmed_right$k_vals, discrete)
                shiny::updateSelectizeInput(
                    session = session,
                    inputId = "sbx_jsi-jsi_k_2",
                    choices = jsi_choices,
                    selected = unname(jsi_choices[1])
                )
            })

            server_sandbox_metadata_panel_left("sbx_metadata_panel_left")
            server_sandbox_metadata_panel_right("sbx_metadata_panel_right")
            server_sandbox_gene_panel_left("sbx_gene_panel_left")
            server_sandbox_gene_panel_right("sbx_gene_panel_right")
            server_sandbox_jsi("sbx_jsi")

            gc()
        }
    )
}
