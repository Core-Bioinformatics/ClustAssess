####### UI #######

ui_cell_annotation_element <- function(id, cluster_options) {
    ns <- shiny::NS(id)
    
    shiny::tagList(
        shiny::splitLayout(
            shiny::textInput(
                inputId = ns("group_name"),
                label = "Group name",
                placeholder = "Provide a name for the group"
            ),
            shiny::selectizeInput(
                inputId = ns("associated_clusters"),
                label = "Associated clusters",
                choices = cluster_options,
                # selected = cluster_options[1],
                multiple = TRUE,
                options = list(
                    plugins = list("remove_button"),
                    placeholder = "Select the clusters",
                    create = FALSE
                )
            )
        )
    )
}

ui_cell_annotation <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_annotation"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
                class = "first-element-tab"
            ),
            shiny::h2("Annotation of cell clusters", class = "first-element-tab")
        ),
        shiny::p("Warning: The 'Annotation name' and 'Group name' fields should not be empty in order to create the annotation. Also, all clusters of the selected clusters must be used."),
        shiny::splitLayout(
            shiny::selectInput(
                inputId = ns("selected_clusters"),
                label = "Select the clusters for the annotation",
                choices = NULL
            ),
            shiny::textInput(
                inputId = ns("annotation_name"),
                label = "Annotation name",
                placeholder = "Provide a name for the annotation"
            ),
            shiny::sliderInput(
                inputId = ns("number_classes"),
                label = "Number of classes",
                min = 1, max = 10, value = 1, step = 1
            )
        ),
        shiny::uiOutput(ns("annotation_ui")),
        shiny::actionButton(ns("annotation_button"), "Annotate clusters!", class = "btn-danger")
    )
}

ui_metadata_split <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_split"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success"
            ),
            shiny::h2("Metadata splitting")
        ),
        shiny::splitLayout(
            shiny::selectInput(
                inputId = ns("first_metadata"),
                label = "Select the first metadata group",
                choices = NULL
            ),
            shiny::selectInput(
                inputId = ns("second_metadata"),
                label = "Select the second metadata group",
                choices = NULL
            ),
            shiny::textInput(
                inputId = ns("new_metadata_name"),
                label = "New metadata name",
                placeholder = "Provide a name for the new metadata"
            )
        ),
        shiny::actionButton(ns("split_button"), "Split metadata!", class = "btn-danger"),
        shiny::br()
    )
}

ui_comparison_markers <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_markers"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
            ),
            shiny::h2("Identification of markers"),
        ),
        shiny::splitLayout(
            cellWidths = c("90%", "10%"),
            shiny::plotOutput(ns("avg_expression_violin"), height = "auto"),
            shiny::tableOutput(ns("avg_expression_table"))
        ),
        shinyWidgets::dropdownButton(
            shiny::tagList(
                shiny::sliderInput(
                    inputId = ns("logfc"),
                    label = "logFC threshold",
                    min = 0.00, max = 10.00, value = 0.50, step = 0.01
                ),
                shiny::sliderInput(
                    inputId = ns("avg_expr_thresh"),
                    label = "Average expression threshold",
                    min = 0.00, max = 0.01, value = 0.00
                ),
                shiny::sliderInput(
                    inputId = ns("avg_expr_thresh_gr1"),
                    label = "Average expression threshold - group 1",
                    min = 0.00, max = 0.01, value = 0.00
                ),
                shiny::sliderInput(
                    inputId = ns("min_pct"),
                    label = "Minimum gene frequency",
                    min = 0.01, max = 1.00, value = 0.10, step = 0.01
                ),
                shiny::sliderInput(
                    inputId = ns("pval"),
                    label = "Maximum adj-pval",
                    min = 0.001, max = 1.00, value = 0.01, step = 0.001
                ),
                shinyWidgets::prettySwitch(
                    inputId = ns("norm_type"),
                    label = "Data is normalised",
                    value = TRUE,
                    status = "success",
                    fill = TRUE
                )
            ),
            circle = TRUE,
            status = "success",
            size = "sm",
            icon = shiny::icon("cog")
        ),
        shiny::htmlOutput(ns("marker_text")),
        shiny::actionButton(ns("enable_markers"),
            "Enable DEG analysis",
            style = "font-size:20px;",
            class = "btn-danger"
        ),
        shiny::fluidRow(
            shiny::column(
                6,
                ui_comparison_markers_panel(ns("group_left"))
            ),
            shiny::column(
                6,
                ui_comparison_markers_panel(ns("group_right"))
            )
        ),
        shiny::plotOutput(ns("markers_plot"), height = "auto"),
        shiny::actionButton(ns("markers_button"), "Find markers!", class = "btn-danger"),
        DT::dataTableOutput(ns("markers_dt")),
        shiny::downloadButton(ns("markers_download_button"), "Download markers!")
    )
}

ui_comparison_markers_panel <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::selectInput(
            inputId = ns("select_k_markers"),
            label = "Select the number of clusters (k) or metadata",
            choices = ""
        ),
        shinyWidgets::pickerInput(
            inputId = ns("select_clusters_markers"),
            label = "Select the groups of cells",
            choices = "",
            inline = FALSE,
            options = list(
                `actions-box` = TRUE,
                title = "Select/deselect subgroups",
                size = 10,
                width = "90%",
                `selected-text-format` = "count > 3"
            ),
            multiple = TRUE
        )
    )
}

ui_comparison_metadata_panel <- function(id, draw_line) {
    ns <- shiny::NS(id)
    style <- ifelse(draw_line, "border-right:5px solid", "")

    shinyWidgets::panel(
        style = style,
        shiny::selectizeInput(
            inputId = ns("metadata"),
            label = "Metadata",
            choices = NULL
        ),
        shiny::splitLayout(
            shiny::selectInput(
                inputId = ns("metadata_subset"),
                choices = NULL,
                label = "Subset by metadata"
            ),
            shiny::verticalLayout(
                shiny::tags$b("Select groups"),
                shiny::selectizeInput(
                    inputId = ns("metadata_groups_subset"),
                    label = "Select groups",
                    choices = NULL,
                    multiple = TRUE,
                    options = list(
                        plugins = list("remove_button", "drag_drop"),
                        placeholder = "Select the groups",
                        delimiter = ","
                    )
                )
            )
        ),
        shiny::splitLayout(
            cellWidths = c("40px", "40px"),
            gear_umaps(ns, "metadata"),
            gear_download(ns, "metadata", "metadata")
        ),
        shiny::plotOutput(ns("umap_metadata"), height = "auto"),
        shiny::plotOutput(ns("umap_metadata_legend"), height = "auto")
    )
}

ui_comparison_gene_panel <- function(id, draw_line) {
    ns <- shiny::NS(id)
    style <- ifelse(draw_line, "border-right:5px solid", "")

    shinyWidgets::panel(
        style = style,
        shiny::selectizeInput(
            inputId = ns("gene_expr"),
            choices = NULL,
            label = "Gene name(s)",
            width = "95%",
            multiple = TRUE,
            options = list(
                plugins = list("drag_drop", "remove_button"),
                delimiter = ",",
                create = I("
                    function(input, callback) {
                        var transformedInput = input.toUpperCase();
                        transformedInput = transformedInput.replace(/-/g, '');
                        transformedInput = transformedInput.replace(/_/g, '');
                        transformedInput = transformedInput.replace(/ /g, '');
                        transformedInput = transformedInput.replace(/\\./g, '');

                        if (!(transformedInput in globalGenes)) {
                            var selectizeInstance = this;
                            setTimeout(function() {
                                selectizeInstance.setTextboxValue('');
                            }, 0);
                            return false;
                        }

                        transformedInput = globalGenes[transformedInput];
                        return {
                            value: transformedInput,
                            label: transformedInput,
                            text: transformedInput
                        };
                    }
                ")
            )
        ),
        shiny::verticalLayout(
            shiny::splitLayout(
                shiny::numericInput(
                    inputId = ns("expr_threshold"),
                    label = "Gene expression threshold",
                    min = 0, max = 10, value = 0, step = 0.01,
                    width = "95%"
                ),
                shiny::numericInput(
                    inputId = ns("relaxation"),
                    label = "#genes not expressed",
                    min = 0, max = 10, value = 0, step = 1,
                    width = "95%"
                )
            ),
            shiny::splitLayout(
                shiny::selectInput(
                    inputId = ns("metadata_subset"),
                    choices = NULL,
                    label = "Subset by metadata"
                ),
                shiny::verticalLayout(
                    shiny::tags$b("Select groups"),
                    shinyWidgets::pickerInput(
                        inputId = ns("metadata_groups_subset"),
                        choices = NULL,
                        options = list(
                            `actions-box` = TRUE,
                            title = "Select/deselect groups",
                            size = 10,
                            width = "90%",
                            `selected-text-format` = "count > 3"
                        ),
                        multiple = TRUE
                    )
                )
            )
        ),
        shiny::splitLayout(
            cellWidths = c("40px", "40px"),
            gear_umaps(ns, "gene", FALSE, "highest"),
            gear_download(ns, "gene", "gene"),
        ),
        shinyjs::hidden(
            shiny::div(
                id = ns("download_gene_all_container"),
                shiny::downloadButton(ns("download_gene_all"), label = "Download all (ZIP)")
            )
        ),
        shiny::plotOutput(ns("umap_gene"), height = "auto"),
        shiny::plotOutput(ns("umap_gene_legend"), height = "auto")
    )
}

ui_comparison_metadata_table_barplot_panel <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_heatmap_metadata"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
            ),
            shiny::h2("Metadata comparison - Contingency heatmap and Proportion barplot")
        ),
        shiny::splitLayout(
            cellWidths = c("40px", "40px"),
            shinyWidgets::dropdownButton(
                label = "",
                icon = shiny::icon("cog"),
                status = "success",
                size = "sm",
                shiny::radioButtons(ns("heatmap_type"), "Calculate similarity", choices = c("Cells per cluster", "JSI"), width = "100%")
            ),
            shinyWidgets::dropdownButton(
                label = "",
                icon = shiny::icon("download"),
                status = "success",
                size = "sm",
                shiny::em(paste0("Note: Use one of the following extensions: ", paste0(names(filetypes), collapse = ", "))),
                shiny::textInput(ns("filename_heatmap"), "File name:", width = "80%"),
                shiny::numericInput(ns("width_heatmap"), "Width (in):", 7, 3, 100, 0.1),
                shiny::numericInput(ns("height_heatmap"), "Height (in):", 7, 3, 100, 0.1),
                shiny::selectInput(ns("heatmap_filetype"), "Filetype", choices = names(filetypes), selected = names(filetypes)[1], width = "100%"),
                shiny::downloadButton(ns("download_heatmap"), label = "Download Plot")
            )
        ),
        shiny::splitLayout(
            shiny::selectInput(
                inputId = ns("jsi_k_1"),
                label = "Select the number of clusters (k) or metadata, for the first comparison",
                choices = ""
            ),
            shinyWidgets::pickerInput(
                inputId = ns("subgroup1"),
                label = "Select the groups you want to compare",
                choices = NULL,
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
        shiny::splitLayout(
            shiny::selectInput(
                inputId = ns("jsi_k_2"),
                label = "Select the number of clusters (k)or metadata, for the second comparison",
                choices = ""
            ),
            shinyWidgets::pickerInput(
                inputId = ns("subgroup2"),
                label = "Select the groups you want to compare",
                choices = NULL,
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
        shiny::plotOutput(ns("barcode_heatmap"), height = "auto", width = "98%"),
                shiny::splitLayout(
            cellWidths = c("40px", "40px"),
            shinyWidgets::dropdownButton(
                shiny::sliderInput(
                    inputId = ns("text_size"),
                    label = "Text size",
                    min = 5, max = 50, value = 15, step = 0.5
                ),
                shiny::sliderInput(
                    inputId = ns("legend_text_size"),
                    label = "Legend text size",
                    min = 5, max = 50, value = 15, step = 0.5
                ),
                shinyWidgets::radioGroupButtons(
                    inputId = ns("barplot_value"),
                    label = "Information type",
                    choices = c("Count", "Percentage"),
                    selected = "Count"
                ),
                shinyWidgets::prettySwitch(
                    inputId = ns("flip_axis"),
                    label = "Flip axis",
                    status = "success",
                    fill = TRUE,
                    value = FALSE
                ),
                circle = TRUE,
                status = "success",
                size = "sm",
                icon = shiny::icon("cog")
            ),
            gear_download(ns, "barplot", "barplot")
        ),
        shiny::plotOutput(ns("barplot"), height = "auto", width = "98%")
    )
}

ui_comparison_gene_heatmap <- function(id) {
    ns <- shiny::NS(id) 
    plot_options <- c("Bubbleplot")
    if (is_package_installed("ComplexHeatmap")) {
        plot_options <- c("Heatmap", "Bubbleplot")
    } else {
        message("ComplexHeatmap is not installed. The Bubbleplot will be used instead.\nIf you want to generate heatmaps, please run the following command: `BiocManager::install('ComplexHeatmap')`")
    }

    shiny::tagList(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_heatmap_gene"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
            ),
            shiny::h2("Gene expression heatmap"),
        ),
        shiny::splitLayout(
            cellWidths = "40px",
            shinyWidgets::dropdownButton(
                inputId = ns("gear_heatmap"),
                shiny::splitLayout(
                    shiny::tagList(
                        shiny::sliderInput(
                            inputId = ns("text_size"),
                            label = "Text size",
                            min = 5, max = 50, value = 15, step = 0.5
                        ),
                        shiny::sliderInput(
                            inputId = ns("point_size"),
                            label = "Point max size",
                            min = 0.1, max = 30, value = c(1.5, 7), step = 0.1
                        ),
                        shiny::splitLayout(
                            cellWidths = "120px",
                            shinyWidgets::prettySwitch(
                                inputId = ns("scale"),
                                label = "Apply scaling",
                                status = "success",
                                fill = TRUE,
                                value = FALSE
                            ),
                            shinyWidgets::prettySwitch(
                                inputId = ns("show_numbers"),
                                label = "Show values",
                                status = "success",
                                fill = TRUE,
                                value = FALSE
                            )
                        ),
                        shiny::sliderInput(
                            inputId = ns("clipping_value"),
                            label = "Clipping value",
                            min = 0.01, max = 20, value = 6, step = 0.1
                        ),
                        shinyWidgets::prettySwitch(
                            inputId = ns("adjust_height"),
                            label = "Adjust the height to the window's",
                            status = "success",
                            fill = TRUE,
                            value = TRUE
                        )
                    ),
                    shiny::tagList(
                        shiny::sliderInput(
                            inputId = ns("tile_position"),
                            label = "Colourbar position",
                            min = -4, max = 0.5, value = 0, step = 0.05
                        ),
                        shiny::sliderInput(
                            inputId = ns("tile_height"),
                            label = "Colourbar height",
                            min = 0.05, max = 5, value = 0.2, step = 0.05
                        ),
                        shiny::sliderInput(
                            inputId = ns("legend_spacing"),
                            label = "Legend spacing (in)",
                            min = 0, max = 5, value = 0.1, step = 0.05
                        ),
                        shiny::sliderInput(
                            inputId = ns("lower_margin"),
                            label = "Plot lower margin (pt)",
                            min = 0, max = 300, value = 50, step = 1
                        )
                    )
                ),
                circle = TRUE,
                status = "success",
                size = "sm",
                icon = shiny::icon("cog")
            ),
            gear_download(ns, "heatmap", "heatmap")
        ),
        shiny::splitLayout(
            shiny::selectizeInput(
                inputId = ns("gene_expr"),
                choices = NULL,
                label = "Select gene(s)",
                width = "95%",
                multiple = TRUE,
                options = list(
                    plugins = list("drag_drop", "remove_button"),
                    delimiter = ",",
                    create = I("
                        function(input, callback) {
                            var transformedInput = input.toUpperCase();
                            transformedInput = transformedInput.replace(/-/g, '');
                            transformedInput = transformedInput.replace(/_/g, '');
                            transformedInput = transformedInput.replace(/ /g, '');
                            transformedInput = transformedInput.replace(/\\./g, '');
                            console.log('working on ' + transformedInput);

                            if (!(transformedInput in globalGenes)) {
                                var selectizeInstance = this;
                                setTimeout(function() {
                                    selectizeInstance.setTextboxValue('');
                                }, 0);
                                return false;
                            }

                            transformedInput = globalGenes[transformedInput];
                            return {
                                value: transformedInput,
                                label: transformedInput,
                                text: transformedInput
                            };
                        }
                    ")
                )
            ),
            shiny::selectInput(
                inputId = ns("metadata"),
                choices = NULL,
                label = "Split by metadata"
            ),
            shiny::selectInput(
                inputId = ns("metadata_subset"),
                label = "Subset by metadata",
                choices = NULL
            ),
            shiny::verticalLayout(
                shiny::tags$b("Select subset groups"),
                shinyWidgets::pickerInput(
                    inputId = ns("metadata_groups_subset"),
                    choices = NULL,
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
            shinyWidgets::radioGroupButtons(
                inputId = ns("plot_type"),
                label = "Plot type",
                choices = plot_options,
                selected = plot_options[1]
            )
        ),
        shiny::plotOutput(ns("gene_heatmap"), height = "auto"),
    )
}

ui_comparison_violin_gene <- function(id) {
    ns <- shiny::NS(id)

    shiny::tagList(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_violin"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
            ),
            shiny::h2("Violin Plots - Gene expression"),
        ),
        shiny::splitLayout(
            cellWidths = "40px",
            shinyWidgets::dropdownButton(
                shiny::sliderInput(
                    inputId = ns("text_size"),
                    label = "Text size",
                    min = 5, max = 30, value = 10, step = 0.5
                ),
                shinyWidgets::prettySwitch(
                    inputId = ns("log_scale"),
                    label = "Use log transform",
                    status = "success",
                    fill = TRUE,
                    value = FALSE
                ),
                shiny::sliderInput(
                    inputId = ns("boxplot_width"),
                    label = "Boxplot width",
                    min = 0.01, max = 1, value = 0.1, step = 0.01
                ),
                shiny::sliderInput(
                    inputId = ns("boxplot_dodge"),
                    label = "Distance between boxplots",
                    min = 0.01, max = 1, value = 0.1, step = 0.01
                ),
                shinyWidgets::checkboxGroupButtons(
                    inputId = ns("graph_type"),
                    label = "Graph type (multiple)",
                    choices = c("Violin", "Boxplot"),
                    selected = "Violin"
                ),
                circle = TRUE,
                status = "success",
                size = "sm",
                icon = shiny::icon("cog")
            ),
            gear_download(ns, "violin", "violin")
        ),
        shiny::splitLayout(
            shiny::selectizeInput(
                inputId = ns("gene_expr"),
                choices = NULL,
                label = "Select a metadata or a gene",
                # width = "95%",
                multiple = FALSE,
                options = list(
                    plugins = list("drag_drop", "remove_button")
                )
            ),
            shiny::selectInput(
                inputId = ns("metadata_split"),
                choices = NULL,
                label = "Split by metadata"
            ),
            shiny::selectInput(
                inputId = ns("metadata_group"),
                choices = NULL,
                label = "Group by metadata"
            ),
            shiny::selectInput(
                inputId = ns("metadata_subset"),
                label = "Subset by metadata",
                choices = NULL
            ),
            shiny::verticalLayout(
                shiny::tags$b("Select subset groups"),
                shinyWidgets::pickerInput(
                    inputId = ns("metadata_groups_subset"),
                    choices = NULL,
                    options = list(
                        `actions-box` = TRUE,
                        title = "Select/deselect groups",
                        size = 10,
                        width = "90%",
                        `selected-text-format` = "count > 3"
                    ),
                    multiple = TRUE
                )
            )
        ),
        shiny::plotOutput(ns("violin_gene"), height = "auto"),
        shiny::splitLayout(
                shiny::tagList(
                    shiny::splitLayout(
                        shiny::selectInput( inputId = ns("stat_mtd_group"),
                            label = "Select the group for the stats table",
                            choices = NULL
                        ),
                        shinyWidgets::prettyRadioButtons(inputId = ns("type_percentage"),
                            label = "Information shown",
                            choices = c("Count", "Percentage (relative to the group)", "Percentage (relative to the total)")
                        )
                    ),
                    shiny::tableOutput(ns("stats"))
                )
                # TODO add barplots

            )
    )
}

ui_comparison_enrichment <- function(id) {
    ns <- shiny::NS(id)

    shiny::div(
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_enrichment"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
            ),
            shiny::h2("Enrichment analysis"),
        ),
        shiny::textOutput(ns("infoGenes")),
        shiny::splitLayout(
            shinyWidgets::pickerInput(
                inputId = ns("gprofilerSources"),
                label = "Select data sources",
                choices = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "TF", "MIRNA", "CORUM", "HP", "HPA", "WP"),
                selected = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "TF", "MIRNA"),
                multiple = TRUE,
                options = list(
                    title = "Select data sources"
                )
            ),
            shiny::numericInput(
                inputId = ns("top_n_markers"),
                label = "Select the number of top markers (-1 for all)",
                min = -1, max = 200, value = 30, step = 1
            ),
            shinyWidgets::radioGroupButtons(
                inputId = ns("group"),
                label = "Select the group containing the target markers",
                choices = c("group 1", "group 2")
            )
        ),
        shiny::actionButton(
            inputId = ns("enrichment_button"),
            label = "Perform enrichment analysis!",
            style = "font-size:20px;",
            class = "btn-danger"
        ),
        shiny::tags$p(
            class = "text-muted",
            style = "margin-top:6px; font-size:13px;",
            "Note: Running enrichment sends the selected marker gene identifiers and the exported background gene list to the external g:Profiler web service."
        ),
        plotly::plotlyOutput(
            outputId = ns("gost_plot"),
            height = "auto"
        ),
        DT::DTOutput(outputId = ns("gost_table")),
        shiny::downloadButton(
            outputId = ns("download_gost"),
            label = "Download enriched terms as CSV",
            class = "btn-info"
        ),
        id = ns("enrichment_id")
    )
}

#' UI - Comparison module
#'
#' @description Creates the UI interface for the comparison module inside
#' the ClustAssess Shiny application.
#'
#' @param id The id of the module, used to identify the UI elements.
#'
#' @note This function should not be called directly, but in the context of the
#' app that is created using the `write_shiny_app` function.
#'
#' @export
ui_comparisons <- function(id) {
    require_optional_packages(c("shiny", "shinyWidgets", "shinyjs", "DT", "plotly"), "ui_comparisons()")
    ns <- shiny::NS(id)
    shiny::tabPanel(
        "Comparison",
        shinyWidgets::circleButton(ns("info_title"),
            icon = shiny::icon("info"),
            size = "sm",
            status = "info",
            class = "page-info"
        ),
        shiny::actionButton(ns("show_config"), "Show config", type = "info", class = "btn-info show_config"),
        ui_cell_annotation(ns("cell_annotation")),
        ui_metadata_split(ns("metadata_split")),
        shiny::splitLayout(
            cellWidths = c("40px", "90%"),
            shinyWidgets::circleButton(
                inputId = ns("info_umap"),
                icon = shiny::icon("info"),
                size = "sm",
                status = "success",
            ),
            shiny::h2("Compare your current configuration"), 
        ),
        shiny::splitLayout(
            cellWidths = c("48%", "48%"),
            ui_comparison_metadata_panel(ns("metadata_panel_left"), TRUE),
            ui_comparison_metadata_panel(ns("metadata_panel_right"), FALSE)
        ),
        shiny::splitLayout(
            cellWidths = c("48%", "48%"),
            ui_comparison_gene_panel(ns("gene_panel_left"), TRUE),
            ui_comparison_gene_panel(ns("gene_panel_right"), FALSE)
        ),
        ui_comparison_metadata_table_barplot_panel(ns("table_barplot")),
        ui_comparison_violin_gene(ns("violin_gene")),
        ui_comparison_gene_heatmap(ns("gene_heatmap")),
        ui_comparison_markers(ns("markers")),
        ui_comparison_enrichment(ns("enrichment")),
        style = "margin-bottom:30px;"
    )
}

####### SERVER #######
normalize_umap_matrix <- function(emb) {
    if (is.null(emb)) {
        return(NULL)
    }
    if (is.data.frame(emb)) {
        if (ncol(emb) < 2L || !all(vapply(emb[, 1:2, drop = FALSE], is.numeric, logical(1)))) {
            return(NULL)
        }
        rn <- rownames(emb)
        emb <- as.matrix(emb[, 1:2, drop = FALSE])
        storage.mode(emb) <- "double"
        rownames(emb) <- rn
        return(emb)
    }
    if (is.matrix(emb) && is.numeric(emb) && ncol(emb) >= 2L) {
        return(emb)
    }
    NULL
}

get_comparisons_umap <- function(env) {
    if (is.function(env$comp_umap_rv)) {
        val <- env$comp_umap_rv()
        if (!is.null(val)) {
            return(normalize_umap_matrix(val))
        }
    }
    if (!is.null(env$stab_obj_comparisons) && !is.null(env$stab_obj_comparisons$umap)) {
        return(normalize_umap_matrix(env$stab_obj_comparisons$umap))
    }
    normalize_umap_matrix(env$stab_obj$umap)
}

server_cell_annotation <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            k_choices <- shiny::reactive(names(env$metadata_unique_temp()))
            shiny::observe({
                available_choices <- k_choices()
                selected_choice <- available_choices[1]
                for (k in available_choices) {
                    if (stringr::str_detect(k, "stable_[0-9]+_clusters")) {
                        selected_choice <- k
                        break
                    }
                }

                shiny::updateSelectInput(
                    session = session,
                    inputId = "selected_clusters",
                    choices = available_choices,
                    selected = selected_choice
                )
            })

            shiny::observe({
                chosen_metadata <- input$selected_clusters
                available_choices <- k_choices()
                shiny::req(chosen_metadata, chosen_metadata %in% available_choices)

                shiny::updateSliderInput(
                    session = session,
                    inputId = "number_classes",
                    value = 1,
                    max = length(env$metadata_unique_temp()[[chosen_metadata]])
                )
            }) %>% shiny::bindEvent(input$selected_clusters)

            shiny::observe({
                nclasses <- input$number_classes
                shiny::req(nclasses, nclasses > 0)
                unique_list <- env$metadata_unique_temp()
                current_clusters <- input$selected_clusters
                shiny::req(current_clusters, current_clusters %in% names(unique_list))
                ns <- session$ns

                output$annotation_ui <- shiny::renderUI({
                    do.call(
                        shiny::tagList,
                        lapply(
                            seq_len(nclasses),
                            function(i) {
                                ui_cell_annotation_element(ns(paste0("annotation_element_", i)), unique_list[[current_clusters]])
                            }
                        )
                    )
                })
            }) #%>% shiny::bindEvent(input$number_classes)

            shiny::observe({
                shinyjs::disable("annotation_button")
                nclasses <- input$number_classes
                shiny::req(nclasses, nclasses > 0)

                unique_list <- env$metadata_unique_temp()
                selected_clusters <- input$selected_clusters
                shiny::req(selected_clusters, selected_clusters %in% names(unique_list))

                group_names <- lapply(seq_len(nclasses), function(i) input[[paste0("annotation_element_", i, "-group_name")]])
                group_clusters <- lapply(seq_len(nclasses), function(i) input[[paste0("annotation_element_", i, "-associated_clusters")]])

                ann_name <- input$annotation_name

                shiny::isolate({
                    shiny::req(!is.null(group_names), !is.null(group_clusters), !is.null(group_names[[1]]))
                    first_condition <- TRUE
                    second_condition <- ann_name != ""

                    all_clusters <- c()
                    for (i in seq_len(nclasses)) {
                        current_clusters <- setdiff(group_clusters[[i]], all_clusters)
                        shiny::updateSelectizeInput(
                            session = session,
                            inputId = paste0("annotation_element_", i, "-associated_clusters"),
                            selected = current_clusters
                        )

                        if (length(current_clusters) > 0 && group_names[[i]] == "") {
                            first_condition <- FALSE
                        }

                        all_clusters <- c(all_clusters, current_clusters)
                    }

                    if (any(!(unique_list[[selected_clusters]] %in% all_clusters))) {
                        second_condition <- FALSE
                    }
                })

                if (first_condition && second_condition) {
                    shinyjs::enable("annotation_button")
                }
            })

            shiny::observe({
                button_value <- env$annotation_button()
                shiny::req(input$annotation_button > button_value)
                nclasses <- input$number_classes
                shiny::req(nclasses, nclasses > 0)

                mtd_temp_df <- env$metadata_temp()
                unique_list <- env$metadata_unique_temp()
                selected_clusters <- input$selected_clusters
                shiny::req(selected_clusters, selected_clusters %in% names(unique_list))

                group_names <- lapply(seq_len(nclasses), function(i) input[[paste0("annotation_element_", i, "-group_name")]])
                group_clusters <- lapply(seq_len(nclasses), function(i) input[[paste0("annotation_element_", i, "-associated_clusters")]])

                ann_name <- input$annotation_name

                shiny::isolate({
                    shiny::req(!is.null(group_names), !is.null(group_clusters), !is.null(group_names[[1]]))
                    orig_vals <- as.character(mtd_temp_df[[selected_clusters]])
                    new_vals <- orig_vals

                    for (i in seq_len(nclasses)) {
                        group_name <- group_names[[i]]
                        group_cluster <- group_clusters[[i]]

                        if (is.null(group_name) || group_name == "") {
                            next
                        }

                        new_vals[orig_vals %in% as.character(group_cluster)] <- group_name
                    }

                    new_mtd <- factor(new_vals)
                    mtd_temp_df[[ann_name]] <- new_mtd
                    unique_list[[ann_name]] <- levels(new_mtd)
                    get_discrete_colours(length(unique_list[[ann_name]]), env)

                    env$metadata_temp(mtd_temp_df)
                    env$metadata_unique_temp(unique_list)
                    env$annotation_button(input$annotation_button)
                })
            }) %>% shiny::bindEvent(input$annotation_button)

            shiny::observe(compar_annotation_info(session)) %>% shiny::bindEvent(input$info_annotation, ignoreInit = TRUE)
        }

    )
}

server_metadata_split <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            k_choices <- shiny::reactive(names(env$metadata_unique_temp()))
            shiny::observe({
                available_choices <- k_choices()
                selected_choice <- available_choices[1]
                for (k in available_choices) {
                    if (stringr::str_detect(k, "stable_[0-9]+_clusters")) {
                        selected_choice <- k
                        break
                    }
                }

                shiny::updateSelectInput(
                    session = session,
                    inputId = "first_metadata",
                    choices = available_choices,
                    selected = selected_choice
                )
                shiny::updateSelectInput(
                    session = session,
                    inputId = "second_metadata",
                    choices = available_choices,
                    selected = selected_choice
                )
            })

            shiny::observe({
                first_mtd <- input$first_metadata
                second_mtd <- input$second_metadata

                shiny::updateTextInput(
                    session = session,
                    inputId = "new_metadata_name",
                    value = paste(first_mtd, second_mtd, sep = "_")
                )
            })

            shiny::observe({
                shinyjs::disable("split_button")
                first_mtd <- input$first_metadata
                second_mtd <- input$second_metadata
                new_mtd <- input$new_metadata_name
                unique_list <- env$metadata_unique_temp()

                shiny::isolate({
                    shiny::req(first_mtd %in% names(unique_list), second_mtd %in% names(unique_list), new_mtd != "")
                    shiny::req(first_mtd != second_mtd)
                    shiny::req(!(new_mtd %in% names(unique_list)))

                    shinyjs::enable("split_button")
                })
            })

            shiny::observe({
                button_value <- env$split_button()
                shiny::req(input$split_button > button_value)

                mtd_temp_df <- env$metadata_temp()
                unique_list <- env$metadata_unique_temp()

                first_mtd <- input$first_metadata
                second_mtd <- input$second_metadata
                new_mtd <- input$new_metadata_name

                shiny::isolate({
                    shiny::req(first_mtd %in% names(mtd_temp_df), second_mtd %in% names(mtd_temp_df), new_mtd != "", first_mtd != second_mtd)
                    new_mtd_vals <- factor(paste(mtd_temp_df[[first_mtd]], mtd_temp_df[[second_mtd]], sep = "_"))
                    mtd_temp_df[[new_mtd]] <- new_mtd_vals
                    unique_list[[new_mtd]] <- levels(new_mtd_vals)
                    get_discrete_colours(length(unique_list[[new_mtd]]), env)

                    env$metadata_temp(mtd_temp_df)
                    env$metadata_unique_temp(unique_list)
                    env$split_button(input$split_button)
                })

            }) %>% shiny::bindEvent(input$split_button)

            shiny::observe(compar_split_info(session)) %>% shiny::bindEvent(input$info_split, ignoreInit = TRUE)
        }
    )
}

server_comparison_markers <- function(id, k_choices) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            if ("genes" %in% names(env)) { # for backward-compatibility purposes
                output$avg_expression_violin <- shiny::renderPlot(
                    {
                        vioplot::vioplot(
                            x = rhdf5::h5read("expression.h5", "average_expression"),
                            horizontal = TRUE,
                            xlab = "Average expression",
                            main = "Average gene expression",
                            ylab = "",
                            xaxt = "n"
                        )
                    },
                    height = function() {
                        400
                    }
                )

                avg_stats <- stats::fivenum(rhdf5::h5read("expression.h5", "average_expression"))

                output$avg_expression_table <- shiny::renderTable(
                    {
                        data.frame(
                            row.names = c("min", "Q1", "median", "Q3", "max"),
                            b = as.character(trunc(avg_stats * 1e5) / 1e5)
                        )
                    },
                    colnames = FALSE,
                    rownames = TRUE
                )

                shiny::updateSliderInput(
                    session = session,
                    inputId = "avg_expr_thresh",
                    min = round(avg_stats[1], digits = 3),
                    max = round(avg_stats[5], digits = 3),
                    step = 0.01
                )

                shiny::updateSliderInput(
                    session = session,
                    inputId = "avg_expr_thresh_gr1",
                    min = round(avg_stats[1], digits = 3),
                    max = round(avg_stats[5], digits = 3),
                    step = 0.01
                )
            }

            # it would be nice to have gene umaps
            shinyjs::html("marker_text", "Warning: Enabling DEG analysis will results into loading the memory. This process might take some time.")
            shinyjs::hide("group_left-select_k_markers")
            shinyjs::hide("group_left-select_clusters_markers")
            shinyjs::hide("group_right-select_k_markers")
            shinyjs::hide("group_right-select_clusters_markers")
            shinyjs::hide("markers_download_button")
            shinyjs::hide("markers_button")
            shinyjs::hide("markers_dt")
            shinyjs::show("enable_markers")

            server_comparison_markers_panels(session, k_choices)

            first_group_cells <- shiny::reactive({
                current_mtd_df <- env$metadata_temp()
                chosen_mtd <- input$"group_left-select_k_markers"
                chosen_groups <- input$"group_left-select_clusters_markers"

                shiny::isolate({
                    shiny::req(chosen_mtd, chosen_groups)

                    current_cells <- current_mtd_df[[chosen_mtd]]
                    if (is.numeric(current_cells[1])) {
                        chosen_groups <- as.numeric(chosen_groups)
                    }

                    current_cells <- which(current_cells %in% chosen_groups)

                    return(current_cells)
                })
            })

            second_group_cells <- shiny::reactive({
                current_mtd_df <- env$metadata_temp()
                chosen_mtd <- input$"group_right-select_k_markers"
                chosen_groups <- input$"group_right-select_clusters_markers"
                ref_cells <- first_group_cells()

                shiny::isolate({
                    shiny::req(chosen_mtd, chosen_groups, ref_cells)

                    current_cells <- current_mtd_df[[chosen_mtd]]
                    if (is.numeric(current_cells[1])) {
                        chosen_groups <- as.numeric(chosen_groups)
                    }

                    current_cells <- which(current_cells %in% chosen_groups)

                    return(setdiff(current_cells, ref_cells))
                })
            })

            shiny::observe({
                second_grp <- second_group_cells()
                window_size <- env$dimension()

                shiny::isolate({
                    first_grp <- first_group_cells()
                    plt_height <- min(env$height_ratio * window_size[2], window_size[1])
                    plt_width <- plt_height

                    output$markers_plot <- shiny::renderPlot(
                        width = plt_width,
                        height = plt_height,
                        {
                            shiny::req(length(first_grp) > 0, length(second_grp) > 0, cancelOutput = TRUE)
                            umap_emb <- get_comparisons_umap(env)
                            shiny::validate(
                                shiny::need(
                                    !is.null(umap_emb) && is.matrix(umap_emb) && ncol(umap_emb) >= 2L && all(is.finite(umap_emb[, 1:2])),
                                    "A valid 2D UMAP embedding is required for this plot."
                                )
                            )
                            ncells <- nrow(umap_emb)
                            info_group <- rep("other", ncells)
                            info_group[first_grp] <- "group1"
                            info_group[second_grp] <- "group2"

                            color_values <- c("other" = "lightgray", "group2" = "blue", "group1" = "red")

                            color_plot2(
                                embedding = umap_emb,
                                color_info = info_group,
                                plt_height = plt_height,
                                plt_width = plt_width,
                                color_values = color_values,
                                unique_values = names(color_values),
                                display_legend = TRUE

                            )
                        }
                    )
                })

            })

            ensure_legacy_marker_matrices <- function() {
                if ("genes" %in% names(env)) {
                    return(invisible(NULL))
                }
                used_genes <- if (is.function(env$used_genes_rv)) env$used_genes_rv() else env$used_genes
                if (is.null(used_genes)) {
                    used_genes <- names(env$genes_of_interest)
                }
                if (is.null(env$expr_matrix) || !identical(rownames(env$expr_matrix), as.character(used_genes))) {
                    gene_idx <- env$genes_of_interest[used_genes]
                    valid <- !is.na(gene_idx)
                    gene_idx <- gene_idx[valid]
                    used_genes <- used_genes[valid]
                    expr_matrix <- rhdf5::h5read("expression.h5", "matrix_of_interest", index = list(gene_idx, NULL))
                    rownames(expr_matrix) <- used_genes
                    rank_matrix <- rhdf5::h5read("expression.h5", "rank_of_interest", index = list(gene_idx, NULL))
                    rownames(rank_matrix) <- used_genes

                    add_env_variable("rank_matrix", rank_matrix, session)
                    add_env_variable("expr_matrix", expr_matrix, session)
                }
                invisible(NULL)
            }

            shiny::observe({
                current_button_value <- as.integer(shiny::isolate(input$enable_markers))
                shiny::req(length(current_button_value) == 1L && !is.na(current_button_value) && current_button_value > 0L)
                if (is.function(env$enable_markers_button)) {
                    shiny::req(env$enable_markers_button() != current_button_value)
                    env$enable_markers_button(current_button_value)
                }
                shinyjs::html("marker_text", "Preparing the objects for the analysis...")

                ensure_legacy_marker_matrices()
                shinyjs::hide("enable_markers")
                shinyjs::show("group_left-select_k_markers")
                shinyjs::show("group_left-select_clusters_markers")
                shinyjs::show("group_right-select_k_markers")
                shinyjs::show("group_right-select_clusters_markers")
                shinyjs::show("markers_button")
                shinyjs::html("marker_text", "")
            }) %>% shiny::bindEvent(input$enable_markers)

            safe_reactive_cells <- function(expr) {
                tryCatch(expr, shiny.silent.error = function(e) integer(0))
            }

            marker_context <- shiny::reactive({
                used_genes <- if (is.function(env$used_genes_rv)) env$used_genes_rv() else env$used_genes
                confirmed_ver <- if (is.function(env$confirmed_clustering_rv)) {
                    conf <- env$confirmed_clustering_rv()
                    if (is.list(conf)) list(conf$chosen_feature_type, conf$chosen_set_size, conf$method_name, conf$version, conf$pending) else NULL
                } else {
                    NULL
                }
                list(
                    first_grp = safe_reactive_cells(first_group_cells()),
                    second_grp = safe_reactive_cells(second_group_cells()),
                    used_genes = used_genes,
                    confirmed = confirmed_ver,
                    norm_type = input$norm_type,
                    min_pct = input$min_pct,
                    logfc = input$logfc,
                    pval = input$pval,
                    avg_expr_thresh = input$avg_expr_thresh,
                    avg_expr_thresh_gr1 = input$avg_expr_thresh_gr1
                )
            })

            markers_state <- shiny::reactiveVal(NULL)

            shiny::observe({
                ctx <- marker_context()
                st <- shiny::isolate(markers_state())
                if (!is.null(st) && !identical(st$context, ctx)) {
                    markers_state(NULL)
                    shinyjs::hide("markers_dt")
                    shinyjs::hide("markers_download_button")
                }
            })

            shiny::observe({
                current_button_value <- as.integer(shiny::isolate(input$markers_button))
                shiny::req(length(current_button_value) == 1L && !is.na(current_button_value) && current_button_value > 0L)

                second_grp <- second_group_cells()
                first_grp <- first_group_cells()

                shiny::req(
                    input$"group_left-select_clusters_markers",
                    input$"group_right-select_clusters_markers",
                    length(first_grp) > 0,
                    length(second_grp) > 0
                )
                if (is.function(env$find_markers_button)) {
                    shiny::req(env$find_markers_button() != current_button_value)
                    env$find_markers_button(current_button_value)
                }

                ctx <- shiny::isolate(marker_context())
                shinyjs::disable("markers_button")
                shinyjs::html("marker_text", "Calculating the markers...")
                on.exit({
                    shinyjs::enable("markers_button")
                    shinyjs::html("marker_text", "")
                }, add = TRUE)

                if ("genes" %in% names(env)) {
                    markers_result <- calculate_markers_shiny(
                        cells1 = first_grp,
                        cells2 = second_grp,
                        norm_method = ifelse(isTRUE(input$norm_type), "LogNormalize", ""),
                        used_slot = "data",
                        min_pct_threshold = input$min_pct,
                        logfc_threshold = input$logfc,
                        average_expression_threshold = input$avg_expr_thresh,
                        average_expression_group1_threshold = input$avg_expr_thresh_gr1,
                        check_difference = FALSE
                    )
                } else { # for backward-compatibility reasons
                    ensure_legacy_marker_matrices()
                    markers_result <- calculate_markers(
                        expression_matrix = env$expr_matrix, # expression matrix
                        cells1 = first_grp,
                        cells2 = second_grp,
                        rank_matrix = env$rank_matrix, # rank matrix
                        norm_method = ifelse(isTRUE(input$norm_type), "LogNormalize", ""),
                        min_pct_threshold = input$min_pct,
                        logfc_threshold = input$logfc
                    )
                }

                if (is.null(markers_result) || nrow(markers_result) == 0L) {
                    markers_state(list(context = ctx, result = NULL))
                    shinyjs::hide("markers_download_button")
                    return(NULL)
                }

                markers_result <- markers_result %>%
                    dplyr::filter(.data$p_val_adj <= input$pval)

                if (nrow(markers_result) == 0L) {
                    markers_state(list(context = ctx, result = NULL))
                    shinyjs::hide("markers_download_button")
                    return(NULL)
                }

                markers_result <- dplyr::arrange(markers_result, dplyr::desc(.data$avg_log2FC), .data$p_val_adj)
                markers_state(list(context = ctx, result = markers_result))
                shinyjs::show("markers_dt")
                shinyjs::show("markers_download_button")
            }) %>% shiny::bindEvent(input$markers_button)

            markers_val <- shiny::reactive({
                st <- markers_state()
                ctx <- marker_context()
                if (is.null(st) || !identical(st$context, ctx)) {
                    return(NULL)
                }
                st$result
            })

            output$markers_dt <- DT::renderDataTable(
                {
                    current_df <- markers_val()
                    shiny::req(current_df, cancelOutput = FALSE)

                    current_df
                },
                rownames = FALSE,
                filter = "top"
            )

            mk_genes <- shiny::reactive({
                current_rows <- input$markers_dt_rows_all
                shiny::req(current_rows)
                mk_df <- markers_val()
                shiny::req(mk_df)
                current_rows <- sort(current_rows)
                mk_df <- mk_df[current_rows, , drop = FALSE]
                all_genes <- mk_df$gene

                g1_df <- mk_df[mk_df$avg_log2FC >= 0, , drop = FALSE]
                genes_group1 <- if (nrow(g1_df) > 0L) {
                    g1_df <- dplyr::arrange(g1_df, dplyr::desc(.data$avg_log2FC), .data$p_val_adj)
                    as.vector(g1_df$gene)
                } else {
                    NULL
                }

                g2_df <- mk_df[mk_df$avg_log2FC < 0, , drop = FALSE]
                genes_group2 <- if (nrow(g2_df) > 0L) {
                    # Order group 2 markers by strongest negative effect first
                    g2_df <- dplyr::arrange(g2_df, .data$avg_log2FC, .data$p_val_adj)
                    as.vector(g2_df$gene)
                } else {
                    NULL
                }

                return(list(
                    all_genes = all_genes,
                    group_1 = genes_group1,
                    group_2 = genes_group2
                ))
            })

            output$markers_download_button <- shiny::downloadHandler(
                filename = function() {
                    "markers.csv"
                },
                content = function(file) {
                    mk_df <- markers_val()
                    shiny::req(mk_df, nrow(mk_df) > 0)
                    utils::write.csv(mk_df, file)
                }
            )

            shiny::observe({
                shiny::req(markers_val())
                shinyjs::show("markers_download_button")
            }) %>% shiny::bindEvent(markers_val())

            shiny::observe(compar_markers_info(session)) %>% shiny::bindEvent(input$info_markers, ignoreInit = TRUE)

            return(mk_genes)
        }
    )
}

server_comparison_markers_panels <- function(session, k_choices) {
    env <- get_session_env(session)
    input <- session$input
    av_choices <- shiny::reactive(names(env$metadata_unique_temp()))
    shiny::observe({
        available_choices <- av_choices()
        selected_choice <- available_choices[1]
        for (k in available_choices) {
            if (stringr::str_detect(k, "stable_[0-9]+_clusters")) {
                selected_choice <- k
                break
            }
        }

        shiny::updateSelectInput(
            session = session,
            inputId = "group_left-select_k_markers",
            choices = available_choices,
            selected = selected_choice
        )
    }) %>% shiny::bindEvent(env$metadata_unique_temp())

    shiny::observe({
        available_choices <- av_choices()
        shiny::req(input$"group_left-select_k_markers" %in% available_choices)

        if (is.na(suppressWarnings(as.numeric(input$"group_left-select_k_markers")))) {
            available_subgroups <- env$metadata_unique_temp()[[input$"group_left-select_k_markers"]]
        } else {
            available_subgroups <- seq_len(as.numeric(input$"group_left-select_k_markers"))
        }

        shinyWidgets::updatePickerInput(
            session = session,
            inputId = "group_left-select_clusters_markers",
            choices = available_subgroups,
            selected = available_subgroups[1]
        )

        shiny::updateSelectInput(
            session = session,
            inputId = "group_right-select_k_markers",
            choices = available_choices,
            selected = input$"group_left-select_k_markers"
        )
    }) %>% shiny::bindEvent(input$"group_left-select_k_markers")


    shiny::observe({
        available_choices <- av_choices()
        shiny::req(input$"group_right-select_k_markers" %in% available_choices)

        if (is.na(suppressWarnings(as.numeric(input$"group_right-select_k_markers")))) {
            available_subgroups <- env$metadata_unique_temp()[[input$"group_right-select_k_markers"]]
        } else {
            available_subgroups <- seq_len(as.numeric(input$"group_right-select_k_markers"))
        }

        if (input$"group_left-select_k_markers" == input$"group_right-select_k_markers") {
            selected_groups <- available_subgroups[!(available_subgroups %in% input$"group_left-select_clusters_markers")]
        } else {
            selected_groups <- available_subgroups[1]
        }

        shinyWidgets::updatePickerInput(
            session = session,
            inputId = "group_right-select_clusters_markers",
            choices = available_subgroups,
            selected = selected_groups
        )
    })

    shiny::observe({
        available_choices <- av_choices()
        shiny::updateSelectInput(
            session = session,
            inputId = "group_right-select_k_markers",
            choices = available_choices,
            selected = input$"group_left-select_k_markers"
        )
    }) %>% shiny::bindEvent(input$"group_left-select_clusters_markers")
}

server_comparison_metadata_panel <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            plt_height <- shiny::reactive(
                floor(min(env$height_ratio * env$dimension()[2], env$dimension()[1] * 0.43))
            )
            changed_metadata <- shiny::reactiveVal(FALSE)

            shiny::observe({
                shiny::req(input$metadata_subset)
                mtd_names <- env$metadata_unique_temp()[[input$metadata_subset]]

                shiny::updateSelectizeInput(
                    session,
                    inputId = "metadata_groups_subset",
                    choices = mtd_names,
                    selected = mtd_names
                )

                changed_metadata(TRUE)
            }) %>% shiny::bindEvent(input$metadata_subset)

            metadata_mask <- shiny::reactive({
                shiny::req(input$metadata_groups_subset, input$metadata_subset, cancelOutput = TRUE)
                mtd_df <- env$metadata_temp()
                mtd_unique <- env$metadata_unique_temp()
                shiny::req(
                    !is.null(mtd_df),
                    input$metadata_subset %in% colnames(mtd_df),
                    cancelOutput = TRUE
                )
                all_unique_values <- mtd_unique[[input$metadata_subset]]

                if (changed_metadata()) {
                    shiny::req(
                        all(input$metadata_groups_subset %in% all_unique_values),
                        cancelOutput = TRUE
                    )

                    changed_metadata(FALSE)
                }

                mtd_df[[input$metadata_subset]] %in% input$metadata_groups_subset
            })

            metadata_legend_height <- shiny::reactiveVal(0)

            plot_data <- shiny::reactive({
                shiny::req(input$metadata)
                mtd_df <- env$metadata_temp()
                mtd_unique <- env$metadata_unique_temp()
                embedding <- get_comparisons_umap(env)
                shiny::req(
                    !is.null(mtd_df),
                    input$metadata %in% colnames(mtd_df),
                    cancelOutput = TRUE
                )
                shiny::validate(
                    shiny::need(
                        !is.null(embedding) && is.matrix(embedding) && ncol(embedding) >= 2L && all(is.finite(embedding[, 1:2])),
                        "A valid 2D UMAP embedding is required for this plot."
                    )
                )

                unique_values <- mtd_unique[[input$metadata]]
                color_values <- if (is.null(unique_values)) NULL else get_discrete_colours(length(unique_values), env)
                color_info <- mtd_df[[input$metadata]]

                list(
                    unique_values = unique_values,
                    color_values = color_values,
                    color_info = color_info,
                    embedding = embedding
                )
            })

            output$umap_metadata <- shiny::renderPlot(
                height = function() {
                    plt_height()
                },
                width = function() {
                    plt_height()
                },
                {
                    mask <- metadata_mask()
                    pd <- plot_data()
                    shiny::req(mask, pd, input$metadata_groups_subset, cancelOutput = TRUE)
                    input$metadata_subset
                    input$metadata_pt_size
                    input$metadata_axis_size
                    input$metadata_axis_titles_only
                    input$metadata_text_size
                    input$metadata_labels
                    input$metadata_pt_type
                    input$metadata_pt_order
                    input$metadata_legend_size
                    plt_height()

                    shiny::isolate({
                        if (is.null(pd$unique_values)) {
                            old_par <- graphics::par(mai = c(0.1, 0, 0.1, 0))
                            text_height <- graphics::strheight("TE\nXT\n", units = "inches", cex = input$metadata_legend_size)
                        } else {
                            old_par <- graphics::par(mar = c(0, 0, 0, 0))
                            predicted_width <- graphics::strwidth(c(" ", pd$unique_values), units = "inches", cex = input$metadata_legend_size) * ppi
                            space_width <- predicted_width[1]
                            predicted_width <- predicted_width[2:length(predicted_width)]

                            number_columns <- min(
                                max(
                                    plt_height() %/% (6 * space_width + max(predicted_width)),
                                    1
                                ),
                                length(pd$unique_values)
                            )
                            number_rows <- ceiling(length(pd$unique_values) / number_columns)

                            text_height <- graphics::strheight(
                                paste(
                                    rep("TEXT", number_rows + 1),
                                    collapse = "\n"
                                ),
                                units = "inches",
                                cex = input$metadata_legend_size
                            )
                        }
                        graphics::par(old_par)
                        metadata_legend_height(text_height * ppi * 1.5)

                        group_ordering <- order(match(pd$color_info, input$metadata_groups_subset))
                        embedding <- pd$embedding[group_ordering, , drop = FALSE]
                        color_info <- pd$color_info[group_ordering]
                        cell_mask <- mask[group_ordering]

                        color_plot2(
                            embedding = embedding,
                            color_info = color_info,
                            color_values = pd$color_values,
                            unique_values = pd$unique_values,
                            plt_height = plt_height(),
                            plt_width = plt_height(),
                            display_legend = FALSE,
                            pch = ifelse(input$metadata_pt_type == "Pixel", ".", 19),
                            pt_size = input$metadata_pt_size,
                            sort_cells = input$metadata_pt_order,
                            text_size = input$metadata_text_size,
                            axis_size = input$metadata_axis_size,
                            axis_titles_only = input$metadata_axis_titles_only,
                            labels = input$metadata_labels,
                            cell_mask = cell_mask
                        )
                    })
                }
            )

            shiny::observe({
                shiny::req(input$metadata, metadata_legend_height() > 0)
                output$umap_metadata_legend <- shiny::renderPlot(
                    height = function() {
                        metadata_legend_height()
                    },
                    width = function() {
                        plt_height()
                    },
                    {
                        mask <- metadata_mask()
                        pd <- plot_data()
                        shiny::req(mask, pd, input$metadata_groups_subset, cancelOutput = TRUE)
                        plt_height()
                        input$select_groups
                        input$metadata_legend_size
                        input$metadata_nvalues_cont
                        nvalues_cont <- max(2, as.integer(input$metadata_nvalues_cont))

                        shiny::isolate({
                            if (!is.null(pd$unique_values)) {
                                unique_values <- unique(pd$color_info[mask])
                                unique_values <- pd$unique_values[pd$unique_values %in% unique_values]
                                color_values <- pd$color_values[which(pd$unique_values %in% unique_values)]
                            } else {
                                color_values <- NULL
                                unique_values <- NULL
                            }

                            only_legend_plot(
                                unique_values = unique_values,
                                color_values = color_values,
                                color_info = pd$color_info,
                                plt_width = plt_height(),
                                text_size = input$metadata_legend_size,
                                n_values_cont = nvalues_cont
                            )
                        })
                    }
                )
            })

            output$download_metadata <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_metadata, ".", tolower(input$filetype_metadata))
                },
                content = function(file) {
                    pd <- plot_data()
                    mask <- metadata_mask()
                    shiny::req(pd, mask, input$metadata, input$width_metadata, input$height_metadata)
                    nvalues_cont <- max(2, as.integer(input$metadata_nvalues_cont))

                    ggplot_obj <- color_ggplot(
                        embedding = pd$embedding,
                        color_info = pd$color_info,
                        sort_cells = input$metadata_pt_order,
                        cell_mask = mask,
                        legend_text_size = input$metadata_legend_size * 20,
                        axis_text_size = input$metadata_axis_size * 20,
                        axis_titles_only = input$metadata_axis_titles_only,
                        text_size = input$metadata_text_size * 6,
                        labels = input$metadata_labels,
                        pt_size = input$metadata_pt_size,
                        nvalues_cont = nvalues_cont
                    ) + ggplot2::ggtitle(input$metadata)

                    if (!is.null(pd$unique_values)) {
                        color_vector <- pd$color_values
                        names(color_vector) <- pd$unique_values
                        ggplot_obj <- ggplot_obj +
                            ggplot2::scale_colour_manual(values = color_vector) +
                            ggplot2::guides(color = ggplot2::guide_legend(
                                override.aes = list(
                                    size = input$metadata_pt_size * 15,
                                    shape = 15
                                )
                            ))
                    } else {
                        breaks <- continuous_legend_breaks(
                            values = pd$color_info,
                            nvalues_cont = nvalues_cont
                        )
                        ggplot_obj <- ggplot_obj +
                            # ggplot2::scale_colour_gradientn(colours = viridis::viridis(50)) +
                            ggplot2::scale_colour_gradientn(colours = paletteer::paletteer_c("viridis::viridis", 50), breaks = breaks) +
                            ggplot2::guides(colour = ggplot2::guide_colourbar(barwidth = grid::unit(input$width_metadata * 3 / 4, "inches")))
                    }

                    if (input$raster_metadata == "Yes") {
                        ggplot_obj <- rasterise_plot(ggplot_obj, dpi = 900)
                    }

                    ggplot2::ggsave(
                        filename = file,
                        plot = ggplot_obj,
                        height = input$height_metadata,
                        width = input$width_metadata
                    )
                }
            )
        }
    )
}

server_comparison_gene_panel <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            gene_legend_height <- shiny::reactiveVal(0)
            shiny::observe({
                name_genes <- input$gene_expr
                ngenes <- length(name_genes)
                name_genes <- name_genes[seq_len(min(ngenes, 3))]

                shiny::updateTextInput(
                    session,
                    "filename_gene",
                    value = paste0(name_genes, collapse = "_")
                )
            }) %>% shiny::bindEvent(input$gene_expr)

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

            changed_metadata <- shiny::reactiveVal(FALSE)

            shiny::observe({
                shiny::req(input$metadata_subset)

                mtd_names <- env$metadata_unique_temp()[[input$metadata_subset]]

                shinyWidgets::updatePickerInput(
                    session,
                    inputId = "metadata_groups_subset",
                    choices = mtd_names,
                    selected = mtd_names
                )

                changed_metadata(TRUE)
            }) %>% shiny::bindEvent(input$metadata_subset)

            shiny::observe({
                shiny::updateNumericInput(session,
                    inputId = "expr_threshold",
                    max = round(max_level_expr(), 3)
                )

                shiny::updateNumericInput(
                    session,
                    inputId = "relaxation",
                    max = length(input$gene_expr) - 1
                )

                if (length(input$gene_expr) > 1) {
                    shinyjs::show("relaxation")
                    shinyjs::show("download_gene_all_container")
                } else {
                    shinyjs::hide("relaxation")
                    shinyjs::hide("download_gene_all_container")
                }
            }) %>% shiny::bindEvent(input$gene_expr)

            metadata_mask_gene <- shiny::reactive({
                shiny::req(input$metadata_groups_subset, input$metadata_subset, cancelOutput = TRUE)
                mtd_df <- env$metadata_temp()
                mtd_unique <- env$metadata_unique_temp()
                shiny::req(
                    !is.null(mtd_df),
                    input$metadata_subset %in% colnames(mtd_df),
                    cancelOutput = TRUE
                )
                all_unique_values <- mtd_unique[[input$metadata_subset]]

                if (changed_metadata()) {
                    shiny::req(
                        all(input$metadata_groups_subset %in% all_unique_values),
                        cancelOutput = TRUE
                    )

                    changed_metadata(FALSE)
                }

                mtd_df[[input$metadata_subset]] %in% input$metadata_groups_subset
            })

            plt_height <- shiny::reactive(
                floor(min(env$height_ratio * env$dimension()[2], env$dimension()[1] * 0.43))
            )

            output$umap_gene <- shiny::renderPlot(
                height = function() {
                    plt_height()
                },
                width = function() {
                    plt_height()
                },
                {
                    shiny::req(input$gene_expr, input$metadata_groups_subset, cancelOutput = TRUE)
                    metadata_mask <- metadata_mask_gene()
                    umap_emb <- get_comparisons_umap(env)
                    shiny::validate(
                        shiny::need(
                            !is.null(umap_emb) && is.matrix(umap_emb) && ncol(umap_emb) >= 2L && all(is.finite(umap_emb[, 1:2])),
                            "A valid 2D UMAP embedding is required for this plot."
                        )
                    )
                    plt_height()
                    relaxation <- input$relaxation
                    expr_threshold <- input$expr_threshold
                    input$gene_pt_type
                    input$gene_legend_size
                    input$gene_axis_size
                    input$gene_axis_titles_only
                    input$gene_pt_size
                    input$gene_pt_order
                    input$metadata_groups_subset
                    value_cap <- if (input$gene_cap) c(0, input$gene_value_cap) else NULL

                    shiny::isolate({
                        if (is.na(expr_threshold) || is.null(expr_threshold)) {
                            expr_threshold <- 0
                        }

                        if (is.na(relaxation) || is.null(relaxation)) {
                            relaxation <- 0
                        }

                        unique_values <- NULL
                        used_matrix <- expr_matrix()
                        color_values <- function(n) {
                            grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                        }
                        if (length(input$gene_expr) > 1) {
                            unique_values <- c("other", "cells above threshold")
                            color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                            used_matrix <- matrixStats::colSums2(used_matrix > expr_threshold) >= (length(input$gene_expr) - relaxation)
                        } else if (expr_threshold > 0) {
                            unique_values <- c("other", "cells above threshold")
                            color_values <- c("FALSE" = "lightgray", "TRUE" = "red")
                            used_matrix <- used_matrix > expr_threshold
                        }

                        old_par <- graphics::par(mai = c(0.1, 0, 0.1, 0))
                        text_height <- graphics::strheight("TE\nXT\n", units = "inches", cex = input$gene_legend_size)
                        graphics::par(old_par)
                        gene_legend_height(text_height * ppi)

                        color_plot2(
                            embedding = umap_emb,
                            color_info = used_matrix,
                            plt_height = plt_height(),
                            plt_width = plt_height(),
                            display_legend = FALSE,
                            cell_mask = metadata_mask,
                            unique_values = unique_values,
                            value_cap = value_cap,
                            color_values = color_values,
                            pch = ifelse(input$gene_pt_type == "Pixel", ".", 19),
                            pt_size = input$gene_pt_size,
                            axis_size = input$gene_axis_size,
                            axis_titles_only = input$gene_axis_titles_only,
                            sort_cells = input$gene_pt_order,
                            legend_text_size = input$gene_legend_size,
                            text_size = input$gene_legend_size
                        )
                    })
                }
            )

            shiny::observe({
                shiny::req(input$gene_expr, gene_legend_height() > 0)
                output$umap_gene_legend <- shiny::renderPlot(
                    height = function() {
                        gene_legend_height()
                    },
                    width = function() {
                        plt_height()
                    },
                    {
                        shiny::req(input$metadata_groups_subset, cancelOutput = TRUE)
                        metadata_mask <- metadata_mask_gene()
                        plt_height()
                        input$select_groups
                        expr_threshold <- input$expr_threshold
                        relaxation <- input$relaxation
                        input$gene_expr
                        input$gene_legend_size
                        input$gene_nvalues_cont
                        if (input$gene_cap) {
                            value_cap <- c(0, input$gene_value_cap)
                        } else {
                            value_cap <- NULL
                        }
                        input$metadata_groups_subset
                        nvalues_cont <- max(2, as.integer(input$gene_nvalues_cont))

                        shiny::isolate({

                            if (is.na(expr_threshold) || is.null(expr_threshold)) {
                                expr_threshold <- 0
                            }

                            if (is.na(relaxation) || is.null(relaxation)) {
                                relaxation <- 0
                            }

                            unique_values <- NULL
                            used_matrix <- expr_matrix()
                            color_values <- function(n) {
                                grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                            }
                            if (length(input$gene_expr) > 1) {
                                unique_values <- c("other", "cells above threshold")
                                color_values <- c("#e3e3e3", "red")
                                used_matrix <- matrixStats::colSums2(used_matrix > expr_threshold) >= (length(input$gene_expr) - relaxation)
                            } else if (expr_threshold > 0) {
                                unique_values <- c("other", "cells above threshold")
                                color_values <- c("#e3e3e3", "red")
                                used_matrix <- used_matrix > expr_threshold
                            }


                            only_legend_plot(
                                unique_values = unique_values,
                                color_values = color_values,
                                color_info = used_matrix[metadata_mask],
                                plt_width = plt_height(),
                                value_cap = value_cap,
                                text_size = input$gene_legend_size,
                                n_values_cont = nvalues_cont
                            )
                        })
                    }
                )
            })

            output$download_gene <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_gene, ".", tolower(input$filetype_gene))
                },
                content = function(file) {
                    shiny::req(input$expr_threshold, input$gene_expr, input$width_gene, input$height_gene, expr_matrix())
                    metadata_mask <- metadata_mask_gene()
                    umap_emb <- get_comparisons_umap(env)
                    shiny::req(!is.null(umap_emb) && is.matrix(umap_emb) && ncol(umap_emb) >= 2L && all(is.finite(umap_emb[, 1:2])))

                    unique_values <- NULL
                    used_matrix <- expr_matrix()
                    color_values <- function(n) {
                        grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                    }
                    if (length(input$gene_expr) > 1) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("other" = "lightgray", "cells above threshold" = "red")
                        used_matrix <- factor(ifelse(matrixStats::colSums2(used_matrix > input$expr_threshold) >= (length(input$gene_expr) - input$relaxation), "cells above threshold", "other"), levels = unique_values)
                    } else if (input$expr_threshold > 0) {
                        unique_values <- c("other", "cells above threshold")
                        color_values <- c("other" = "lightgray", "cells above threshold" = "red")
                        used_matrix <- factor(ifelse(used_matrix > input$expr_threshold, "cells above threshold", "other"), levels = unique_values)
                    } else {
                        used_matrix <- as.numeric(used_matrix)
                    }


                    nvalues_cont <- max(2, as.integer(input$gene_nvalues_cont))
                    value_cap <- if(input$gene_cap) c(0, input$gene_value_cap) else NULL

                    ggplot_obj <- color_ggplot(
                        embedding = umap_emb,
                        color_info = used_matrix,
                        sort_cells = input$gene_pt_order,
                        cell_mask = metadata_mask,
                        colour_values = if (is.function(color_values)) color_values(50) else color_values,
                        pt_size = input$gene_pt_size,
                        axis_titles_only = input$gene_axis_titles_only,
                        value_cap = value_cap,
                        nvalues_cont = nvalues_cont
                    ) + ggplot2::ggtitle(paste(input$gene_expr, collapse = " ")) +
                        ggplot2::theme(
                            legend.position = "bottom",
                            legend.title = ggplot2::element_blank(),
                            legend.text = ggplot2::element_text(size = input$gene_legend_size * 20),
                            plot.title = ggplot2::element_text(hjust = 0.5, size = input$gene_axis_size * 20 * 1.5),
                            aspect.ratio = 1
                        )
                    
                    if (!input$gene_axis_titles_only) {
                        ggplot_obj <- ggplot_obj +
                            ggplot2::theme(
                                axis.text = ggplot2::element_text(size = input$gene_axis_size * 20),
                                axis.title = ggplot2::element_text(size = input$gene_axis_size * 20)
                            )
                    }

                    if (length(input$gene_expr) > 1 || input$expr_threshold > 0) {
                        ggplot_obj <- ggplot_obj + ggplot2::scale_colour_manual(values = color_values) +
                            ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = input$gene_pt_size * 5, shape = 15)))
                    } else {
                        ggplot_obj <- ggplot_obj +
                            ggplot2::guides(colour = ggplot2::guide_colourbar(barwidth = grid::unit(input$width_gene * 3 / 4, "inches")))
                    }

                    if (input$raster_gene == "Yes") {
                        ggplot_obj <- rasterise_plot(ggplot_obj, dpi = 300)
                    }

                    ggplot2::ggsave(
                        filename = file,
                        plot = ggplot_obj,
                        height = input$height_gene,
                        width = input$width_gene
                    )
                }
            )

            output$download_gene_all <- shiny::downloadHandler(
                filename = function() {
                    base_name <- trimws(input$filename_gene)
                    if (is.null(base_name) || base_name == "") {
                        base_name <- "gene"
                    }
                    paste0(base_name, "_all.zip")
                },
                contentType = "application/zip",
                content = function(file) {
                    shiny::req(length(input$gene_expr) > 1, input$expr_threshold, input$width_gene, input$height_gene)

                    metadata_mask <- metadata_mask_gene()
                    umap_emb <- get_comparisons_umap(env)
                    shiny::req(!is.null(umap_emb) && is.matrix(umap_emb) && ncol(umap_emb) >= 2L && all(is.finite(umap_emb[, 1:2])))
                    value_cap <- if (input$gene_cap) c(0, input$gene_value_cap) else NULL

                    fetch_single_gene_matrix <- function(gene_name) {
                        if ("genes" %in% names(env)) {
                            index_gene <- env$genes[gene_name]
                            index_gene <- index_gene[!is.na(index_gene)]
                            shiny::req(length(index_gene) > 0)
                            return(rhdf5::h5read("expression.h5", "expression_matrix", index = list(index_gene, NULL)))
                        }

                        rows <- list()
                        index_interest <- env$genes_of_interest[gene_name]
                        index_interest <- index_interest[!is.na(index_interest)]
                        if (length(index_interest) > 0) {
                            rows[[length(rows) + 1]] <- rhdf5::h5read("expression.h5", "matrix_of_interest", index = list(index_interest, NULL))
                        }

                        index_others <- env$genes_others[gene_name]
                        index_others <- index_others[!is.na(index_others)]
                        if (length(index_others) > 0) {
                            rows[[length(rows) + 1]] <- rhdf5::h5read("expression.h5", "matrix_others", index = list(index_others, NULL))
                        }

                        shiny::req(length(rows) > 0)
                        do.call(rbind, rows)
                    }

                    build_single_gene_plot <- function(gene_name) {
                        used_matrix <- fetch_single_gene_matrix(gene_name)
                        color_values <- function(n) {
                            grDevices::colorRampPalette(c("grey85", paletteer::paletteer_d("RColorBrewer::OrRd")))(n)
                        }

                        if (input$expr_threshold > 0) {
                            color_values <- c("other" = "lightgray", "cells above threshold" = "red")
                            used_matrix <- factor(ifelse(used_matrix > input$expr_threshold, "cells above threshold", "other"))
                        } else {
                            used_matrix <- as.numeric(used_matrix)
                        }

                        nvalues_cont <- max(2, as.integer(input$gene_nvalues_cont))
                        colour_values_input <- if (is.function(color_values)) color_values(50) else color_values

                        ggplot_obj <- color_ggplot(
                            embedding = umap_emb,
                            color_info = used_matrix,
                            sort_cells = input$gene_pt_order,
                            cell_mask = metadata_mask,
                            colour_values = colour_values_input,
                            pt_size = input$gene_pt_size,
                            axis_titles_only = input$gene_axis_titles_only,
                            value_cap = value_cap,
                            nvalues_cont = nvalues_cont
                        ) + ggplot2::ggtitle(gene_name) +
                            ggplot2::theme(
                                legend.position = "bottom",
                                legend.title = ggplot2::element_blank(),
                                legend.text = ggplot2::element_text(size = input$gene_legend_size * 20),
                                plot.title = ggplot2::element_text(hjust = 0.5, size = input$gene_axis_size * 20 * 1.5),
                                aspect.ratio = 1
                            )

                        if (!input$gene_axis_titles_only) {
                            ggplot_obj <- ggplot_obj +
                                ggplot2::theme(
                                    axis.text = ggplot2::element_text(size = input$gene_axis_size * 20),
                                    axis.title = ggplot2::element_text(size = input$gene_axis_size * 20)
                                )
                        }

                        if (input$expr_threshold > 0) {
                            ggplot_obj <- ggplot_obj + ggplot2::scale_colour_manual(values = color_values)
                        } else {
                            ggplot_obj <- ggplot_obj +
                                ggplot2::guides(colour = ggplot2::guide_colourbar(barwidth = grid::unit(input$width_gene * 3 / 4, "inches")))
                        }

                        if (input$raster_gene == "Yes") {
                            ggplot_obj <- rasterise_plot(ggplot_obj, dpi = 300)
                        }

                        ggplot_obj
                    }

                    tmp_dir <- tempfile(pattern = "gene_plots_")
                    dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
                    on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

                    pdf_files <- vapply(input$gene_expr, FUN.VALUE = character(1), FUN = function(gene_name) {
                        safe_gene <- gsub("[^A-Za-z0-9._-]", "_", gene_name)
                        output_file <- file.path(tmp_dir, paste0(safe_gene, ".pdf"))

                        ggplot2::ggsave(
                            filename = output_file,
                            plot = build_single_gene_plot(gene_name),
                            height = input$height_gene,
                            width = input$width_gene,
                            device = "pdf"
                        )

                        output_file
                    })

                    zip_cmd <- Sys.which("zip")
                    if (requireNamespace("zip", quietly = TRUE)) {
                        zip::zipr(
                            zipfile = file,
                            files = basename(pdf_files),
                            root = tmp_dir,
                            recurse = FALSE,
                            include_directories = FALSE
                        )
                    } else if (nzchar(zip_cmd)) {
                        utils::zip(zipfile = file, files = pdf_files, flags = "-j", zip = zip_cmd)
                    } else {
                        stop(
                            "Cannot create ZIP archive: neither the 'zip' R package nor a system 'zip' executable is available.",
                            call. = FALSE
                        )
                    }
                }
            )
        }
    )
}

server_comparison_metadata_table_barplot <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            shiny::observe({
                k_choices <- names(env$metadata_unique_temp())
                selected_choice <- k_choices[1]
                for (available_choices in k_choices) {
                    if (startsWith(available_choices, "stable_")) {
                        selected_choice <- available_choices
                        break
                    }
                }

                shiny::updateSelectInput(
                    session = session,
                    inputId = "jsi_k_1",
                    choices = k_choices,
                    selected = selected_choice
                )

                shiny::updateSelectInput(
                    session = session,
                    inputId = "jsi_k_2",
                    choices = k_choices,
                    selected = selected_choice
                )
            }) %>% shiny::bindEvent(env$metadata_unique_temp())

            shiny::observe({
                temp_df <- env$metadata_unique_temp()
                chosen_k1 <- input$jsi_k_1
                chosen_k2 <- input$jsi_k_2
                shiny::req(chosen_k1, chosen_k2, chosen_k1 %in% names(temp_df), chosen_k2 %in% names(temp_df))

                mtd_names <- temp_df[[chosen_k1]]
                shinyWidgets::updatePickerInput(
                    session,
                    inputId = "subgroup1",
                    choices = mtd_names,
                    selected = mtd_names
                )

                mtd_names <- temp_df[[chosen_k2]]
                shinyWidgets::updatePickerInput(
                    session,
                    inputId = "subgroup2",
                    choices = mtd_names,
                    selected = mtd_names
                )
            })

            plt_height <- shiny::reactive(
                floor(env$height_ratio * env$dimension()[2])
            )

            metadata_contingency <- shiny::reactive({
                sbgrp1 <- input$subgroup1
                sbgrp2 <- input$subgroup2

                temp_df <- env$metadata_temp()
                chosen_k1 <- input$jsi_k_1
                chosen_k2 <- input$jsi_k_2

                shiny::req(chosen_k1, chosen_k2, chosen_k1 %in% colnames(temp_df), chosen_k2 %in% colnames(temp_df))
                v1 <- temp_df[[chosen_k1]]
                v2 <- temp_df[[chosen_k2]]
                lv1 <- sort(unique(as.character(v1[!is.na(v1)])))
                lv2 <- sort(unique(as.character(v2[!is.na(v2)])))
                u_temp <- env$metadata_unique_temp()
                if (!is.null(u_temp[[chosen_k1]])) {
                    lv1 <- unique(c(as.character(u_temp[[chosen_k1]]), lv1))
                }
                if (!is.null(u_temp[[chosen_k2]])) {
                    lv2 <- unique(c(as.character(u_temp[[chosen_k2]]), lv2))
                }
                shiny::req(length(lv1) > 0L, length(lv2) > 0L)
                f1 <- factor(as.character(v1), levels = lv1)
                f2 <- factor(as.character(v2), levels = lv2)
                cont_table <- unclass(table(f1, f2, useNA = "no"))
                dimnames(cont_table) <- list(lv1, lv2)
                sbgrp1_chr <- as.character(sbgrp1)
                sbgrp2_chr <- as.character(sbgrp2)
                shiny::req(
                    length(sbgrp1_chr) > 0L,
                    length(sbgrp2_chr) > 0L,
                    all(sbgrp1_chr %in% rownames(cont_table)),
                    all(sbgrp2_chr %in% colnames(cont_table))
                )

                row_counts_all <- stats::setNames(as.numeric(tabulate(f1, nbins = length(lv1))), lv1)
                col_counts_all <- stats::setNames(as.numeric(tabulate(f2, nbins = length(lv2))), lv2)
                full_row_totals <- row_counts_all[sbgrp1_chr]
                full_col_totals <- col_counts_all[sbgrp2_chr]
                sub_table <- cont_table[sbgrp1_chr, sbgrp2_chr, drop = FALSE]
                attr(sub_table, "full_row_totals") <- full_row_totals
                attr(sub_table, "full_col_totals") <- full_col_totals
                return(sub_table)
            })

            barcode_heatmap <- shiny::reactive({
                shiny::req(input$jsi_k_1, input$jsi_k_2)
                htmp_type <- input$heatmap_type
                mtd_cont <- metadata_contingency()
                shiny::req(mtd_cont)

                shiny::isolate({
                    if (htmp_type == "JSI") {
                        cluster_sizes1 <- attr(mtd_cont, "full_row_totals")
                        cluster_sizes2 <- attr(mtd_cont, "full_col_totals")
                        if (is.null(cluster_sizes1)) cluster_sizes1 <- rowSums(mtd_cont)
                        if (is.null(cluster_sizes2)) cluster_sizes2 <- colSums(mtd_cont)

                        for (i in seq_along(cluster_sizes1)) {
                            for (j in seq_along(cluster_sizes2)) {
                                union_size <- cluster_sizes1[i] + cluster_sizes2[j] - mtd_cont[i, j]
                                if (union_size == 0) {
                                    mtd_cont[i, j] <- 0
                                } else {
                                    mtd_cont[i, j] <- mtd_cont[i, j] / union_size
                                }
                            }
                        }
                        mtd_cont <- round(mtd_cont, 2)
                    }

                    df_mat <- melt_matrix(mtd_cont, preserve_dimnames = TRUE)

                    ggplot2::ggplot(df_mat, ggplot2::aes(as.factor(.data$Var1), as.factor(.data$Var2))) +
                        ggplot2::geom_tile(ggplot2::aes(fill = .data$value)) +
                        ggplot2::geom_text(ggplot2::aes(label = .data$value)) +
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
                        ggplot2::xlab(input$jsi_k_1) +
                        ggplot2::ylab(input$jsi_k_2) +
                        ggplot2::labs(fill = htmp_type)
                })
            })

            bar_plot <- shiny::reactive({
                mtd_cont <- metadata_contingency()

                shiny::req(is.matrix(mtd_cont))
                flip_axis <- input$flip_axis
                info_type <- input$barplot_value
                text_size <- input$text_size
                legend_text_size <- input$legend_text_size

                shiny::isolate({
                    # create the stacking effect
                    pileup_list <- rep(0, nrow(mtd_cont))
                    copy_mtd_cont <- mtd_cont

                    if (info_type == "Percentage") {
                        for (i in seq_len(nrow(mtd_cont))) {
                            mtd_cont[i, ] <- mtd_cont[i, ] / sum(mtd_cont[i, ]) * 100
                        }
                    }

                    for (i in seq_len(nrow(mtd_cont))) {
                        for (j in seq_len(ncol(mtd_cont))) {
                            copy_mtd_cont[i, j] <- mtd_cont[i, j] + pileup_list[i]
                            pileup_list[i] <- pileup_list[i] + mtd_cont[i, j]
                        }
                    }
                    copy_df_mat <- melt_matrix(mtd_cont, preserve_dimnames = TRUE)
                    df_mat <- melt_matrix(copy_mtd_cont, preserve_dimnames = TRUE)
                    df_mat$original_value <- copy_df_mat$value
                    df_mat <- df_mat %>% dplyr::filter(.data$original_value > 0)
                    df_mat$Var1 <- factor(df_mat$Var1, levels = rownames(mtd_cont))
                    df_mat$Var2 <- factor(df_mat$Var2, levels = colnames(mtd_cont))

                    unique_values <- env$metadata_unique_temp()
                    unique_values_order <- match(colnames(mtd_cont), unique_values[[input$jsi_k_2]])

                    unique_colours <- get_discrete_colours(length(unique_values[[input$jsi_k_2]]), env)
                    unique_colours <- unique_colours[unique_values_order]
                    names(unique_colours) <- colnames(mtd_cont)

                    gplot_obj <- ggplot2::ggplot(df_mat, ggplot2::aes(x = as.factor(.data$Var1), y = .data$original_value, fill = as.factor(.data$Var2))) +
                        ggplot2::geom_bar(stat = "identity") +
                        ggplot2::scale_fill_manual(values = unique_colours, name = input$jsi_k_2) +
                        ggplot2::theme(
                            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 0.5, size = text_size, face = "bold"),
                            axis.text.y = ggplot2::element_text(size = text_size, face = "bold"),
                            axis.title = ggplot2::element_text(size = text_size * 1.2, face = "bold"),
                            axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 20, l = 30)),
                            axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 20, b = 30)),
                            legend.text = ggplot2::element_text(size = legend_text_size),
                            legend.title = ggplot2::element_text(size = legend_text_size)
                        ) +
                        ggplot2::xlab(input$jsi_k_1) +
                        ggplot2::ylab(paste("Cell", info_type))

                    if (flip_axis) {
                        gplot_obj <- gplot_obj + ggplot2::coord_flip()
                    }

                    return(gplot_obj)
                })
            })

            output$barcode_heatmap <- shiny::renderPlot(
                {
                    if (is.null(input$jsi_k_1) | is.null(input$jsi_k_2)) {
                        return(ggplot2::ggplot() +
                            ggplot2::theme_void())
                    } else {
                        barcode_heatmap()
                    }
                },
                height = function() plt_height()
            )

            output$barplot <- shiny::renderPlot(
                {
                    if (is.null(input$jsi_k_1) | is.null(input$jsi_k_2)) {
                        return(ggplot2::ggplot() +
                            ggplot2::theme_void())
                    } else {
                        bar_plot()
                    }
                },
                height = function() plt_height()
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
                    gplot_obj <- barcode_heatmap()
                    if (identical(input$raster_heatmap, "Yes")) {
                        gplot_obj <- rasterise_plot(gplot_obj, dpi = 900)
                    }

                    ggplot2::ggsave(file, gplot_obj,
                        width = input$width_heatmap,
                        height = input$height_heatmap,
                        units = "in",
                        limitsize = FALSE
                    )
                }
            )

            output$download_barplot <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_barplot, ".", tolower(input$filetype_barplot))
                },
                content = function(file) {
                    gplot_obj <- bar_plot()
                    shiny::req(gplot_obj)

                    if (input$raster_barplot == "Yes") {
                        gplot_obj <- rasterise_plot(gplot_obj, dpi = 300)
                    }

                    ggplot2::ggsave(
                        filename = file,
                        plot = gplot_obj,
                        height = input$height_barplot,
                        width = input$width_barplot
                    )
                }
            )

            shiny::observe(compar_metadata_comparison_info(session)) %>% shiny::bindEvent(input$info_heatmap_metadata, ignoreInit = TRUE)
        }
    )
}

server_comparison_violin_gene <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            changed_metadata <- shiny::reactiveVal(FALSE)

            shiny::observe({
                shiny::req(input$metadata_subset)

                mtd_names <- env$metadata_unique_temp()[[input$metadata_subset]]

                shinyWidgets::updatePickerInput(
                    session,
                    inputId = "metadata_groups_subset",
                    choices = mtd_names,
                    selected = mtd_names
                )

                changed_metadata(TRUE)
            }) %>% shiny::bindEvent(input$metadata_subset)

            metadata_mask <- shiny::reactive({
                shiny::req(input$metadata_groups_subset, input$metadata_subset, cancelOutput = TRUE)
                mtd_df <- env$metadata_temp()
                mtd_unique <- env$metadata_unique_temp()
                shiny::req(
                    !is.null(mtd_df),
                    input$metadata_subset %in% colnames(mtd_df),
                    cancelOutput = TRUE
                )
                all_unique_values <- mtd_unique[[input$metadata_subset]]

                if (changed_metadata()) {
                    shiny::req(
                        all(input$metadata_groups_subset %in% all_unique_values),
                        cancelOutput = TRUE
                    )

                    changed_metadata(FALSE)
                }

                mtd_df[[input$metadata_subset]] %in% input$metadata_groups_subset
            })


            distr_val <- shiny::reactive({
                shiny::req(input$gene_expr, length(input$gene_expr) == 1, cancelOutput = TRUE)

                is_continuous <- (!(input$gene_expr %in% names(env$metadata_unique_temp())) && (input$gene_expr %in% colnames(env$metadata_temp())))

                if (is_continuous) {
                    return(env$metadata_temp()[[input$gene_expr]])
                }

                if ("genes" %in% names(env)) {
                    index_gene <- env$genes[input$gene_expr]
                    return(rhdf5::h5read("expression.h5", "expression_matrix", index = list(index_gene, NULL))[1, ])
                }

                # for backward-compatibility purposes
                index_interest <- env$genes_of_interest[input$gene_expr]
                index_others <- env$genes_others[input$gene_expr]

                if (is.na(index_interest)) {
                    return(rhdf5::h5read("expression.h5", "matrix_others", index = list(index_others, NULL))[1, ])
                }
                return(rhdf5::h5read("expression.h5", "matrix_of_interest", index = list(index_interest, NULL))[1, ])
            })

            metadata_split_info <- shiny::reactive({
                metadata_split <- input$metadata_split
                shiny::req(metadata_split, metadata_split %in% names(env$metadata_unique_temp()), cancelOutput = TRUE)

                return(list(
                    color_values = get_discrete_colours(length(env$metadata_unique_temp()[[metadata_split]]), env),
                    color_info = env$metadata_temp()[[metadata_split]],
                    unique_values = env$metadata_unique_temp()[[metadata_split]]
                ))
            })

            metadata_group_info <- shiny::reactive({
                metadata_group <- input$metadata_group
                shiny::req(metadata_group, metadata_group %in% names(env$metadata_unique_temp()), cancelOutput = TRUE)

                return(list(
                    color_values = get_discrete_colours(length(env$metadata_unique_temp()[[metadata_group]]), env),
                    color_info = env$metadata_temp()[[metadata_group]],
                    unique_values = env$metadata_unique_temp()[[metadata_group]]
                ))
            })

            shiny::observe({
                mtd_grp_info <- metadata_group_info()
                shiny::req(mtd_grp_info)
                unique_values <- mtd_grp_info$unique_values

                shiny::updateSelectInput(
                    session = session,
                    inputId = "stat_mtd_group",
                    choices = unique_values,
                    selected = unique_values[1]
                )
            })

            ggplot_object <- shiny::reactive({
                shiny::req(distr_val(), metadata_split_info(), metadata_group_info(), cancelOutput = TRUE)
                mtd_mask <- metadata_mask()
                graph_types <- input$graph_type
                if (is.null(graph_types)) {
                    graph_types <- "Violin"
                }
                boxplot_dodge <- input$boxplot_dodge

                is_ecc <- stringr::str_detect(input$gene_expr, "^ecc_[0-9]+_clusters")
                is_continuous <- (!is_ecc && !(input$gene_expr %in% names(env$metadata_unique_temp())) && (input$gene_expr %in% colnames(env$metadata_temp())))

                df <- data.frame(
                    gene_expr = distr_val(),
                    metadata_split = as.factor(metadata_split_info()$color_info),
                    metadata_group = as.factor(metadata_group_info()$color_info)
                )
                df$metadata_group <- droplevels(df$metadata_group)
                df$metadata_split <- droplevels(df$metadata_split)

                df <- df[mtd_mask, ]

                gplot_object <- ggplot2::ggplot(
                    df,
                    ggplot2::aes(x = .data$metadata_split, y = .data$gene_expr, fill = .data$metadata_group)
                ) +
                    ggplot2::scale_fill_manual(values = metadata_group_info()$color_values, name = input$metadata_group) +
                    ggplot2::theme(
                        axis.text = ggplot2::element_text(size = input$text_size),
                        axis.title = ggplot2::element_text(size = input$text_size)
                    ) +
                    ggplot2::ylab(paste0(ifelse(
                        is_ecc,
                        "ECC",
                        ifelse(
                            is_continuous,
                            input$gene_expr,
                            "Gene Expression"
                        )
                    ), ifelse(input$log_scale, " (log10 scale)", ""))) +
                    ggplot2::xlab(input$metadata_split)
                
                if (input$log_scale) {
                    gplot_object <- gplot_object + ggplot2::scale_y_log10()
                }

                # FIXME empty distribution cause shifts in violin plots and mismatch with the boxplots
                # TODO add violin plots for multiple genes
                if ("Violin" %in% graph_types) {
                    quantiles_draw <- c(0.25, 0.5, 0.75)
                    if ("Boxplot" %in% graph_types) {
                        quantiles_draw <- NULL
                    }
                    violin_layer <- if (utils::packageVersion("ggplot2") >= "4.0.0") {
                        if (is.null(quantiles_draw)) {
                            ggplot2::geom_violin(
                                width = input$boxplot_width,
                                position = ggplot2::position_dodge(width = boxplot_dodge)
                            )
                        } else {
                            ggplot2::geom_violin(
                                width = input$boxplot_width,
                                position = ggplot2::position_dodge(width = boxplot_dodge),
                                quantiles = quantiles_draw,
                                quantile.linetype = "solid"
                            )
                        }
                    } else {
                        ggplot2::geom_violin(
                            width = input$boxplot_width,
                            position = ggplot2::position_dodge(width = boxplot_dodge),
                            draw_quantiles = quantiles_draw
                        )
                    }
                    gplot_object <- gplot_object + violin_layer
                }

                if ("Boxplot" %in% graph_types) {
                    gplot_object <- gplot_object + ggplot2::geom_boxplot(
                        width = input$boxplot_width,
                        position = ggplot2::position_dodge(width = boxplot_dodge),
                        outlier.shape = NA
                    )
                }

                gplot_object
            })

            output$violin_gene <- shiny::renderPlot(
                {
                    shiny::req(ggplot_object(), cancelOutput = TRUE)
                    ggplot_object()
                },
                height = function() {
                    env$plt_height()
                }
            )

            output$download_violin <- shiny::downloadHandler(
                filename = function() {
                    paste0(input$filename_violin, ".", tolower(input$filetype_violin))
                },
                content = function(file) {
                    temp_object <- ggplot_object()
                    shiny::req(temp_object)

                    if (input$raster_violin == "Yes") {
                        temp_object <- rasterise_plot(temp_object, dpi = 300)
                    }

                    ggplot2::ggsave(
                        filename = file,
                        plot = temp_object + ggplot2::ggtitle(
                            glue::glue("Distribution of {input$gene_expr} - Split by {input$metadata_split}")
                        ),
                        height = input$height_violin,
                        width = input$width_violin
                    )
                }
            )

            output$stats <- shiny::renderTable(
                {
                    mtd_mask <- metadata_mask()
                    shiny::req(mtd_mask)
                    distr_vector <- distr_val()[mtd_mask]
                    mtd_split_info <- metadata_split_info()
                    mtd_split_info$color_info <- mtd_split_info$color_info[mtd_mask]
                    mtd_group_info <- metadata_group_info()
                    mtd_group_info$color_info <- mtd_group_info$color_info[mtd_mask]
                    selected_group <- input$stat_mtd_group
                    show_percentage <- input$type_percentage
                    shiny::req(
                        distr_vector,
                        mtd_split_info,
                        selected_group,
                        mtd_group_info,
                        selected_group %in% mtd_group_info$unique_values,
                        cancelOutput = TRUE
                    )

                    is_continuous <- (!(input$gene_expr %in% names(env$metadata_unique_temp())) && (input$gene_expr %in% colnames(env$metadata_temp())))

                    if (length(mtd_group_info$unique_values) > 1) {
                        mask <- mtd_group_info$color_info == selected_group
                        distr_vector <- distr_vector[mask]
                        mtd_split_info$color_info <- mtd_split_info$color_info[mask]
                    }

                    distr_stats <- stats::fivenum(distr_vector)
                    distance_breaks <- (distr_stats[5] - distr_stats[1]) / 4
                    break_points <- c(
                        distr_stats[1],
                        distr_stats[1] + distance_breaks,
                        distr_stats[1] + 2 * distance_breaks,
                        distr_stats[1] + 3 * distance_breaks,
                        distr_stats[5]
                    )

                    split_vals <- split(
                        distr_vector,
                        mtd_split_info$color_info
                    )
                    for (i in names(split_vals)) {
                        if (is.null(split_vals[[i]]) || length(split_vals[[i]]) == 0) {
                            split_vals[[i]] <- NULL
                        }
                    }

                    stats_df <- rbind(
                        data.frame(sapply(seq_along(split_vals), function(i) {
                            fvn <- stats::fivenum(split_vals[[i]])
                            c(fvn[1], fvn[2], fvn[3], mean(split_vals[[i]]), fvn[4], fvn[5])
                        })),
                        sapply(split_vals, length)
                    )

                    stats_df <- rbind(
                        stats_df,
                        sapply(seq_along(split_vals), function(x) { sum(split_vals[[x]] > 0)}),
                        sapply(seq_along(split_vals), function(x) { sum(split_vals[[x]] > stats_df[1, x])}),
                        sapply(seq_along(split_vals), function(x) { sum(split_vals[[x]] < stats_df[6, x])})
                    )

                    colnames(stats_df) <- names(split_vals)
                    rownames(stats_df) <- c("Min", "Q1", "Median", "Mean", "Q3", "Max", "# cells", "# cells above 0", "# cells above min", "# cells under max")

                    if (distance_breaks > 0) {
                        breaks_df <- sapply(split_vals, function(x) {
                            table(cut(x, breaks = break_points, include.lowest = TRUE))
                        })
                        if (is.null(dim(breaks_df))) {
                            breaks_df <- matrix(breaks_df, ncol = length(split_vals), dimnames = list(names(breaks_df), names(split_vals)))
                        }
                        final_df <- rbind(stats_df, breaks_df)
                    } else {
                        final_df <- stats_df
                    }
                    if (show_percentage == "Percentage (relative to the group)") {
                        for (i in seq(from = 7, to = nrow(final_df))) {
                            row_total <- sum(final_df[i, ])
                            final_df[i, ] <- if (row_total > 0) final_df[i, ] / row_total * 100 else 0
                            rownames(final_df)[i] <- paste0(rownames(final_df)[i], " (%)")
                        }
                    } else if (show_percentage != "Count") {
                        for (i in seq(from = 8, to = nrow(final_df))) {
                            final_df[i, ] <- final_df[i, ] / final_df[7, ] * 100
                            rownames(final_df)[i] <- paste0(rownames(final_df)[i], " (%)")
                        }
                    }

                    return(final_df)
                    
                },
                rownames = TRUE
            )

            shiny::observe(compar_violin_info(session)) %>% shiny::bindEvent(input$info_violin, ignoreInit = TRUE)
        }
    )
}

server_comparison_gene_heatmap <- function(id) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            changed_metadata <- shiny::reactiveVal(FALSE)

            shiny::observe({
                shiny::req(input$metadata_subset)

                mtd_names <- env$metadata_unique_temp()[[input$metadata_subset]]

                shinyWidgets::updatePickerInput(
                    session,
                    inputId = "metadata_groups_subset",
                    choices = mtd_names,
                    selected = mtd_names
                )

                changed_metadata(TRUE)
            }) %>% shiny::bindEvent(input$metadata_subset)

            shiny::observe({
                shiny::updateSliderInput(
                    session,
                    "tile_position",
                    value = -0.05 * length(input$gene_expr)
                )

                shiny::updateSliderInput(
                    session,
                    "tile_height",
                    value = 0.15 + 0.03 * length(input$gene_expr)
                )
            }) %>% shiny::bindEvent(input$gene_expr)
            
            metadata_mask <- shiny::reactive({
                shiny::req(input$metadata_groups_subset, input$metadata_subset, cancelOutput = TRUE)
                mtd_df <- env$metadata_temp()
                mtd_unique <- env$metadata_unique_temp()
                shiny::req(
                    !is.null(mtd_df),
                    input$metadata_subset %in% colnames(mtd_df),
                    cancelOutput = TRUE
                )
                all_unique_values <- mtd_unique[[input$metadata_subset]]

                if (changed_metadata()) {
                    shiny::req(
                        all(input$metadata_groups_subset %in% all_unique_values),
                        cancelOutput = TRUE
                    )

                    changed_metadata(FALSE)
                }

                mtd_df[[input$metadata_subset]] %in% input$metadata_groups_subset
            })

            heatmap_plot <- shiny::reactive({
                shiny::req(input$gene_expr, length(input$gene_expr) > 0, input$metadata, input$text_size, !is.na(input$scale), input$clipping_value, !is.na(input$show_numbers), input$plot_type, input$point_size, input$tile_position, input$tile_height, input$legend_spacing, input$lower_margin, cancelOutput = TRUE)
                mtd_mask <- metadata_mask()
                mtd_df <- env$metadata_temp()

                shiny::isolate({
                    if (is.null(mtd_df) || !(input$metadata %in% colnames(mtd_df))) {
                        return(NULL)
                    }
                    mtd_val <- as.factor(mtd_df[[input$metadata]][mtd_mask])
                    unique_vals <- levels(droplevels(mtd_val))

                    htmp_matrix <- matrix(0, nrow = length(input$gene_expr), ncol = length(unique_vals))
                    perc_expressed <- matrix(0, nrow = length(input$gene_expr), ncol = length(unique_vals))
                    rownames(htmp_matrix) <- input$gene_expr
                    rownames(perc_expressed) <- input$gene_expr
                    colnames(htmp_matrix) <- unique_vals
                    colnames(perc_expressed) <- unique_vals

                    if ("genes" %in% names(env)) {
                        index_gene <- env$genes[input$gene_expr]
                        unique_idx <- sort(unique(index_gene))
                        expr_sub <- rhdf5::h5read("expression.h5", "expression_matrix", index = list(unique_idx, NULL))
                        expr_sub <- expr_sub[match(index_gene, unique_idx), mtd_mask, drop = FALSE]

                        for (j in seq_along(unique_vals)) {
                            grp_cols <- mtd_val == unique_vals[j]
                            grp_mat <- expr_sub[, grp_cols, drop = FALSE]
                            htmp_matrix[, j] <- rowMeans(grp_mat, na.rm = TRUE)
                            perc_expressed[, j] <- rowSums(grp_mat > 0) / ncol(grp_mat)
                        }
                    } else { # for backward-compatibility purposes
                        req_genes <- input$gene_expr
                        idx_interest <- env$genes_of_interest[req_genes]
                        idx_others <- env$genes_others[req_genes]
                        in_interest <- which(!is.na(idx_interest))
                        in_others <- which(is.na(idx_interest) & !is.na(idx_others))
                        expr_sub <- matrix(NA_real_, nrow = length(req_genes), ncol = sum(mtd_mask))

                        if (length(in_interest) > 0L) {
                            u_idx <- sort(unique(idx_interest[in_interest]))
                            mat_int <- rhdf5::h5read("expression.h5", "matrix_of_interest", index = list(u_idx, NULL))
                            expr_sub[in_interest, ] <- mat_int[match(idx_interest[in_interest], u_idx), mtd_mask, drop = FALSE]
                        }
                        if (length(in_others) > 0L) {
                            u_idx <- sort(unique(idx_others[in_others]))
                            mat_oth <- rhdf5::h5read("expression.h5", "matrix_others", index = list(u_idx, NULL))
                            expr_sub[in_others, ] <- mat_oth[match(idx_others[in_others], u_idx), mtd_mask, drop = FALSE]
                        }

                        for (j in seq_along(unique_vals)) {
                            grp_cols <- mtd_val == unique_vals[j]
                            grp_mat <- expr_sub[, grp_cols, drop = FALSE]
                            htmp_matrix[, j] <- rowMeans(grp_mat, na.rm = TRUE)
                            perc_expressed[, j] <- rowSums(grp_mat > 0, na.rm = TRUE) / ncol(grp_mat)
                        }
                    }

                    nelems <- nrow(htmp_matrix) * ncol(htmp_matrix)

                    if (input$scale && ncol(htmp_matrix) > 1) {
                        htmp_matrix <- t(scale(t(htmp_matrix)))
                        htmp_matrix[!is.finite(htmp_matrix)] <- 0
                        original_htmp_matrix <- htmp_matrix
                        htmp_matrix[htmp_matrix > input$clipping_value] <- input$clipping_value
                        htmp_matrix[htmp_matrix < -input$clipping_value] <- -input$clipping_value

                        colour_scheme <- grDevices::colorRampPalette(c("blue", "white", "red"))(nelems * 2)
                    } else {
                        original_htmp_matrix <- htmp_matrix
                        htmp_matrix[htmp_matrix > input$clipping_value] <- input$clipping_value
                        colour_scheme <- grDevices::colorRampPalette(c("grey85", "#004c00"))(nelems * 2)
                    }

                    if (isTRUE(min(htmp_matrix, na.rm = TRUE) == max(htmp_matrix, na.rm = TRUE))) {
                        colour_scheme <- "grey85"
                    }

                    if (input$plot_type == "Heatmap") {
                        require_optional_packages("ComplexHeatmap", "Gene expression heatmap")
                        return(ComplexHeatmap::Heatmap(
                            htmp_matrix,
                            row_order = seq_len(nrow(htmp_matrix)),
                            column_order = seq_len(ncol(htmp_matrix)),
                            row_names_side = "left",
                            heatmap_legend_param = list(
                                direction = "horizontal",
                                legend_width = grid::unit(5,  "cm"),
                                title_gp = grid::gpar(fontsize = input$text_size),
                                labels_gp = grid::gpar(fontsize = input$text_size)

                            ),
                            name = paste0(ifelse(input$scale, "scaled ", ""), "expression level"),
                            col = colour_scheme,
                            cell_fun = function(j, i, x, y, width, height, fill) {
                                if (input$show_numbers) {
                                    grid::grid.text(sprintf("%.2f", original_htmp_matrix[i, j]), x, y, just = "center", gp = grid::gpar(fontsize = input$text_size))
                                }
                            },
                            row_names_gp = grid::gpar(fontsize = input$text_size),
                            row_title_gp = grid::gpar(fontsize = input$text_size),
                            column_names_gp = grid::gpar(fontsize = input$text_size),
                            column_title_gp = grid::gpar(fontsize = input$text_size),
                            column_title = paste0("Gene expression heatmap split by ", input$metadata)
                        ))
                    }

                    tile_colours <- get_discrete_colours(length(unique_vals), env)
                    names(tile_colours) <- unique_vals

                    bubbleplot_df <- melt_matrix(htmp_matrix, preserve_dimnames = TRUE)
                    colnames(bubbleplot_df) <- c("gene", "metadata", "expr_level")
                    bubbleplot_df$perc <- melt_matrix(perc_expressed, preserve_dimnames = TRUE)$value
                    bubbleplot_df$gene <- factor(bubbleplot_df$gene, levels = rev(input$gene_expr))
                    bubbleplot_df$metadata <- factor(bubbleplot_df$metadata, levels = unique_vals)

                    ggplot2::ggplot(bubbleplot_df, ggplot2::aes(x = .data$metadata, y = .data$gene, size = .data$perc, fill = .data$expr_level)) +
                        ggplot2::geom_point(shape = 21, alpha = 0.7) +
                        ggplot2::scale_fill_gradientn(colours = colour_scheme) +
                        ggplot2::scale_size_continuous(range = input$point_size) +
                        ggplot2::theme(
                            axis.text.x = ggplot2::element_text(size = input$text_size),
                            axis.text.y = ggplot2::element_text(size = input$text_size),
                            axis.title = ggplot2::element_text(size = input$text_size),
                            legend.text = ggplot2::element_text(size = input$text_size),
                            legend.title = ggplot2::element_text(size = input$text_size),
                            legend.position = "bottom",
                            legend.box = "vertical"
                        ) +
                        ggplot2::xlab("") +
                        ggplot2::ylab("") +
                        ggnewscale::new_scale_fill() +
                        ggplot2::geom_tile(data = bubbleplot_df, ggplot2::aes(x = .data$metadata, y = input$tile_position, fill = .data$metadata), height = input$tile_height, show.legend = FALSE) +
                        ggplot2::scale_fill_manual(values = tile_colours) +
                        ggplot2::coord_cartesian(clip = "off", ylim = c(1, nrow(htmp_matrix))) +
                        ggplot2::theme(
                            plot.margin = ggplot2::margin(b = input$lower_margin, unit = "pt"),
                            legend.box.spacing = grid::unit(input$legend_spacing, "in")
                        )
                })
            }) 

            shiny::observe({
                shiny::req(input$gene_expr, heatmap_plot(), cancelOutput = TRUE)
                shiny::req(env$dimension(), cancelOutput = TRUE)
                adjust_height <- input$adjust_height
                
                shiny::isolate({
                    used_height <- 220 + length(input$gene_expr) * 70
                    if (adjust_height) {
                        used_height <- min(used_height, env$dimension()[2] * 0.75)
                    }
                    output$gene_heatmap <- shiny::renderPlot(
                        width = env$dimension()[1],
                        height = used_height,
                        {
                            shiny::req(input$gene_expr, heatmap_plot(), cancelOutput = TRUE)
                            if (input$plot_type == "Bubbleplot") {
                                heatmap_plot()
                            } else {
                                require_optional_packages("ComplexHeatmap", "Gene expression heatmap")
                                ComplexHeatmap::draw(heatmap_plot(), heatmap_legend_side = "bottom")
                            }
                        }
                    )

                    output$download_heatmap <- shiny::downloadHandler(
                        filename = function() {
                            paste0(input$filename_heatmap, ".", tolower(input$filetype_heatmap))
                        },
                        content = function(file) {
                            temp_ggplot_obj <- heatmap_plot()
                            shiny::req(temp_ggplot_obj)

                            if (input$plot_type == "Bubbleplot") {
                                ggplot2::ggsave(
                                    filename = file,
                                    plot = temp_ggplot_obj,
                                    height = input$height_heatmap,
                                    width = input$width_heatmap
                                )
                                return()
                            }

                            require_optional_packages("ComplexHeatmap", "Gene expression heatmap")
                            with_plot_device(
                                filetypes[[input$filetype_heatmap]],
                                file,
                                width = input$width_heatmap,
                                height = input$height_heatmap,
                                ComplexHeatmap::draw(temp_ggplot_obj, heatmap_legend_side = "bottom")
                            )
                        }
                    )
                })
            })

            shiny::observe(compar_heatmap_gene_info(session)) %>% shiny::bindEvent(input$info_heatmap_gene, ignoreInit = TRUE)
        }
    )
}

server_comparison_enrichment <- function(id, marker_genes) {
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            safe_markers <- function() {
                tryCatch(marker_genes(), shiny.silent.error = function(e) NULL)
            }

            enrichment_context <- shiny::reactive({
                list(
                    markers = safe_markers(),
                    group = input$group,
                    top_n_markers = input$top_n_markers,
                    sources = input$gprofilerSources
                )
            })

            gprof_state <- shiny::reactiveVal(NULL)

            shiny::observe({
                chosen_markers <- safe_markers()
                if (!is.null(chosen_markers) && length(chosen_markers$all_genes) > 0L) {
                    shinyjs::show("enrichment_id")
                } else {
                    shinyjs::hide("download_gost")
                }
            })

            shiny::observe({
                ctx <- enrichment_context()
                st <- shiny::isolate(gprof_state())
                if (!is.null(st) && !identical(st$context, ctx)) {
                    gprof_state(NULL)
                    shinyjs::hide("download_gost")
                }
            })

            output$infoGenes <- shiny::renderText({
                chosen_markers <- safe_markers()
                if (is.null(chosen_markers)) {
                    return("No active filtered markers. Run marker identification to enable enrichment.")
                }
                paste0("The filtered markers will be used in the analysis. Currently, there are ", length(chosen_markers$group_1), " markers for group_1 and ", length(chosen_markers$group_2), " for group_2")
            })

            shiny::observe({
                chosen_markers <- safe_markers()
                n_top_markers <- input$top_n_markers
                shiny::req(chosen_markers, n_top_markers >= 1 || n_top_markers == -1)
                selected_group <- stringr::str_replace(input$group, " ", "_")

                chosen_markers <- chosen_markers[[selected_group]]
                shiny::req(chosen_markers, length(chosen_markers) > 0)
                ctx <- shiny::isolate(enrichment_context())
                shinyjs::disable("enrichment_button")
                on.exit(shinyjs::enable("enrichment_button"), add = TRUE)

                n_top_markers <- min(n_top_markers, length(chosen_markers))
                if (n_top_markers == -1) {
                    n_top_markers <- length(chosen_markers)
                }
                chosen_markers <- chosen_markers[seq_len(n_top_markers)]

                # TODO use as background only the genes with avg expression over a specific
                if ("genes" %in% names(env)) {
                    custom_bg <- names(env$genes)
                } else { # backward-compatibility
                    custom_bg <- c(names(env$genes_others), names(env$genes_of_interest))
                }

                require_optional_packages("gprofiler2", "Gene enrichment analysis")
                gprf_res <- gprofiler2::gost(
                    query = chosen_markers,
                    sources = input$gprofilerSources,
                    organism = env$organism,
                    evcodes = TRUE,
                    domain_scope = "custom",
                    custom_bg = custom_bg
                )

                if (!is.null(gprf_res)) {
                    gprf_res$result$parents <- sapply(gprf_res$result$parents, toString)
                }

                gprof_state(list(context = ctx, result = gprf_res))
                if (!is.null(gprf_res)) {
                    shinyjs::show("download_gost")
                } else {
                    shinyjs::hide("download_gost")
                }
            }) %>% shiny::bindEvent(input$enrichment_button)

            gprof_result <- shiny::reactive({
                st <- gprof_state()
                ctx <- enrichment_context()
                if (is.null(st) || !identical(st$context, ctx)) {
                    return(NULL)
                }
                st$result
            })

            output$gost_table <- DT::renderDT({
                gp_res <- gprof_result()
                shiny::req(!is.null(gp_res), cancelOutput = FALSE)
                gp_res$result[, seq_len(ncol(gp_res$result) - 2)]
            })

            output$gost_plot <- plotly::renderPlotly({
                gp_res <- gprof_result()
                shiny::req(!is.null(gp_res), cancelOutput = FALSE)
                gprofiler2::gostplot(gp_res)
            })

            output$download_gost <- shiny::downloadHandler(
                filename = function() {
                    "enrichment_results.csv"
                },
                content = function(file) {
                    gp_res <- gprof_result()
                    shiny::req(!is.null(gp_res), cancelOutput = FALSE)
                    utils::write.csv(gp_res$result, file)
                }
            )

            shiny::observe(compar_enrichment_info(session)) %>% shiny::bindEvent(input$info_enrichment, ignoreInit = TRUE)
        }
    )
}

#' Server - Comparison module
#'
#' @description Creates the backend interface for the comparison module inside
#' the ClustAssess Shiny application.
#'
#' @param id The id of the module, used to acess the UI elements.
#' @param chosen_config A reactive object that contains the chosen configuration
#' from the Dimensionality Reduction tab.
#' @param chosen_method A reactive object that contains the chosen method from
#' the Clustering tab.
#'
#' @note This function should not be called directly, but in the context of the
#' app that is created using the `write_shiny_app` function.
#'
#' @export
server_comparisons <- function(id, chosen_config, chosen_method) {
    require_optional_packages(c("shiny", "shinyWidgets", "shinyjs", "DT", "plotly", "vioplot", "rhdf5"), "server_comparisons()")
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            shinyjs::hide("enrichment-enrichment_id")

            comp_umap_rv <- shiny::reactiveVal(if (!isTRUE(env$full_version) && !is.null(env$stab_obj)) env$stab_obj$umap else NULL)
            env$comp_umap_rv <- comp_umap_rv
            env$used_genes_rv <- shiny::reactiveVal(env$used_genes)

            comp_state <- shiny::reactive({
                if (!isTRUE(env$full_version)) {
                    umap_emb <- if (!is.null(env$stab_obj)) env$stab_obj$umap else NULL
                    comp_umap_rv(umap_emb)
                    return(list(
                        k_values = NULL,
                        stable_config = NULL,
                        ftype = NULL,
                        fsize = NULL,
                        method_name = NULL,
                        version = 0L
                    ))
                }
                cfg <- eval_reactive_input(chosen_config)
                confirmed <- if (is.function(env$confirmed_clustering_rv)) env$confirmed_clustering_rv() else NULL
                if (is.list(confirmed) && isTRUE(confirmed$pending)) {
                    env$stab_obj_comparisons <- NULL
                    comp_umap_rv(NULL)
                    shiny::req(FALSE)
                }
                meth <- if (!is.null(confirmed)) confirmed else eval_reactive_input(chosen_method)
                if (is.null(cfg) || is.null(cfg$chosen_feature_type) || is.null(cfg$chosen_set_size) ||
                    is.null(meth) || is.null(meth$method_name) || length(meth$n_clusters) == 0L) {
                    env$stab_obj_comparisons <- NULL
                    comp_umap_rv(NULL)
                    shiny::req(FALSE)
                }
                if (!is.null(meth$chosen_feature_type) && !is.null(meth$chosen_set_size)) {
                    if (!identical(as.character(meth$chosen_feature_type), as.character(cfg$chosen_feature_type)) ||
                        !identical(as.character(meth$chosen_set_size), as.character(cfg$chosen_set_size))) {
                        env$stab_obj_comparisons <- NULL
                        comp_umap_rv(NULL)
                        shiny::req(FALSE)
                    }
                }
                ftype <- as.character(cfg$chosen_feature_type)
                fsize <- as.character(cfg$chosen_set_size)

                k_vals <- meth$n_clusters
                st_cfg <- rhdf5::h5read("stability.h5", paste(ftype, fsize, "stable_config", sep = "/"))
                umap_emb <- rhdf5::h5read("stability.h5", paste(ftype, fsize, "umap", sep = "/"))
                used_genes <- rhdf5::h5read("stability.h5", paste(ftype, "feature_list", sep = "/"))[seq_len(as.numeric(fsize))]

                env$stab_obj_comparisons <- list(umap = umap_emb)
                env$used_genes <- used_genes
                env$used_genes_rv(used_genes)
                comp_umap_rv(umap_emb)

                list(
                    k_values = k_vals,
                    stable_config = st_cfg,
                    ftype = ftype,
                    fsize = fsize,
                    method_name = meth$method_name,
                    version = if (!is.null(meth$version)) meth$version else 0L
                )
            })

            for (panels in c("left", "right")) {
                if ("genes" %in% names(env)) {
                    gene_choices <- names(env$genes)
                } else { # for backward-compatibility purposes
                    gene_choices <- c(names(env$genes_of_interest), names(env$genes_others))
                }

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("gene_panel_{panels}-gene_expr"),
                    choices = gene_choices,
                    selected = gene_choices[1],
                    server = TRUE
                )
            }

            shiny::updateSelectizeInput(
                session,
                inputId = glue::glue("gene_heatmap-gene_expr"),
                choices = gene_choices,
                selected = gene_choices[1],
                server = TRUE
            )

            shiny::observe({
                st <- comp_state()
                k_values <- st$k_values
                current_mtd <- env$metadata_temp()
                current_mtd_unique <- env$metadata_unique_temp()

                default_mtd_choice <- if (isTRUE(env$full_version) && length(k_values) > 0L) {
                    paste0("stable_", k_values[1], "_clusters")
                } else {
                    colnames(current_mtd)[1]
                }
                default_discrete_choice <- if (isTRUE(env$full_version) && length(k_values) > 0L) {
                    paste0("stable_", k_values[1], "_clusters")
                } else {
                    names(current_mtd_unique)[1]
                }

                for (panels in c("left", "right")) {
                    shiny::updateSelectizeInput(
                        session,
                        inputId = glue::glue("metadata_panel_{panels}-metadata"),
                        server = FALSE,
                        choices = colnames(current_mtd),
                        selected = default_mtd_choice
                    )

                    shiny::updateSelectizeInput(
                        session,
                        inputId = glue::glue("gene_panel_{panels}-metadata_subset"),
                        server = FALSE,
                        choices = names(current_mtd_unique),
                        selected = default_discrete_choice
                    )

                    shiny::updateSelectizeInput(
                        session,
                        inputId = glue::glue("metadata_panel_{panels}-metadata_subset"),
                        server = FALSE,
                        choices = names(current_mtd_unique),
                        selected = default_discrete_choice
                    )
                }

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("violin_gene-metadata_split"),
                    server = FALSE,
                    choices = names(current_mtd_unique),
                    selected = default_discrete_choice
                )

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("violin_gene-metadata_group"),
                    server = FALSE,
                    choices = names(current_mtd_unique),
                    selected = "one_level"
                )

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("violin_gene-metadata_subset"),
                    server = FALSE,
                    choices = names(current_mtd_unique),
                    selected = "one_level"
                )

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("gene_heatmap-metadata"),
                    server = FALSE,
                    choices = names(current_mtd_unique),
                    selected = default_discrete_choice
                )

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("gene_heatmap-metadata_subset"),
                    server = FALSE,
                    choices = names(current_mtd_unique),
                    selected = "one_level"
                )

                continuous_metadata <- setdiff(colnames(current_mtd), names(current_mtd_unique))

                shiny::updateSelectizeInput(
                    session,
                    inputId = glue::glue("violin_gene-gene_expr"),
                    choices = c(continuous_metadata, gene_choices),
                    selected = continuous_metadata[1],
                    server = TRUE,
                    options = list(
                        maxOptions = length(continuous_metadata),
                        create = TRUE
                    )
                )
            })

            server_cell_annotation("cell_annotation")
            server_metadata_split("metadata_split")
            server_comparison_metadata_panel("metadata_panel_left")
            server_comparison_metadata_panel("metadata_panel_right")
            server_comparison_gene_panel("gene_panel_left")
            server_comparison_gene_panel("gene_panel_right")
            server_comparison_metadata_table_barplot("table_barplot")
            server_comparison_violin_gene("violin_gene")
            server_comparison_gene_heatmap("gene_heatmap")
            marker_genes <- server_comparison_markers("markers", shiny::reactive(comp_state()$k_values))
            server_comparison_enrichment("enrichment", marker_genes)

            shiny::observe({
                st <- comp_state()
                shiny::req(isTRUE(env$full_version), !is.null(st$stable_config))
                shiny::showModal(
                    stable_config_info(st$stable_config),
                    session = session
                )
            }) %>% shiny::bindEvent(input$show_config, ignoreInit = TRUE)

            shiny::observe(compar_info(session)) %>% shiny::bindEvent(input$info_title, ignoreInit = TRUE)

            shiny::observe(compar_distribution_info(session)) %>% shiny::bindEvent(input$info_umap, ignoreInit = TRUE)

            shiny::observe({
                gc()
            }) %>% shiny::bindEvent(input$"metadata_panel_right-metadata_groups_subset", once = TRUE)
        }
    )
}
