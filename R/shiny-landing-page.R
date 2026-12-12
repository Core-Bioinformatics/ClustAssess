####### UI #######

#' UI - Landing page module
#'
#' @description Creates the UI interface for the landing page module inside
#' the ClustAssess Shiny application.
#'
#' @param id The id of the module, used to identify the UI elements.
#'
#' @note This function should not be called directly, but in the context of the
#' app that is created using the `write_shiny_app` function.
#'
#' @export
ui_landing_page <- function(id) {
    require_optional_packages(c("shiny", "shinyLP"), "ui_landing_page()")
    ns <- shiny::NS(id)
    shiny::tabPanel("Home",
        icon = shiny::icon("home"),
        # titlePanel("ClustAssess"),
        shiny::headerPanel(
            list(
                shiny::tags$head(shiny::tags$style(".container {
                                        position: relative;
                                        text-align: center;
                                        color: white;
                                      }

                                      .bottom-left {
                                        position: absolute;
                                        bottom: 8px;
                                        left: 126px;
                                      }")),
                shiny::tags$script(
                    shiny::HTML("
                        var globalGenes = null;
                        Shiny.addCustomMessageHandler('genes', function(message) {
                            globalGenes = message;
                        });
                    ")
                ),
                shiny::HTML('<div class="container" style="width:100%; margin-top: 120px;">
                          <img src="https://raw.githubusercontent.com/Core-Bioinformatics/ClustAssess/main/man/figures/ClustAssess_starry_night.png" alt="starry" style="width:100%"/>
                          <!--<div class="bottom-left">Automated pipeline for assessing the robustness of single-cell clustering</div>-->
                       </div>')
            )
        ),
        shiny::fluidRow(
            shiny::column(6, shinyLP::panel_div(
                class_type = "info",
                panel_title = "Tutorial",
                content = shiny::HTML(
                    "Vignette describing the different panels in this app and how to use them:
          <br>
          <a href='https://core-bioinformatics.github.io/ClustAssess/articles/stability-based-parameter-assessment.html'>
              https://core-bioinformatics.github.io/ClustAssess/articles/stability-based-parameter-assessment.html
          </a>"
                )
            )),
            shiny::column(6, shinyLP::panel_div(
                class_type = "primary",
                panel_title = "GitHub",
                content = shiny::HTML(
                    "Latest stable version, bug reports and feature requests:
          <br>
          <a href='https://github.com/Core-Bioinformatics/ClustAssess'>
              https://github.com/Core-Bioinformatics/ClustAssess
          </a>"
                )
            ))
        ),
        shiny::fluidRow(
            shiny::column(6, shinyLP::panel_div(
                class_type = "primary",
                panel_title = "Manuscript",
                content = shiny::HTML(
                    "ClustAssess: automated pipeline for assessing the robustness of single-cell clustering
          <br>
          <br>
          <a href='https://www.biorxiv.org/content/10.1101/2022.01.31.478592v1.full'>
              https://www.biorxiv.org/content/10.1101/2022.01.31.478592v1.full
          </a>
          <br>
          Authors: Andi Munteanu, Arash Shahsavari, Rafael Kollyfas, Miguel Larraz, Liviu Ciortuz and Irina Mohorianu"
                )
            )),
            shiny::column(6, shinyLP::panel_div(
                class_type = "info",
                panel_title = "Our website",
                content = shiny::HTML(
                    "Wellcome MRC - Cambridge Stem Cell Institute Core Bioinformatics Group:
          <br>
          <a href='https://www.corebioinf.stemcells.cam.ac.uk'>
              https://www.corebioinf.stemcells.cam.ac.uk
          </a>
          <br>
                 ClustAssess: <a href='https://www.corebioinf.stemcells.cam.ac.uk/pipelines-tools/tools/clustering-evaluation-clustassess'> https://www.corebioinf.stemcells.cam.ac.uk/pipelines-tools/tools/clustering-evaluation-clustassess </a>"
                )
            ))
        ),
        shiny::fluidRow(
            shiny::column(6, shinyLP::panel_div(
                class_type = "info",
                panel_title = "Created by",
                content = shiny::HTML(
                    "Arash Shahsavari, Andi Munteanu, Miguel Larraz, Liviu Ciortuz and Irina Mohorianu
                 <br>"
                )
            )),
            shiny::column(6, shinyLP::panel_div(
                class_type = "primary",
                panel_title = "CRAN",
                content = shiny::HTML(
                    "For more information, please visit our CRAN page:
          <br>
          <a href='https://cran.r-project.org/package=ClustAssess'>
              https://cran.r-project.org/package=ClustAssess
          </a>"
                )
            ))
        )
    )
}

#' Server - Landing page module
#'
#' @description Creates the backend interface for the landing page module inside
#' the ClustAssess Shiny application.
#'
#' @param id The id of the module, used to acess the UI elements.
#' @param height_ratio A reactive object that contains the height ratio of the
#' plots in the application (the height of the plot is calculated using the
#' height ratio and the height of the webpage).
#' @param dimension A reactive object that contains the dimensions of the
#' webpage.
#' @param parent_session The session of the parent module, used to control the
#' tabs of the application.
#' @param organism The organism of the dataset, which will be used in the
#' enrichment analysis.
#'
#' @note This function should not be called directly, but in the context of the
#' app that is created using the `write_shiny_app` function.
#'
#' @export
server_landing_page <- function(id, height_ratio, dimension, parent_session, organism = "hsapiens") {
    require_optional_packages(c("shiny", "rhdf5"), "server_landing_page()")
    shiny::moduleServer(
        id,
        function(input, output, session) {
            env <- get_session_env(session)
            print(paste(Sys.time(), "landing - loading"))
            add_env_variable("full_version", file.exists("stability.h5"), session)
            add_env_variable("confirmed_clustering_rv", shiny::reactiveVal(NULL), session)
            if (env$full_version) {
                add_env_variable("feature_ordering", rhdf5::h5read("stability.h5", "feature_ordering"), session)
            }

            if ("genes" %in% rhdf5::h5ls("expression.h5")$name) {
                genes <- rhdf5::h5read("expression.h5", "genes")
                index <- seq_along(genes)
                names(index) <- genes
                add_env_variable("genes", index, session)
            } else { # for backwards-compatibility purposes
                genes <- rhdf5::h5read("expression.h5", "genes_of_interest")
                index <- seq_along(genes)
                names(index) <- genes
                add_env_variable("genes_of_interest", index, session)
                genes <- rhdf5::h5read("expression.h5", "genes_others")
                index <- seq_along(genes)
                names(index) <- genes
                add_env_variable("genes_others", index, session)
            }

            shiny::observe({
                gene_names <- if ("genes" %in% names(env)) {
                    names(env$genes)
                } else {
                    c(names(env$genes_of_interest), names(env$genes_others))
                }
                gene_dict <- as.list(gene_names)
                names(gene_dict) <- gene_name_transformation(gene_names)
                session$sendCustomMessage("genes", gene_dict)
            })

            rm(genes)
            rm(index)
            # gc()
            cells <- as.character(rhdf5::h5read("expression.h5", "cells"))
            if (env$full_version && "cells" %in% rhdf5::h5ls("stability.h5")$name) {
                stab_cells <- as.character(rhdf5::h5read("stability.h5", "cells"))
                if (!identical(stab_cells, cells)) {
                    stop("Cell ordering in stability.h5 does not match expression.h5.")
                }
            }
            add_env_variable("cells", cells, session)
            if (env$full_version) {
                add_env_variable("feature_types", names(env$feature_ordering$original), session)
            }
            add_env_variable("height_ratio", height_ratio, session)

            add_env_variable("dimension", dimension, session)
            add_env_variable("plt_height", shiny::reactive(floor(env$height_ratio * env$dimension()[2])), session)
            add_env_variable("plt_width", shiny::reactive(env$dimension()[1]), session)
            add_env_variable("plt_width_half", shiny::reactive(env$dimension()[1] * 0.43), session)

            if (env$full_version) {
                discrete_colors <- rhdf5::h5read("stability.h5", "colors")
                bxplt_color <- rhdf5::h5read("stability.h5", "feature_stability/colours")
                discrete_colors[[as.character(length(bxplt_color))]] <- bxplt_color
            } else {
                discrete_colors <- list()
            }

            mtd <- readRDS("metadata.rds")
            mtd$metadata <- align_cell_table(mtd$metadata, cells, "metadata.rds")
            for (color_options in mtd$metadata_colors) {
                ncolors <- as.character(length(color_options))
                discrete_colors[[ncolors]] <- color_options
            }

            if (utils::packageVersion("ClustAssess") <= "1.0.0") {
                for (discr_metadata in names(mtd$metadata_unique)) {
                    # transform NA values in factor
                    current_vals <- as.character(mtd$metadata[[discr_metadata]])
                    current_vals[is.na(current_vals)] <- "N/A"
                    current_vals <- factor(current_vals)

                    mtd$metadata[[discr_metadata]] <- current_vals
                    nlevs <- nlevels(current_vals)

                    if (nlevs == length(mtd$metadata_unique[[discr_metadata]])) {
                        next
                    }

                    mtd$metadata_unique[[discr_metadata]] <- levels(current_vals)

                    if (as.character(nlevs) %in% names(discrete_colors)) {
                        next
                    }

                    discrete_colors[[as.character(nlevs)]] <- generate_colours(nlevs, "pretty_dark")
                }
            }

            if (!env$full_version && length(intersect(c("UMAP_1", "UMAP_2"), colnames(mtd$metadata))) == 2) {
                umap_df <- mtd$metadata[, c("UMAP_1", "UMAP_2"), drop = FALSE]
                u1 <- umap_df[["UMAP_1"]]
                u2 <- umap_df[["UMAP_2"]]
                if (!is.numeric(u1) || !is.numeric(u2) || any(!is.finite(u1)) || any(!is.finite(u2))) {
                    stop("UMAP_1 and UMAP_2 in metadata.rds must be finite numeric values.")
                }
                umap_mat <- cbind(UMAP_1 = as.numeric(u1), UMAP_2 = as.numeric(u2))
                rownames(umap_mat) <- rownames(mtd$metadata)
                mtd$metadata <- mtd$metadata[, setdiff(colnames(mtd$metadata), c("UMAP_1", "UMAP_2")), drop = FALSE]
                stab_obj <- list(umap = umap_mat)
                add_env_variable("stab_obj", stab_obj, session)
            }

            add_env_variable("metadata", mtd$metadata, session)
            add_env_variable("metadata_temp", shiny::reactiveVal(mtd$metadata), session)
            # add_env_variable("metadata_colors", mtd$metadata_colors)
            add_env_variable("metadata_unique", mtd$metadata_unique, session)
            add_env_variable("metadata_unique_temp", shiny::reactiveVal(mtd$metadata_unique), session)

            add_env_variable("discrete_colors", discrete_colors, session)
            add_env_variable("organism", organism, session)

            add_env_variable("enable_markers_button", shiny::reactiveVal(-1), session)
            add_env_variable("find_markers_button", shiny::reactiveVal(-1), session)
            add_env_variable("annotation_button", shiny::reactiveVal(-1), session)
            add_env_variable("split_button", shiny::reactiveVal(-1), session)
            rm(mtd)

            shiny::observe({
                shiny::req(
                    env$dimension()[1] > 0,
                    env$dimension()[2] > 0
                )


                shiny::showTab("tabset_id", ifelse(env$full_version, "Dimensionality Reduction", "Comparison"), select = FALSE, session = parent_session)
                if (env$full_version) {
                    shiny::showTab("tabset_id", "Sandbox", select = FALSE, session = parent_session)
                }
            }) %>% shiny::bindEvent(env$dimension(), once = TRUE)

            update_gears_width(session)
            print(paste(Sys.time(), "landing - finished loading"))
        }
    )
}
