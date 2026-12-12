#' Create the ClustAssess ShinyApp
#'
#' @description Creates the ClustAssess ShinyApp based on the output of the
#' automatic ClustAssess pipeline. In addition to that, the expression matrix
#' and the metadata dataframe are provided as input to the ShinyApp. If the
#' clustassess object is not provided, the function will create the light
#' version of the ClustAssess ShinyApp, that will not contain the
#' assessment results. For this case, the `metadata` parameter should contain
#' two aditional columns named 'UMAP_1" and 'UMAP_2' that will correspond to
#' the 2D embedding of the cells.

#' @param object A Seurat object or an expression matrix
#' @param clustassess_object The output of the ClustAssess automatic pipeline.
#' If the ClustAssess object is not provided (NULL), the function will create
#' the light version of the ShinyApp, that will not contain the assessment
#' results.
#' @param project_folder The folder where the files will be written
#' @param metadata The metadata dataframe. For a Seurat object, if `NULL`
#' (the default), `object@meta.data` is used; if supplied, the provided
#' data.frame is used and aligned by cell identifiers.
#' @param assay_name The name of the assay to be used to extract the expression matrix
#' from the Seurat object. This parameter will be ignored if the object is not
#' a Seurat object.
#' @param compression_level The compression level for the h5 files (See `rhdf5::h5createFile`` for more details)
#' @param summary_function The function used for summarizing the stability values; the default is `median`
#' @param shiny_app_title The title of the shiny app
#' @param organism_enrichment The organism used for the enrichment analysis; the default is `hsapiens`
#' @param height_ratio The ratio of the height of the plot to the height of the browser; the default is `0.6`
#' @param qualpalr_colorspace The colorspace used for generating the colors; we use the default as defined in the `qualpalr` package
#' @param prompt_feature_choice Should the user be prompted when feature sizes
#' exceed the median number of detected features per cell? Defaults to `TRUE`;
#' set to `FALSE` for non-interactive or automated generation.
#' @rdname write_shiny_app
#' @export
write_shiny_app <- function(object,
                            metadata = NULL,
                            assay_name = NULL,
                            clustassess_object,
                            project_folder,
                            compression_level = 6,
                            summary_function = stats::median,
                            shiny_app_title = "",
                            organism_enrichment = "hsapiens",
                            height_ratio = 0.6,
                            qualpalr_colorspace = list(h = c(0, 360), s = c(0.1, 0.5), l = c(0.6, 0.85)),
                            prompt_feature_choice = TRUE) {
    UseMethod(generic = "write_shiny_app", object = object)
}
