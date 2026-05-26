#' @title LatentPathwayModel Class
#'
#' @description
#' An S4 class to represent the output of a latent pathway state discovery model.
#'
#' @slot assignments A data.frame containing the sample assignments to latent states.
#' @slot state_profiles A data.frame of pathway z-scores for each latent state.
#' @slot annotation A data.frame containing biological annotations for each state.
#' @slot kmeans_obj The raw kmeans object used for clustering.
#'
#' @export
setClass("LatentPathwayModel",
  slots = c(
    assignments = "data.frame",
    state_profiles = "data.frame",
    annotation = "data.frame",
    kmeans_obj = "ANY"
  )
)

#' @title Show method for LatentPathwayModel
#' @param object A LatentPathwayModel object
#' @export
setMethod("show", "LatentPathwayModel", function(object) {
  cat("An object of class 'LatentPathwayModel'\n")
  cat("Number of discovered states:", nrow(object@annotation), "\n\n")

  cat("State Annotations:\n")
  print(object@annotation[, c("latent_state", "proposed_label")])

  cat("\nUse slot() to access 'assignments', 'state_profiles', 'annotation', or 'kmeans_obj'.\n")
})

#' @title Summary method for LatentPathwayModel
#' @param object A LatentPathwayModel object
#' @export
setMethod("summary", "LatentPathwayModel", function(object) {
  cat("Latent Pathway Model Summary:\n")
  cat("- Total states:", nrow(object@annotation), "\n")
  if ("latent_state" %in% colnames(object@assignments)) {
    cat("- Sample assignments:\n")
    print(table(object@assignments$latent_state))
  }
})
