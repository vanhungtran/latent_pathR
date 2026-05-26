#' AD-Relevant Gene Set Library
#'
#' A built-in collection of 62 curated gene sets for atopic dermatitis
#' and skin biology research.
#'
#' @name example_gene_sets
#' @docType data
#' @format A named list of 62 gene sets. Each element is a character vector
#'   of HGNC gene symbols. Gene sets are organized into functional categories.
#'
#' @section Gene Set Categories:
#' \strong{Adaptive Immunity (28 sets):}
#' Type2_Cytokine_Signaling, Th2_Polarization, Type2_Chemokines,
#' Epithelial_Alarmin_Response, Pruritus_Itch_Signaling, JAK_STAT,
#' STAT1_IFN_Module, STAT3_Module, STAT6_Module, Th1_Response,
#' Th17_Response, Th22_Response, Treg_Function, TCell_Activation,
#' TCell_Costimulation, IL1_IL6_TNF_Inflammation, Inflammasome,
#' IFN_Response, Chemokine_Migration, Antigen_Presentation,
#' Myeloid_DC_Activation, Langerhans_Cell, Macrophage_Activation,
#' Mast_Cell_Activation, Eosinophil_Activation, Neutrophil_Recruitment,
#' BCell_Activation, Complement
#'
#' \strong{Barrier Function (17 sets):}
#' Barrier_Dysfunction, Barrier_Repair, Cornified_Envelope,
#' Epidermal_Differentiation, Tight_Junctions, Cell_Adhesion,
#' Keratinocyte_Activation, Keratinocyte_Stress, Wound_Healing,
#' Epithelial_Migration, Lipid_Metabolism, Lipid_Barrier,
#' Oxidative_Stress, Extracellular_Matrix_Remodeling,
#' Fibroblast_Activation, Angiogenesis, AD_Barrier_Core
#'
#' \strong{Innate Immunity (17 sets):}
#' Inflammasome, IFN_Response, IL1_IL6_TNF_Inflammation,
#' TLR_Signaling, PRR_Sensing, NFkB_Signaling, MAPK_Signaling,
#' AP1_Activity, Neutrophil_Recruitment, Macrophage_Activation,
#' Mast_Cell_Activation, Eosinophil_Activation, Microbial_Defense,
#' Staphylococcal_Response, Antimicrobial_Peptides, Oxidative_Stress,
#' ER_Stress
#'
#' \strong{Signaling (13 sets):}
#' JAK_STAT, STAT1_IFN_Module, STAT3_Module, STAT6_Module,
#' TLR_Signaling, PRR_Sensing, NFkB_Signaling, MAPK_Signaling,
#' AP1_Activity, TGFB_Signaling, Notch_Signaling, WNT_Signaling,
#' Hedgehog_Signaling
#'
#' \strong{AD Core Signatures (3 sets):}
#' AD_Core, AD_Inflammatory_Core, AD_Barrier_Core
#'
#' @source Curated from literature on atopic dermatitis immunology,
#'   skin barrier biology, and longitudinal AD transcriptomics studies.
#'
#' @examples
#' data(example_gene_sets)
#' length(example_gene_sets)
#' names(example_gene_sets)[1:10]
#' example_gene_sets$AD_Core
"example_gene_sets"
