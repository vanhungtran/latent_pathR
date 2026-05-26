#' Access Built-in Gene Set Library
#'
#' @description
#' Retrieve AD-relevant gene sets from the built-in library. The package
#' includes 62+ curated gene sets organized into biological categories
#' relevant to atopic dermatitis and skin biology.
#'
#' @param collection Character string specifying which collection to return.
#'   Options: "ad_immune" (adaptive immunity), "ad_barrier" (barrier function),
#'   "ad_innate" (innate immunity), "ad_signaling" (signaling pathways),
#'   or "all62" (all gene sets, default).
#'
#' @return A named list where each element is a character vector of gene symbols.
#'
#' @details
#' \strong{Gene Set Categories:}
#'
#' \strong{Adaptive Immunity (ad_immune):} Type2_Cytokine_Signaling,
#' Th2_Polarization, Type2_Chemokines, Epithelial_Alarmin_Response,
#' Pruritus_Itch_Signaling, JAK_STAT, STAT1_IFN_Module, STAT3_Module,
#' STAT6_Module, Th1_Response, Th17_Response, Th22_Response, Treg_Function,
#' TCell_Activation, TCell_Costimulation, IL1_IL6_TNF_Inflammation,
#' Inflammasome, IFN_Response, Chemokine_Migration, Antigen_Presentation,
#' Myeloid_DC_Activation, Langerhans_Cell, Macrophage_Activation,
#' Mast_Cell_Activation, Eosinophil_Activation, Neutrophil_Recruitment,
#' BCell_Activation, Complement
#'
#' \strong{Barrier Function (ad_barrier):} Barrier_Dysfunction, Barrier_Repair,
#' Cornified_Envelope, Epidermal_Differentiation, Tight_Junctions, Cell_Adhesion,
#' Keratinocyte_Activation, Keratinocyte_Stress, Wound_Healing,
#' Epithelial_Migration, Lipid_Metabolism, Lipid_Barrier, Oxidative_Stress,
#' Extracellular_Matrix_Remodeling, Fibroblast_Activation, Angiogenesis,
#' AD_Barrier_Core
#'
#' \strong{Innate Immunity (ad_innate):} Inflammasome, IFN_Response,
#' IL1_IL6_TNF_Inflammation, TLR_Signaling, PRR_Sensing, NFkB_Signaling,
#' MAPK_Signaling, AP1_Activity, Neutrophil_Recruitment, Macrophage_Activation,
#' Mast_Cell_Activation, Eosinophil_Activation, Microbial_Defense,
#' Staphylococcal_Response, Antimicrobial_Peptides, Oxidative_Stress, ER_Stress
#'
#' \strong{Signaling (ad_signaling):} JAK_STAT, STAT1_IFN_Module, STAT3_Module,
#' STAT6_Module, TLR_Signaling, PRR_Sensing, NFkB_Signaling, MAPK_Signaling,
#' AP1_Activity, TGFB_Signaling, Notch_Signaling, WNT_Signaling,
#' Hedgehog_Signaling
#'
#' @examples
#' \donttest{
#' # Get all gene sets
#' all_sets <- get_gene_sets("all62")
#' length(all_sets)
#'
#' # Get adaptive immunity gene sets
#' immune_sets <- get_gene_sets("ad_immune")
#' names(immune_sets)
#'
#' # Get barrier function gene sets
#' barrier_sets <- get_gene_sets("ad_barrier")
#' head(names(barrier_sets))
#' }
#'
#' @export
get_gene_sets <- function(collection = c("all62", "ad_immune", "ad_barrier",
                                          "ad_innate", "ad_signaling")) {
  collection <- match.arg(collection)

  # All built-in gene sets
  all_sets <- list(
    # Adaptive / Cytokine
    Type2_Cytokine_Signaling = c("IL4","IL13","IL31","IL4R","IL13RA1","IL13RA2","IL31RA","JAK1","JAK3","TYK2","STAT6"),
    Th2_Polarization = c("GATA3","STAT6","IL4","IL13","CCR4","CCR8","CCL17","CCL22"),
    Type2_Chemokines = c("CCL17","CCL18","CCL22","CCL26","CCR4","CCR8","CXCL8"),
    Epithelial_Alarmin_Response = c("TSLP","IL33","IL25","SPINK5","IL4","IL13"),
    Pruritus_Itch_Signaling = c("IL31","IL31RA","OSMR","TSLP","IL4","IL13","NPPB","TRPV1","TRPA1"),
    JAK_STAT = c("JAK1","JAK2","JAK3","TYK2","STAT1","STAT2","STAT3","STAT4","STAT5A","STAT5B","STAT6"),
    STAT1_IFN_Module = c("STAT1","IRF1","IRF7","CXCL9","CXCL10","CXCL11","IFNG"),
    STAT3_Module = c("STAT3","IL6","IL6R","IL6ST","SOCS3","JAK1","JAK2"),
    STAT6_Module = c("STAT6","IL4","IL4R","IL13","IL13RA1","GATA3","CCL17"),
    Th1_Response = c("TBX21","IFNG","STAT1","STAT4","IL12RB1","IL12RB2","CXCL9","CXCL10","CXCL11"),
    Th17_Response = c("RORC","IL17A","IL17F","IL21","IL23A","IL23R","CCR6","CCL20","STAT3"),
    Th22_Response = c("AHR","IL22","IL26","KRT16","S100A7","S100A8","S100A9"),
    Treg_Function = c("FOXP3","IL2RA","CTLA4","IKZF2","TNFRSF18","IL10","TGFB1","LAG3","TIGIT","ICOS"),
    TCell_Activation = c("CD3D","CD3E","CD3G","TRAC","LCK","ZAP70","LAT","ICOS","CD28"),
    TCell_Costimulation = c("CD28","ICOS","TNFRSF4","TNFRSF9","TNFRSF18","CD40LG"),

    # Innate / Inflammation
    IL1_IL6_TNF_Inflammation = c("IL1A","IL1B","IL1RN","IL6","TNF","CXCL8","NFKB1","RELA"),
    Inflammasome = c("NLRP3","PYCARD","CASP1","IL18","AIM2","NLRC4"),
    IFN_Response = c("IFI6","IFI27","IFI44","IFI44L","IFIT1","IFIT2","IFIT3","ISG15","MX1","OAS1","OAS2","OAS3","IRF7"),
    Chemokine_Migration = c("CCL2","CCL5","CCL7","CCL11","CCL17","CCL18","CCL20","CCL22","CCL26","CXCL1","CXCL2","CXCL3","CXCL5","CXCL8","CXCL9","CXCL10","CXCL11"),
    Antigen_Presentation = c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","CD74","CIITA","HLA-A","HLA-B","HLA-C"),
    Myeloid_DC_Activation = c("FCER1A","CD1A","CD1C","CLEC10A","ITGAX","IRF4","IRF8","CCR7"),
    Langerhans_Cell = c("CD207","CD1A","FCER1A","HLA-DRA","CCL17","CCL22"),
    Macrophage_Activation = c("CD68","CD14","LYZ","MSR1","MRC1","CCL2","IL1B","TNF"),
    Mast_Cell_Activation = c("KIT","TPSAB1","TPSB2","HDC","CPA3","MS4A2","FCER1A"),
    Eosinophil_Activation = c("CLC","PRG2","IL5","IL5RA","CCR3","CCL11","CCL24","CCL26"),
    Neutrophil_Recruitment = c("CXCL1","CXCL2","CXCL3","CXCL5","CXCL8","S100A8","S100A9","LCN2"),

    # Barrier / Structure
    Barrier_Dysfunction = c("FLG","FLG2","LOR","IVL","CLDN1","DSG1","DSC1","TGM1","CDSN","SPINK5"),
    Barrier_Repair = c("FLG","LOR","IVL","SPRR1A","SPRR1B","SPRR2A","SPRR2B","TGM1","KRT1","KRT10","AHR"),
    Cornified_Envelope = c("LOR","IVL","SPRR1A","SPRR1B","SPRR2A","SPRR2B","TGM1","CNFN","CASP14"),
    Epidermal_Differentiation = c("KRT1","KRT10","KRT2","KRTDAP","FLG","LOR","IVL","SPRR1A","SPRR1B","SPRR2A","SPRR2B"),
    Tight_Junctions = c("CLDN1","CLDN4","OCLN","TJP1","TJP2","MARVELD3"),
    Cell_Adhesion = c("CDH1","DSP","JUP","PKP1","DSC1","DSG1","EPCAM"),
    Keratinocyte_Activation = c("KRT6A","KRT6B","KRT16","KRT17","MKI67","PCNA","TOP2A"),
    Keratinocyte_Stress = c("KRT6A","KRT6B","KRT16","KRT17","PI3","SERPINB3","SERPINB4","S100A7","S100A8","S100A9"),
    Wound_Healing = c("FN1","VIM","SERPINE1","MMP1","MMP3","MMP9","TGFB1"),
    Epithelial_Migration = c("VIM","FN1","ITGA6","ITGB1","MMP1","MMP3","MMP9"),
    Lipid_Metabolism = c("FASN","SCD","ELOVL1","ELOVL3","CERS3","ABCA12","ALOX12B","ALOXE3"),
    Lipid_Barrier = c("FLG","FLG2","ABCA12","CERS3","ELOVL1","ELOVL3","FA2H","DGAT2","SLC27A4"),

    # Signaling Pathways
    TLR_Signaling = c("TLR2","TLR4","MYD88","IRAK1","IRAK4","TRAF6","NFKB1"),
    PRR_Sensing = c("TLR2","TLR4","NOD1","NOD2","MYD88","TRIF","DDX58","IFIH1"),
    NFkB_Signaling = c("NFKB1","NFKBIA","RELA","TNF","IL1B","TRAF6","IKBKB"),
    MAPK_Signaling = c("MAPK1","MAPK3","MAPK8","MAPK14","JUN","FOS","DUSP1"),
    AP1_Activity = c("JUN","JUNB","JUND","FOS","FOSL1","FOSL2"),
    TGFB_Signaling = c("TGFB1","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4"),
    Notch_Signaling = c("NOTCH1","NOTCH2","JAG1","JAG2","DLL1","HES1"),
    WNT_Signaling = c("WNT5A","WNT7A","FZD2","FZD7","CTNNB1","TCF7L2"),
    Hedgehog_Signaling = c("SHH","PTCH1","SMO","GLI1","GLI2"),

    # Other / Defense
    Oxidative_Stress = c("NQO1","HMOX1","SOD2","CAT","GPX1","TXN","TXNRD1"),
    Microbial_Defense = c("DEFB4A","DEFB103A","S100A7","S100A8","S100A9","LYZ","LCN2","RETN"),
    Staphylococcal_Response = c("S100A7","S100A8","S100A9","IL1A","IL1B","CXCL8","DEFB4A"),
    Antimicrobial_Peptides = c("DEFB4A","DEFB103A","LCN2","S100A7","S100A8","S100A9","RNASE7"),
    Extracellular_Matrix_Remodeling = c("COL1A1","COL1A2","COL3A1","FN1","MMP1","MMP3","MMP9","TIMP1","TIMP2"),
    Fibroblast_Activation = c("COL1A1","COL1A2","DCN","LUM","FN1","ACTA2","POSTN","TGFB1"),
    Angiogenesis = c("VEGFA","KDR","FLT1","ANGPT2","PECAM1","VWF"),
    BCell_Activation = c("MS4A1","CD79A","CD79B","BANK1","BLNK","SPIB","PAX5"),
    Complement = c("C3","C4A","C4B","C1QA","C1QB","C1QC","CFB","CFH"),
    Apoptosis = c("BAX","BAK1","CASP3","CASP8","FAS","FASLG","BBC3"),
    Autophagy = c("BECN1","ATG5","ATG7","MAP1LC3B","SQSTM1","ULK1"),
    ER_Stress = c("HSPA5","XBP1","ATF4","DDIT3","EIF2AK3","ERN1"),

    # AD Core Signatures
    AD_Core = c("FLG","IL13","IL4","CCL17","CCL22","STAT6","GATA3","S100A7","S100A8","S100A9","KRT16","IL31"),
    AD_Inflammatory_Core = c("IL4","IL13","IL31","TSLP","IL33","CCL17","CCL22","IL22","IL17A","IFNG","NLRP3"),
    AD_Barrier_Core = c("FLG","FLG2","LOR","IVL","CLDN1","DSG1","DSC1","TGM1","SPINK5","ABCA12")
  )

  # Category mappings
  categories <- list(
    ad_immune = c("Type2_Cytokine_Signaling","Th2_Polarization","Type2_Chemokines",
                  "Epithelial_Alarmin_Response","Pruritus_Itch_Signaling","JAK_STAT",
                  "STAT1_IFN_Module","STAT3_Module","STAT6_Module","Th1_Response",
                  "Th17_Response","Th22_Response","Treg_Function","TCell_Activation",
                  "TCell_Costimulation","IL1_IL6_TNF_Inflammation","Inflammasome",
                  "IFN_Response","Chemokine_Migration","Antigen_Presentation",
                  "Myeloid_DC_Activation","Langerhans_Cell","Macrophage_Activation",
                  "Mast_Cell_Activation","Eosinophil_Activation","Neutrophil_Recruitment",
                  "BCell_Activation","Complement"),

    ad_barrier = c("Barrier_Dysfunction","Barrier_Repair","Cornified_Envelope",
                   "Epidermal_Differentiation","Tight_Junctions","Cell_Adhesion",
                   "Keratinocyte_Activation","Keratinocyte_Stress","Wound_Healing",
                   "Epithelial_Migration","Lipid_Metabolism","Lipid_Barrier",
                   "Oxidative_Stress","Extracellular_Matrix_Remodeling",
                   "Fibroblast_Activation","Angiogenesis","AD_Barrier_Core"),

    ad_innate = c("Inflammasome","IFN_Response","IL1_IL6_TNF_Inflammation",
                  "TLR_Signaling","PRR_Sensing","NFkB_Signaling","MAPK_Signaling",
                  "AP1_Activity","Neutrophil_Recruitment","Macrophage_Activation",
                  "Mast_Cell_Activation","Eosinophil_Activation","Microbial_Defense",
                  "Staphylococcal_Response","Antimicrobial_Peptides","Oxidative_Stress",
                  "ER_Stress"),

    ad_signaling = c("JAK_STAT","STAT1_IFN_Module","STAT3_Module","STAT6_Module",
                     "TLR_Signaling","PRR_Sensing","NFkB_Signaling","MAPK_Signaling",
                     "AP1_Activity","TGFB_Signaling","Notch_Signaling",
                     "WNT_Signaling","Hedgehog_Signaling")
  )

  if (collection == "all62") {
    return(all_sets)
  }

  return(all_sets[categories[[collection]]])
}

#' Get Pathway Categories
#'
#' @description
#' Returns a data frame mapping each pathway to its biological category
#' for annotation and visualization purposes.
#'
#' @param pathway_names Optional character vector of pathway names to categorize.
#'   If NULL (default), returns categories for all 62+ built-in pathways.
#'
#' @return A data frame with columns:
#' \itemize{
#'   \item pathway - Pathway name
#'   \item category - Biological category (Adaptive/Cytokine, Barrier/Structure,
#'         Innate/Antimicrobial, Signaling, Other)
#' }
#'
#' @examples
#' \donttest{
#' # Get all pathway categories
#' cat_map <- get_pathway_categories()
#' table(cat_map$category)
#'
#' # Get categories for specific pathways
#' specific_cats <- get_pathway_categories(c("Th2_Polarization", "Barrier_Repair"))
#' }
#'
#' @export
get_pathway_categories <- function(pathway_names = NULL) {
  # Category rules based on pathway names
  categorize <- function(pathway) {
    dplyr::case_when(
      grepl("Barrier|Cornified|Differentiation|Junction|Adhesion|Lipid|Envelope|FLG|Epidermal|Keratinocyte|Wound|Migration|Matrix|Fibroblast|Angiogenesis|Repair",
            pathway, ignore.case = TRUE) ~ "Barrier / Structure",
      grepl("Th|TCell|Treg|Type2|IL4|IL13|IL31|JAK|STAT|IFN|Cytokine|Chemokine|Antigen|BCell|Complement|Presentation|DC|Langerhans",
            pathway, ignore.case = TRUE) ~ "Adaptive / Cytokine",
      grepl("Inflammasome|TLR|PRR|NFkB|MAPK|AP1|Neutrophil|Macrophage|Mast|Eosinophil|Microbial|Staphylococcal|Antimicrobial|Defense|TLR|Innate",
            pathway, ignore.case = TRUE) ~ "Innate / Antimicrobial",
      grepl("TGFB|Notch|WNT|Hedgehog|Signaling|Stress|Damage|Apoptosis|Autophagy|ER_Stress|Oxidative",
            pathway, ignore.case = TRUE) ~ "Signaling / Stress",
      TRUE ~ "Other"
    )
  }

  if (is.null(pathway_names)) {
    pathway_names <- names(get_gene_sets("all62"))
  }

  data.frame(
    pathway = pathway_names,
    category = categorize(pathway_names),
    stringsAsFactors = FALSE
  )
}
