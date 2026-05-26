suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(edgeR)
})

has_gsva       <- requireNamespace("GSVA",       quietly = TRUE)
has_patchwork  <- requireNamespace("patchwork",  quietly = TRUE)
has_lme4       <- requireNamespace("lme4",       quietly = TRUE) &&
                  requireNamespace("lmerTest",   quietly = TRUE)
has_ggalluvial <- requireNamespace("ggalluvial", quietly = TRUE)

DATA_DIR <- here::here("data")
out_dir  <- here::here("data", "figures", "gse193309")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load data -----------------------------------------------
md   <- readRDS(file.path(DATA_DIR, "GSE193309_metadata.rds"))
expr <- readRDS(file.path(DATA_DIR, "GSE193309_count_matrix.rds"))

suppressPackageStartupMessages({
  library(AnnotationDbi); library(org.Hs.eg.db)
})
raw_ids <- rownames(expr)
sym <- suppressMessages(AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = raw_ids,
  keytype = "ENTREZID", column = "SYMBOL", multiVals = "first"
))
sym[is.na(sym)] <- raw_ids[is.na(sym)]
rownames(expr) <- make.unique(toupper(sym))

# ---- Gene sets -----------------------------------------------
gene_sets <- list(
  Th1              = c("TBX21","IFNG","STAT1","IL12RB2","CXCL9","CXCL10","CXCL11","IL2","EOMES"),
  Th2              = c("GATA3","IL4","IL13","STAT6","CCL17","CCL22","IL5","IL31","IL4R"),
  Th17             = c("RORC","IL17A","IL17F","IL22","STAT3","CCL20","IL23R","IL6","TNF","IL1B"),
  Th22             = c("IL22","AHR","IL24","IL20","IL26","FGFBP1","S100A7","S100A8","S100A9"),
  IL4_IL13         = c("IL4","IL13","IL4R","IL13RA1","IL31RA","OSM","CCL26"),
  TARC_CCL17       = c("CCL17","CCL22","CCR4","CCL26","CCL27"),
  Keratinocyte_Prolif = c("KRT16","KRT17","SERPINB4","PI3","HAS3"),
  S100_Alarmins    = c("S100A7","S100A8","S100A9","S100A12","S100G"),
  Barrier_Repair   = c("FLG","FLG2","LCE3D","CLDN1","OVOL1","LOR"),
  Treg             = c("FOXP3","IL10","TGFB1","CTLA4","IL2RA"),
  AD_Core          = c("CCL27","CCL22","IL31","IL4R","SERPINB4","PI3"),
  JAK_STAT         = c("JAK1","JAK2","JAK3","TYK2",
                       "STAT1","STAT2","STAT3","STAT4","STAT5A","STAT5B","STAT6",
                       "SOCS1","SOCS3","IRF1","IRF9",
                       "IL4R","IL6R","IL13RA1","IL31RA"),
  STAT3            = c("STAT3","IL6","IL22","IL23R","RORC","SOCS3","CCL20","PI3","KRT17","S100A7"),
  STAT6            = c("STAT6","IL4","IL13","IL4R","GATA3","IL31","CCL17","CCL22","IL5","TSLP"),
  Erythrocyte      = c("HBB","HBA1","HBA2","ALAS2","GYPA","SLC4A1"),
  IFN              = c("IFI6","IFI27","IFIT1","IFIT3","ISG15","MX1"),
  IL1_Cytokines    = c("IL1A","IL1B","IL1RN","IL6","TNF","CXCL8"),
  IL12             = c("IL12A","IL12B","IL12RB1","IL12RB2","STAT4","IFNG"),
  Inflammasome     = c("NLRP3","PYCARD","CASP1","IL18","AIM2","NLRC4"),
  Skin_specific_DC = c("CD1A","CD207","FCER1A","CLEC10A","ITGAX","HLA-DRA"),
  Skin_Barrier     = c("FLG","LOR","KRT1","KRT10","CLDN1","DSG1"),
  Skin_Adhesion    = c("CDH1","DSP","JUP","PKP1","DSC1","EPCAM")
)

gene_sets <- list(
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
  Oxidative_Stress = c("NQO1","HMOX1","SOD2","CAT","GPX1","TXN","TXNRD1"),
  Microbial_Defense = c("DEFB4A","DEFB103A","S100A7","S100A8","S100A9","LYZ","LCN2","RETN"),
  Staphylococcal_Response = c("S100A7","S100A8","S100A9","IL1A","IL1B","CXCL8","DEFB4A"),
  Antimicrobial_Peptides = c("DEFB4A","DEFB103A","LCN2","S100A7","S100A8","S100A9","RNASE7"),
  TLR_Signaling = c("TLR2","TLR4","MYD88","IRAK1","IRAK4","TRAF6","NFKB1"),
  PRR_Sensing = c("TLR2","TLR4","NOD1","NOD2","MYD88","TRIF","DDX58","IFIH1"),
  NFkB_Signaling = c("NFKB1","NFKBIA","RELA","TNF","IL1B","TRAF6","IKBKB"),
  MAPK_Signaling = c("MAPK1","MAPK3","MAPK8","MAPK14","JUN","FOS","DUSP1"),
  AP1_Activity = c("JUN","JUNB","JUND","FOS","FOSL1","FOSL2"),
  TGFB_Signaling = c("TGFB1","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4"),
  Notch_Signaling = c("NOTCH1","NOTCH2","JAG1","JAG2","DLL1","HES1"),
  WNT_Signaling = c("WNT5A","WNT7A","FZD2","FZD7","CTNNB1","TCF7L2"),
  Hedgehog_Signaling = c("SHH","PTCH1","SMO","GLI1","GLI2"),
  Extracellular_Matrix_Remodeling = c("COL1A1","COL1A2","COL3A1","FN1","MMP1","MMP3","MMP9","TIMP1","TIMP2"),
  Fibroblast_Activation = c("COL1A1","COL1A2","DCN","LUM","FN1","ACTA2","POSTN","TGFB1"),
  Angiogenesis = c("VEGFA","KDR","FLT1","ANGPT2","PECAM1","VWF"),
  BCell_Activation = c("MS4A1","CD79A","CD79B","BANK1","BLNK","SPIB","PAX5"),
  Complement = c("C3","C4A","C4B","C1QA","C1QB","C1QC","CFB","CFH"),
  Apoptosis = c("BAX","BAK1","CASP3","CASP8","FAS","FASLG","BBC3"),
  Autophagy = c("BECN1","ATG5","ATG7","MAP1LC3B","SQSTM1","ULK1"),
  ER_Stress = c("HSPA5","XBP1","ATF4","DDIT3","EIF2AK3","ERN1"),
  AD_Core = c("FLG","IL13","IL4","CCL17","CCL22","STAT6","GATA3","S100A7","S100A8","S100A9","KRT16","IL31"),
  AD_Inflammatory_Core = c("IL4","IL13","IL31","TSLP","IL33","CCL17","CCL22","IL22","IL17A","IFNG","NLRP3"),
  AD_Barrier_Core = c("FLG","FLG2","LOR","IVL","CLDN1","DSG1","DSC1","TGM1","SPINK5","ABCA12")
)

pathway_groups <- list(
  immune = c(
    "Type2_Cytokine_Signaling","Th2_Polarization","Type2_Chemokines","Epithelial_Alarmin_Response","Pruritus_Itch_Signaling",
    "JAK_STAT","STAT1_IFN_Module","STAT3_Module","STAT6_Module","Th1_Response","Th17_Response","Th22_Response","Treg_Function",
    "TCell_Activation","TCell_Costimulation","IL1_IL6_TNF_Inflammation","Inflammasome","IFN_Response","Chemokine_Migration",
    "Antigen_Presentation","Myeloid_DC_Activation","Langerhans_Cell","Macrophage_Activation","Mast_Cell_Activation",
    "Eosinophil_Activation","Neutrophil_Recruitment","BCell_Activation","Complement","TLR_Signaling","PRR_Sensing","NFkB_Signaling",
    "MAPK_Signaling","AP1_Activity","TGFB_Signaling","Notch_Signaling","WNT_Signaling","Hedgehog_Signaling","Apoptosis","Autophagy","ER_Stress"
  ),
  barrier = c(
    "Barrier_Dysfunction","Barrier_Repair","Cornified_Envelope","Epidermal_Differentiation","Tight_Junctions","Cell_Adhesion",
    "Keratinocyte_Activation","Keratinocyte_Stress","Wound_Healing","Epithelial_Migration","Lipid_Metabolism","Lipid_Barrier",
    "Oxidative_Stress","Extracellular_Matrix_Remodeling","Fibroblast_Activation","Angiogenesis","AD_Barrier_Core"
  ),
  innate = c(
    "Inflammasome","IFN_Response","IL1_IL6_TNF_Inflammation","TLR_Signaling","PRR_Sensing","NFkB_Signaling","MAPK_Signaling",
    "AP1_Activity","Neutrophil_Recruitment","Macrophage_Activation","Mast_Cell_Activation","Eosinophil_Activation",
    "Microbial_Defense","Staphylococcal_Response","Antimicrobial_Peptides","Oxidative_Stress","ER_Stress"
  )
)

# PATHWAY GROUPS for meta-analysis
pathway_groups <- list(
  immune = c("Th1","Th2","Th17","Th22","Treg","IL4_IL13","TARC_CCL17","JAK_STAT","STAT3","STAT6","IFN","IL1_Cytokines","IL12","Inflammasome","Skin_specific_DC"),
  barrier = c("Barrier_Repair","Skin_Barrier","Skin_Adhesion","Keratinocyte_Prolif","S100_Alarmins"),
  innate = c("IFN","IL1_Cytokines","Inflammasome","Skin_specific_DC","Erythrocyte"),
  signaling = c("JAK_STAT","STAT3","STAT6")
)




gene_sets <- lapply(gene_sets, function(gs) intersect(toupper(gs), rownames(expr)))
gene_sets <- gene_sets[lengths(gene_sets) >= 2]

if (length(gene_sets) == 0) stop("No gene sets matched expression rownames.")
cat(sprintf("Gene sets with >=2 matches: %d\n", length(gene_sets)))
for (nm in names(gene_sets))
  cat(sprintf("  %-20s  %d genes found\n", nm, length(gene_sets[[nm]])))

# ---- Metadata table ------------------------------------------
meta_tbl <- md %>%
  transmute(
    sample     = geo_accession,
    subject    = subject_id,
    skin_type  = as.character(skin_type),
    visit_id   = visit_id,
    visit_date = as.Date(visit_date),
    easi       = suppressWarnings(as.numeric(easi)),
    scorad     = suppressWarnings(as.numeric(scorad))
  ) %>%
  mutate(
    group = case_when(
      str_detect(skin_type, regex("^LS$",               ignore_case = TRUE)) ~ "LS",
      str_detect(skin_type, regex("^NL$",               ignore_case = TRUE)) ~ "NL",
      str_detect(skin_type, regex("^HC$|healthy|control", ignore_case = TRUE)) ~ "CTL",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(sample), !is.na(subject), !is.na(visit_date), !is.na(group)) %>%
  group_by(subject) %>%
  mutate(
    baseline_date  = min(visit_date, na.rm = TRUE),
    months_from_bl = as.numeric(visit_date - baseline_date) / 30.4375,
    time_bin = case_when(
      months_from_bl <  1.5                          ~ "BL",
      months_from_bl >= 1.5  & months_from_bl <  4.5 ~ "Month 3",
      months_from_bl >= 4.5  & months_from_bl <  7.5 ~ "Month 6",
      months_from_bl >= 7.5  & months_from_bl < 10.5 ~ "Month 9",
      months_from_bl >= 10.5 & months_from_bl < 13.5 ~ "Month 12",
      TRUE ~ NA_character_
    )
  ) %>%
  ungroup() %>%
  filter(!is.na(time_bin))

cat(sprintf("Samples after metadata filtering: %d\n", nrow(meta_tbl)))
cat("Time-bin distribution:\n")
print(table(meta_tbl$group, meta_tbl$time_bin, useNA = "ifany"))

common_samples <- intersect(colnames(expr), meta_tbl$sample)
if (length(common_samples) < 10) stop("Too few samples after metadata alignment.")
expr_use <- expr[, common_samples, drop = FALSE]
meta_use  <- meta_tbl %>% filter(sample %in% common_samples)

# ---- edgeR normalisation → log-CPM ---------------------------
counts <- round(expr_use)
storage.mode(counts) <- "integer"
dge  <- DGEList(counts = counts)
keep <- filterByExpr(dge)
dge  <- dge[keep, , keep.lib.sizes = FALSE]
dge  <- calcNormFactors(dge)
logcpm <- cpm(dge, log = TRUE, prior.count = 1)

gene_sets_filt <- lapply(gene_sets, function(gs) intersect(gs, rownames(logcpm)))
gene_sets_filt <- gene_sets_filt[lengths(gene_sets_filt) >= 2]
cat(sprintf("Gene sets after expression filtering: %d\n", length(gene_sets_filt)))

# ---- Pathway scoring (GSVA, Gaussian kernel) -----------------
if (has_gsva) {
  message("Using GSVA (Gaussian kernel) on log-CPM.")
  gsva_param <- GSVA::gsvaParam(
    exprData = logcpm, geneSets = gene_sets_filt,
    kcdf = "Gaussian", minSize = 2, maxSize = 500
  )
  gsva_res <- GSVA::gsva(gsva_param, verbose = FALSE)
} else {
  message("Using z-score averaging fallback (GSVA not installed).")
  logcpm_z <- t(scale(t(logcpm))); logcpm_z[is.na(logcpm_z)] <- 0
  gsva_res <- do.call(rbind, lapply(gene_sets_filt, function(gs)
    colMeans(logcpm_z[gs, , drop = FALSE], na.rm = TRUE)))
  rownames(gsva_res) <- names(gene_sets_filt)
}

# ---- Long-format score df ------------------------------------
score_df <- as.data.frame(gsva_res) %>%
  tibble::rownames_to_column("pathway") %>%
  pivot_longer(-pathway, names_to = "sample", values_to = "score") %>%
  inner_join(meta_use, by = "sample")

# ---- Relative proportion per sample --------------------------
# Shift each sample so all scores >= 0, then normalise to sum = 1
score_mat       <- t(gsva_res)
score_mat_shift <- t(apply(score_mat, 1, function(x) x - min(x, na.rm = TRUE)))
row_sums <- rowSums(score_mat_shift, na.rm = TRUE)
prop_mat  <- score_mat_shift / ifelse(row_sums == 0, NA_real_, row_sums)

prop_df <- as.data.frame(prop_mat) %>%
  tibble::rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "pathway", values_to = "proportion") %>%
  inner_join(meta_use, by = "sample")

# ---- Summarise by timepoint ----------------------------------
time_levels <- c("BL", "Month 3", "Month 6", "Month 9", "Month 12")

time_summary <- score_df %>%
  group_by(pathway, group, time_bin) %>%
  summarise(mean_score   = mean(score,   na.rm = TRUE),
            median_score = median(score, na.rm = TRUE),
            sd_score     = sd(score,     na.rm = TRUE), .groups = "drop") %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS")))

prop_summary <- prop_df %>%
  group_by(pathway, group, time_bin) %>%
  summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS")))

# ---- Per-subject averages for spaghetti ----------------------
plot_gsva <- score_df %>%
  group_by(pathway, subject, group, time_bin) %>%
  summarise(score = mean(score, na.rm = TRUE), .groups = "drop") %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS")))

# Per-patient colour palette — defined before plot_clin
ad_subjects    <- sort(unique(plot_gsva$subject[plot_gsva$group %in% c("LS","NL")]))
n_subj         <- length(ad_subjects)
subject_colors <- setNames(grDevices::hcl.colors(n_subj, palette = "Dark 3"), ad_subjects)

plot_gsva <- plot_gsva %>%
  mutate(subject_fct = factor(subject, levels = ad_subjects))

plot_clin <- meta_use %>%
  group_by(subject, group, time_bin) %>%
  summarise(easi   = mean(easi,   na.rm = TRUE),
            scorad = mean(scorad, na.rm = TRUE), .groups = "drop") %>%
  mutate(time_bin    = factor(time_bin, levels = time_levels),
         group       = factor(group,    levels = c("CTL","NL","LS")),
         subject_fct = factor(subject,  levels = ad_subjects))

# ============================================================
# PLOT 1 — Spaghetti: all pathways longitudinal
# ============================================================
p_gsva <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey80") +
  geom_line(
    data  = plot_gsva %>% filter(group == "CTL"),
    aes(x = time_bin, y = score, group = subject),
    color = "grey70", linewidth = 0.25, alpha = 0.6
  ) +
  geom_point(
    data  = plot_gsva %>% filter(group == "CTL"),
    aes(x = time_bin, y = score, group = subject),
    color = "grey50", size = 0.7, shape = 16, alpha = 0.7
  ) +
  geom_line(
    data = plot_gsva %>% filter(group %in% c("LS","NL")),
    aes(x = time_bin, y = score, group = subject_fct, color = subject_fct),
    linewidth = 0.5, alpha = 0.9
  ) +
  geom_point(
    data = plot_gsva %>% filter(group %in% c("LS","NL")),
    aes(x = time_bin, y = score, color = subject_fct),
    size = 1.2
  ) +
  facet_grid(pathway ~ group, scales = "free_y") +
  scale_color_manual(values = subject_colors, name = "Subject", drop = FALSE) +
  labs(x = NULL, y = if (has_gsva) "GSVA Score" else "z-score (gene-set avg)") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.key.size  = unit(0.4, "cm"),
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8, face = "bold"),
    plot.margin      = margin(5, 5, 5, 5)
  )

# ============================================================
# PLOT 1B — Focused spaghetti: Th/JAK-STAT/Barrier (NL + LS)
# Structured like EASI_SCORAD: explicit data per layer,
# global aes carries only x/y, group+color set per geom.
# ============================================================
available_pathways <- unique(plot_gsva$pathway)
pick_pathways <- function(candidates) unique(candidates[candidates %in% available_pathways])

focus_pathways <- pick_pathways(c(
  "Th1","Th2","Th17","Th22",
  "Th1_Response","Th2_Polarization","Th17_Response","Th22_Response",
  "JAK_STAT","STAT3","STAT6","STAT3_Module","STAT6_Module",
  "Keratinocyte_Prolif","Keratinocyte_Activation",
  "Barrier_Repair","Barrier_Dysfunction"
))

focus_data <- plot_gsva %>%
  filter(pathway %in% focus_pathways, group %in% c("NL","LS")) %>%
  mutate(pathway = factor(pathway, levels = focus_pathways))

p_gsva_focus <- ggplot(focus_data, aes(x = time_bin, y = score)) +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey80") +
  geom_line(aes(group = subject_fct, color = subject_fct),
            linewidth = 0.4, alpha = 0.7) +
  geom_point(aes(color = subject_fct), size = 0.9, alpha = 0.85) +
  stat_summary(aes(group = 1), fun = mean, geom = "line",
               color = "black", linewidth = 0.9) +
  stat_summary(aes(group = 1), fun = mean, geom = "point",
               color = "black", size = 1.8, shape = 18) +
  facet_grid(pathway ~ group, scales = "free_y") +
  scale_color_manual(values = subject_colors, name = "Subject", drop = FALSE) +
  labs(x = NULL, y = "GSVA Score",
       title = "Focused pathway trajectories (Th / JAK-STAT / Barrier)",
       subtitle = "Thin lines = individual subjects  |  diamond = group mean") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.key.size  = unit(0.4, "cm"),
    legend.text      = element_text(size = 7),
    legend.title     = element_text(size = 8, face = "bold"),
    plot.margin      = margin(5, 5, 5, 5)
  )

# ============================================================
# PLOT 2 — Clinical scores (EASI / SCORAD)
# ============================================================
p_clin <- plot_clin %>%
  pivot_longer(c(easi, scorad), names_to = "metric", values_to = "value") %>%
  filter(!is.na(value)) %>%
  ggplot() +
  geom_line(
    data = ~ filter(.x, group %in% c("LS","NL")),
    aes(x = time_bin, y = value, group = subject_fct, color = subject_fct),
    linewidth = 0.45, alpha = 0.95
  ) +
  geom_point(
    data = ~ filter(.x, group %in% c("LS","NL")),
    aes(x = time_bin, y = value, color = subject_fct), size = 1.25
  ) +
  geom_point(
    data = ~ filter(.x, group == "CTL"),
    aes(x = time_bin, y = value),
    color = "grey50", shape = 17, size = 1.2, alpha = 0.8
  ) +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_color_manual(values = subject_colors, name = "Subject", drop = FALSE) +
  labs(x = NULL, y = "Score") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    plot.margin      = margin(5, 5, 5, 5)
  )

# ============================================================
# PLOT 3 — Th1/Th2/Th17/Th22 GSVA score boxplot
# ============================================================
th_pathways <- pick_pathways(c(
  "Th1","Th2","Th17","Th22",
  "Th1_Response","Th2_Polarization","Th17_Response","Th22_Response"
))

p_th_box <- score_df %>%
  filter(pathway %in% th_pathways) %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS"))) %>%
  ggplot(aes(x = time_bin, y = score, fill = pathway)) +
  geom_boxplot(outlier.alpha = 0.25, linewidth = 0.4) +
  facet_wrap(~group, ncol = 3) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Timepoint", y = "GSVA Score",
       title = "Th pathway activity over time", fill = "Pathway") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

# ============================================================
# PLOT 4 — Th proportion bar: 100% per column with % labels
# ============================================================
th_prop_data <- prop_df %>%
  filter(pathway %in% th_pathways) %>%
  group_by(group, time_bin, pathway) %>%
  summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
  group_by(group, time_bin) %>%
  mutate(pct = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    time_bin = factor(time_bin, levels = time_levels),
    group    = factor(group,    levels = c("CTL","NL","LS")),
    label    = sprintf("%.1f%%", pct * 100)
  )

p_th_prop <- th_prop_data %>%
  ggplot(aes(x = time_bin, y = pct, fill = pathway)) +
  geom_col(position = "stack", width = 0.75) +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 2.5, color = "white", fontface = "bold") +
  facet_wrap(~group, ncol = 3) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0),
                     limits = c(0, 1.001)) +
  labs(x = "Timepoint", y = "Proportion (100% per column)",
       title = "Relative Th pathway share over time",
       caption = "Each column sums to 100%. Labels shown where >= 4%.",
       fill = "Pathway") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

# ============================================================
# PLOT 4B — Extended pathway relative proportion over time
# ============================================================
transition_pathways <- unique(prop_df$pathway)

transition_summary <- prop_df %>%
  filter(pathway %in% transition_pathways) %>%
  group_by(group, time_bin, pathway) %>%
  summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS"))) %>%
  group_by(group, time_bin) %>%
  mutate(rel_prop = mean_prop / sum(mean_prop, na.rm = TRUE)) %>%
  ungroup()

transition_levels <- transition_summary %>%
  group_by(pathway) %>%
  summarise(avg_rel = mean(rel_prop, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(avg_rel)) %>%
  pull(pathway)

transition_summary <- transition_summary %>%
  mutate(pathway = factor(pathway, levels = transition_levels))

transition_cols <- setNames(
  grDevices::hcl.colors(length(transition_levels), palette = "Dynamic"),
  transition_levels
)

transition_labels <- transition_summary %>%
  mutate(pct_lab = ifelse(rel_prop >= 0.03, scales::percent(rel_prop, accuracy = 1), ""))

p_transition_area <- transition_summary %>%
  ggplot(aes(x = time_bin, y = rel_prop, fill = pathway, group = pathway)) +
  geom_area(position = "stack", alpha = 0.92, color = "white", linewidth = 0.15) +
  geom_text(
    data = transition_labels,
    aes(x = time_bin, y = rel_prop, label = pct_lab, group = pathway),
    position = position_stack(vjust = 0.5),
    inherit.aes = FALSE,
    size = 2.3, color = "black", fontface = "plain"
  ) +
  facet_wrap(~group, ncol = 3) +
  scale_fill_manual(values = transition_cols, drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = "Timepoint", y = "Relative share within all scored pathways",
       title = "Pathway composition transitions over time",
       subtitle = "All scored gene sets after expression filtering",
       fill = "Pathway") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.position  = "right"
  )

p_transition_bar <- transition_summary %>%
  ggplot(aes(x = time_bin, y = rel_prop, fill = pathway)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.15) +
  geom_text(
    data = transition_labels,
    aes(x = time_bin, y = rel_prop, label = pct_lab, group = pathway),
    position = position_stack(vjust = 0.5),
    inherit.aes = FALSE,
    size = 2.4, color = "black"
  ) +
  facet_wrap(~group, ncol = 3) +
  scale_fill_manual(values = transition_cols, drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = "Timepoint", y = "Relative share within all scored pathways",
       title = "Labeled pathway composition by timepoint",
       subtitle = "Percent labels mapped to each stacked segment",
       fill = "Pathway") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    legend.position  = "right"
  )

p_transition_lines <- transition_summary %>%
  ggplot(aes(x = time_bin, y = mean_prop, color = group, group = group)) +
  geom_line(linewidth = 0.55, alpha = 0.9) +
  geom_point(size = 1.3, alpha = 0.95) +
  facet_wrap(~pathway, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c(CTL = "grey30", NL = "#1b9e77", LS = "#d95f02")) +
  labs(x = "Timepoint", y = "Mean relative proportion",
       title = "Temporal transition trajectories by pathway",
       subtitle = "Each panel tracks CTL, NL, and LS across time",
       color = "Group") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

# ============================================================
# Dominant pathway data (shared by bar, heatmap, alluvial)
# ============================================================
dominant_df <- prop_df %>%
  filter(pathway %in% transition_pathways) %>%
  group_by(sample) %>%
  slice_max(order_by = proportion, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(sample, subject, group, time_bin, dominant_pathway = pathway)

dom_wide <- dominant_df %>%
  dplyr::select(subject, group, time_bin, dominant_pathway) %>%
  distinct() %>%
  pivot_wider(names_from = time_bin, values_from = dominant_pathway,
              values_fn = dplyr::first)

# ============================================================
# PLOT 6A — Stacked bar: dominant pathway frequency per timepoint
# ============================================================
dom_freq <- dominant_df %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS"))) %>%
  group_by(group, time_bin, dominant_pathway) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(group, time_bin) %>%
  mutate(pct = n / sum(n)) %>%
  ungroup() %>%
  mutate(label = ifelse(pct >= 0.05, sprintf("%.0f%%", pct * 100), ""))

p_dom_bar <- dom_freq %>%
  ggplot(aes(x = time_bin, y = pct, fill = dominant_pathway)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 2.5, color = "white", fontface = "bold") +
  facet_wrap(~group, ncol = 3) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0),
                     limits = c(0, 1.001)) +
  labs(x = "Timepoint", y = "% of subjects",
       title = "Dominant pathway frequency over time",
       caption = "Each column = % of subjects for whom this pathway had the highest relative activity.",
       fill = "Dominant pathway") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

# ============================================================
# PLOT 6B — Transition heatmap: from → to between consecutive timepoints
# ============================================================
trans_pairs <- dominant_df %>%
  mutate(time_bin = factor(time_bin, levels = time_levels),
         group    = factor(group,    levels = c("CTL","NL","LS"))) %>%
  arrange(subject, group, time_bin) %>%
  group_by(subject, group) %>%
  mutate(to_pathway  = lead(dominant_pathway),
         from_time   = as.character(time_bin),
         to_time     = as.character(lead(time_bin)),
         pair_label  = ifelse(!is.na(to_time),
                              paste0(from_time, " → ", to_time), NA)) %>%
  filter(!is.na(to_pathway)) %>%
  ungroup()

pair_levels <- c("BL → Month 3","Month 3 → Month 6",
                 "Month 6 → Month 9","Month 9 → Month 12")

trans_counts <- trans_pairs %>%
  filter(pair_label %in% pair_levels) %>%
  mutate(pair_label = factor(pair_label, levels = pair_levels)) %>%
  group_by(group, pair_label, dominant_pathway, to_pathway) %>%
  summarise(n = n(), .groups = "drop")

p_trans_heat <- trans_counts %>%
  ggplot(aes(x = to_pathway, y = dominant_pathway, fill = n)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(n > 0, n, "")), size = 2.5) +
  facet_grid(group ~ pair_label) +
  scale_fill_gradient(low = "white", high = "#d95f02", name = "N subjects") +
  labs(x = "To pathway", y = "From pathway",
       title = "Dominant pathway transition counts between consecutive timepoints") +
  theme_bw(base_size = 8) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    panel.grid       = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.text.y      = element_text(size = 7)
  )

# ============================================================
# OPTIONAL — Alluvial: dominant pathway transitions
# ============================================================
p_alluvial <- NULL
if (has_ggalluvial) {
  library(ggalluvial)

  dom_wide_complete <- dom_wide %>%
    filter(!is.na(BL), !is.na(`Month 3`))

  if (nrow(dom_wide_complete) > 0) {
    alluvial_df <- dom_wide_complete %>% mutate(freq = 1L)

    alluvial_df <- alluvial_df %>%
      mutate(group = factor(group, levels = c("CTL","NL","LS")))

    p_alluvial <- tryCatch(
      ggplot(alluvial_df,
             aes(axis1 = BL, axis2 = `Month 3`, axis3 = `Month 6`,
                 axis4 = `Month 9`, axis5 = `Month 12`, y = freq)) +
        geom_alluvium(aes(fill = BL), width = 0.2, alpha = 0.6, na.rm = TRUE) +
        geom_stratum(aes(fill = after_stat(stratum)),
                     width = 0.2, color = "white", linewidth = 0.3, na.rm = TRUE) +
        geom_text(stat = "stratum",
                  aes(label = paste0(after_stat(stratum), "\n",
                                     scales::percent(after_stat(prop), accuracy = 1))),
                  size = 2.1, lineheight = 0.85, na.rm = TRUE) +
        facet_wrap(~group, ncol = 1, strip.position = "left") +
        scale_x_discrete(
          limits = c("BL","Month 3","Month 6","Month 9","Month 12"),
          expand = c(0.15, 0.15)
        ) +
        labs(x = "Timepoint", y = NULL,
             title = "Dominant pathway transitions (BL → Month 3 → Month 6 → Month 9 → Month 12)",
             fill = "Dominant pathway") +
        theme_bw(base_size = 9) +
        theme(panel.grid    = element_blank(),
              axis.text.y   = element_blank(),
              axis.ticks.y  = element_blank(),
              strip.placement = "outside",
              strip.background = element_rect(fill = "white", color = "black"),
              strip.text.y.left = element_text(angle = 0, face = "bold", size = 9),
              plot.margin   = margin(5, 20, 5, 5)) +
        coord_cartesian(clip = "off"),
      error = function(e) { message("Alluvial skipped: ", conditionMessage(e)); NULL }
    )
  }
}

# ============================================================
# PLOT 5 — Mean GSVA score heatmap
# ============================================================
p_heatmap <- time_summary %>%
  filter(!is.na(time_bin)) %>%
  ggplot(aes(x = time_bin, y = pathway, fill = mean_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~group, ncol = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D",
                       midpoint = 0, name = "Mean\nGSVA") +
  labs(x = "Timepoint", y = NULL,
       title = "Mean GSVA score by pathway, group and timepoint") +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_rect(fill = "white", color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    panel.grid       = element_blank()
  )

# ============================================================
# Mixed model: Th pathways ~ timepoint + (1|subject)
# ============================================================
if (has_lme4 && length(th_pathways) > 0) {
  library(lme4); library(lmerTest)
  cat("\n---- Mixed model: Th pathway ~ timepoint + (1|subject) ----\n")
  lme_dat <- score_df %>%
    filter(pathway %in% th_pathways, group == "LS") %>%
    mutate(time_bin = factor(time_bin, levels = time_levels))

  lme_results <- lapply(th_pathways, function(pw) {
    d <- filter(lme_dat, pathway == pw)
    if (length(unique(d$subject)) < 3 || nrow(d) < 6) return(NULL)
    fit <- tryCatch(
      lmer(score ~ time_bin + (1 | subject), data = d, REML = TRUE),
      error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)
    cat(sprintf("\n  Pathway: %s (LS)\n", pw))
    print(summary(fit)$coefficients)
    fit
  })
  names(lme_results) <- th_pathways
} else {
  cat("\nlme4/lmerTest not installed; skipping mixed model.\n")
  lme_results <- NULL
}

# ============================================================
# Save outputs
# ============================================================
out_gsva_png         <- file.path(out_dir, "GSE193309_longitudinal_GSVA_spaghetti.png")
out_gsva_focus       <- file.path(out_dir, "GSE193309_longitudinal_GSVA_spaghetti_focus.png")
out_clin_png         <- file.path(out_dir, "GSE193309_longitudinal_EASI_SCORAD.png")
out_th_box           <- file.path(out_dir, "GSE193309_Th_boxplot.png")
out_th_prop          <- file.path(out_dir, "GSE193309_Th_proportion_bar.png")
out_transition_area  <- file.path(out_dir, "GSE193309_pathway_transition_area_labeled.png")
out_transition_bar   <- file.path(out_dir, "GSE193309_pathway_transition_bar_labeled.png")
out_transition_lines <- file.path(out_dir, "GSE193309_pathway_transition_lines.png")
out_heatmap          <- file.path(out_dir, "GSE193309_pathway_heatmap.png")
out_dom_bar          <- file.path(out_dir, "GSE193309_dominant_pathway_bar.png")
out_trans_heat       <- file.path(out_dir, "GSE193309_dominant_pathway_transition_heatmap.png")
out_alluvial         <- file.path(out_dir, "GSE193309_dominant_pathway_alluvial.png")
out_combined         <- file.path(out_dir, "GSE193309_longitudinal_combined.png")
out_pdf              <- file.path(out_dir, "GSE193309_longitudinal_combined.pdf")
out_tsv              <- file.path(out_dir, "GSE193309_longitudinal_derived_metadata.tsv")
out_scores           <- file.path(out_dir, "GSE193309_gsva_scores_long.tsv")
out_props            <- file.path(out_dir, "GSE193309_pathway_proportions_long.tsv")
out_transition_tsv   <- file.path(out_dir, "GSE193309_pathway_transition_summary.tsv")

ggsave(out_gsva_png,         p_gsva,            width = 16, height = 14, dpi = 300)
ggsave(out_gsva_focus,       p_gsva_focus,      width = 14, height = 12, dpi = 300)
ggsave(out_clin_png,         p_clin,            width = 4,  height = 6,  dpi = 300)
ggsave(out_th_box,           p_th_box,          width = 10, height = 5,  dpi = 300)
ggsave(out_th_prop,          p_th_prop,         width = 10, height = 5,  dpi = 300)
ggsave(out_transition_area,  p_transition_area, width = 18, height = 10, dpi = 300)
ggsave(out_transition_bar,   p_transition_bar,  width = 18, height = 10, dpi = 300)
ggsave(out_transition_lines, p_transition_lines,width = 18, height = 24, dpi = 300)
ggsave(out_heatmap,          p_heatmap,         width = 14, height = 14, dpi = 300)
ggsave(out_dom_bar,          p_dom_bar,         width = 12, height = 5,  dpi = 300)
ggsave(out_trans_heat,       p_trans_heat,      width = 16, height = 8,  dpi = 300)

if (!is.null(p_alluvial))
  tryCatch(ggsave(out_alluvial, p_alluvial, width = 10, height = 14, dpi = 300),
           error = function(e) message("Alluvial save skipped: ", conditionMessage(e)))

write.table(meta_use %>% arrange(subject, visit_date),
            out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(score_df %>% arrange(pathway, subject, time_bin),
            out_scores, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(prop_df %>% arrange(pathway, subject, time_bin),
            out_props, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(transition_summary %>% arrange(pathway, group, time_bin),
            out_transition_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

if (has_patchwork) {
  library(patchwork)
  final_plot <- p_gsva_focus + p_clin + plot_layout(widths = c(5, 1.2))
  ggsave(out_combined, final_plot, width = 18, height = 12, dpi = 300)
  tryCatch({
    tryCatch(
      ggsave(out_pdf, final_plot, width = 18, height = 12, device = cairo_pdf),
      error = function(e) {
        message("cairo_pdf unavailable, trying standard PDF.")
        ggsave(out_pdf, final_plot, width = 18, height = 12, device = "pdf")
      }
    )
  }, error = function(e) {
    message("PDF save skipped (file may be open): ", conditionMessage(e))
  })
}

cat("\nSaved:\n")
saved_files <- c(
  out_gsva_png, out_gsva_focus, out_clin_png, out_th_box, out_th_prop,
  out_transition_area, out_transition_bar, out_transition_lines, out_heatmap,
  out_dom_bar, out_trans_heat,
  if (!is.null(p_alluvial)) out_alluvial,
  out_tsv, out_scores, out_props, out_transition_tsv,
  if (has_patchwork) c(out_combined, out_pdf)
)
for (f in saved_files) cat(" -", f, "\n")
