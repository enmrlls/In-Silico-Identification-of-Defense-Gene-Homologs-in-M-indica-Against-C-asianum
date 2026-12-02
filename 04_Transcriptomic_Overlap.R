# ==============================================================================
# 04_Transcriptomic_Overlap.R
# Description: Maps candidate genes to LOC IDs and finds overlap with the 
#              Liu et al. 2025 C. siamense DEG lists (Tables S4/S5).
# Inputs: Table1_FINAL_with_class.tsv, feature_table.txt, 12864_2025_11631_MOESM1_ESM.xlsx
# Outputs: Candidates_DEG_GO_overlap_FINAL.tsv
# ==============================================================================

library(readxl)
library(dplyr)
library(stringr)
library(tidyr)

# 1. Load Candidate Table
candidates <- read.table("Table1_FINAL_with_class.tsv", header = TRUE, sep = "\t")

# 2. Load NCBI Feature Table to map LOC <-> XP
features <- read.table("feature_table.txt", sep = "\t", header = TRUE, 
                       fill = TRUE, quote = "", comment.char = "")
colnames(features) <- gsub("^X\\.\\.|^#\\s*", "", colnames(features))

loc_xp_map <- features %>%
  filter(grepl("XP_", product_accession)) %>%
  mutate(LOC_ID = ifelse(grepl("LOC", locus_tag), locus_tag, symbol)) %>%
  filter(grepl("LOC", LOC_ID)) %>%
  select(LOC_ID, XP_ID = product_accession) %>%
  distinct()

candidates <- candidates %>% left_join(loc_xp_map, by = c("SubjectID" = "XP_ID"))

# 3. Load GO-Enrichment Tables (Liu et al. 2025)
read_go_table <- function(path, sheet, timepoint_label) {
  read_excel(path, sheet = sheet, skip = 1) %>%
    mutate(extracted = str_extract_all(`Gene IDs`, "LOC\\d+")) %>%
    unnest(extracted) %>%
    transmute(LOC_ID = extracted, GO_Term, GO_Category, Timepoint = timepoint_label) %>%
    distinct()
}

xlsx_file <- "12864_2025_11631_MOESM1_ESM.xlsx"
go_all <- bind_rows(
  read_go_table(xlsx_file, "Table S4", "3dpi"),
  read_go_table(xlsx_file, "Table S5", "5dpi")
)

# 4. Join and Summarize
summary_table <- candidates %>%
  filter(!is.na(LOC_ID)) %>%
  inner_join(go_all, by = "LOC_ID") %>%
  group_by(SubjectID, LOC_ID, Target_Family, Subclass) %>%
  summarise(
    Timepoints = paste(sort(unique(Timepoint)), collapse = "; "),
    GO_Terms   = paste(sort(unique(GO_Term)), collapse = "; "),
    .groups = "drop"
  )

# 5. Exclude Known Kinase Mis-annotations
excluded_loci <- c("LOC123200575", "LOC123227007")
summary_table_final <- summary_table %>% filter(!(LOC_ID %in% excluded_loci))

write.table(summary_table_final, "Candidates_DEG_GO_overlap_FINAL.tsv", 
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Overlapping candidates found:", nrow(summary_table_final), "\n")
