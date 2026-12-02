# ==============================================================================
# 02_GH_Identification_Pipeline.R
# Description: Identifies GH candidates, validates domains via InterProScan,
#              removes false positives, assigns subclasses, and prepares 
#              files for MEGA 12.
# Inputs: mango_TA4_proteins_primaryTranscriptsOnly.fasta, gh_ids.txt, 
#         rename_map.tsv, M_indica_proteome.faa, GH9_refs.faa, GH18_refs.faa, GH19_refs.faa
# Outputs: Table1_FINAL_with_class.tsv, GH9_tree_input.fasta, GH18_tree_input.fasta, 
#          GH19_tree_input.fasta
# ==============================================================================

# 1. Load Libraries
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("Biostrings", quietly = TRUE)) BiocManager::install("Biostrings")
if (!requireNamespace("rBLAST", quietly = TRUE)) {
  install.packages("remotes")
  remotes::install_url("https://github.com/mhahsler/rBLAST/archive/refs/heads/master.tar.gz")
}
library(Biostrings)
library(rBLAST)
library(dplyr)

# 2. Extract Queries from Tommy Atkins
proteome_TA <- readAAStringSet("mango_TA4_proteins_primaryTranscriptsOnly.fasta")
ids <- readLines("gh_ids.txt")
matches <- sapply(names(proteome_TA), function(header) any(sapply(ids, grepl, header)))
gh_queries <- proteome_TA[matches]
writeXStringSet(gh_queries, "GH_queries_raw.faa")

# 3. Clean and Rename Headers
gh <- readAAStringSet("GH_queries_raw.faa")
clean_ids <- sapply(strsplit(names(gh), " "), `[`, 1)
map <- read.table("rename_map.tsv", header=FALSE, sep="\t")
new_names <- map$V2[match(clean_ids, map$V1)]
new_names[is.na(new_names)] <- clean_ids[is.na(new_names)]
names(gh) <- new_names
writeXStringSet(gh, "GH_queries.faa")

# 4. rBLAST Search against Hong Xiang Ya
queries <- readAAStringSet("GH_queries.faa")
makeblastdb("M_indica_proteome.faa", dbtype = "prot")
db <- blast(db = "M_indica_proteome.faa", type = "blastp")
res_df <- predict(db, queries)

# Rename rBLAST columns
colnames(res_df) <- c("QueryID","SubjectID","Perc.Ident","Alignment.Length",
                      "Mismatches","Gap.Openings","Q.start","Q.end",
                      "S.start","S.end","E","Bits")

# Calculate query coverage and filter
q_lengths <- width(queries)
names(q_lengths) <- names(queries)
res_df$qcov <- (res_df$Q.end - res_df$Q.start + 1) / q_lengths[res_df$QueryID]
filtered_res <- res_df[res_df$E <= 1e-5 & res_df$qcov >= 0.5 & res_df$Perc.Ident >= 30, ]
write.table(filtered_res, "GH_blast_results.tsv", sep="\t", row.names=FALSE, quote=FALSE)

# 5. Extract Unique Candidate Sequences
res <- read.table("GH_blast_results.tsv", header=TRUE, sep="\t")
host_proteome <- readAAStringSet("M_indica_proteome.faa")
unique_candidates <- unique(res[, c("SubjectID", "QueryID")])
unique_candidates <- unique_candidates[!duplicated(unique_candidates$SubjectID), ]
clean_fasta_names <- sub(" .*", "", names(host_proteome))
match_indices <- match(unique_candidates$SubjectID, clean_fasta_names)
match_indices <- match_indices[!is.na(match_indices)]
candidate_seqs <- host_proteome[match_indices]
names(candidate_seqs) <- clean_fasta_names[match_indices]
writeXStringSet(candidate_seqs, "GH_candidates.faa")
write.table(unique_candidates, "GH_candidate_table.tsv", sep="\t", row.names=FALSE, quote=FALSE)

# 6. Merge InterProScan Results (Assuming batches were run)
candidates <- read.table("GH_candidate_table.tsv", header=TRUE, sep="\t")
# Note: Update these filenames to match your actual InterProScan output files
interpro_b1 <- read.table("iprscan_batch1.tsv", header=FALSE, sep="\t", quote="", fill=TRUE)
interpro_b2 <- read.table("iprscan_batch2.tsv", header=FALSE, sep="\t", quote="", fill=TRUE)
interpro <- rbind(interpro_b1, interpro_b2)

colnames(interpro)[1:13] <- c("SubjectID", "MD5", "Length", "Database", "Signature", 
                              "Description", "Start", "End", "Score", "Status", 
                              "Date", "InterProID", "InterProDesc")

# Extract Domains, Signal Peptides, and TM regions
domains <- interpro[interpro$Database %in% c("Pfam", "CDD"), ]
domain_summary <- domains %>% group_by(SubjectID) %>% 
  summarise(Domains = paste(unique(paste(Database, Signature, sep=":")), collapse="; "))

signalp <- interpro[interpro$Database %in% c("SignalP", "Phobius") & grepl("signal", interpro$Description, ignore.case=TRUE), ]
signal_summary <- signalp %>% group_by(SubjectID) %>% summarise(Has_SignalPeptide = "Yes")

tm <- interpro[interpro$Database == "Phobius" & grepl("transmembrane", interpro$Description, ignore.case=TRUE), ]
tm_summary <- tm %>% group_by(SubjectID) %>% summarise(Has_Transmembrane = "Yes")

table_1 <- candidates %>%
  left_join(domain_summary, by="SubjectID") %>%
  left_join(signal_summary, by="SubjectID") %>%
  left_join(tm_summary, by="SubjectID")

table_1$Has_SignalPeptide[is.na(table_1$Has_SignalPeptide)] <- "No"
table_1$Has_Transmembrane[is.na(table_1$Has_Transmembrane)] <- "No"
table_1$Domains[is.na(table_1$Domains)] <- "None"

# 7. Remove False Positives and Assign Target Families
false_positives <- c("XP_044470645.1", "XP_044470644.1", "XP_044470643.1", 
                     "XP_044471759.1", "XP_044507414.1", "XP_044488638.1")
table_1_clean <- table_1[!table_1$SubjectID %in% false_positives, ]

gh9_ids  <- table_1_clean$SubjectID[grepl("PF00759", table_1_clean$Domains)]
gh18_ids <- table_1_clean$SubjectID[grepl("PF00704", table_1_clean$Domains)]
gh19_ids <- table_1_clean$SubjectID[grepl("PF00182", table_1_clean$Domains)]

table_1_clean$Target_Family <- "Other (GH10/GH81)"
table_1_clean$Target_Family[table_1_clean$SubjectID %in% gh9_ids]  <- "GH9"
table_1_clean$Target_Family[table_1_clean$SubjectID %in% gh18_ids] <- "GH18"
table_1_clean$Target_Family[table_1_clean$SubjectID %in% gh19_ids] <- "GH19"

# 8. Prepare MEGA 12 Tree Inputs
seqs <- readAAStringSet("GH_candidates.faa")
writeXStringSet(seqs[names(seqs) %in% gh9_ids], "GH9_candidates.faa")
writeXStringSet(seqs[names(seqs) %in% gh18_ids], "GH18_candidates.faa")
writeXStringSet(seqs[names(seqs) %in% gh19_ids], "GH19_candidates.faa")

refs_gh9  <- readAAStringSet("GH9_refs.faa")
refs_gh18 <- readAAStringSet("GH18_refs.faa")
refs_gh19 <- readAAStringSet("GH19_refs.faa")

names(refs_gh9) <- sapply(names(refs_gh9), function(x) {
  if (grepl("At3g43860|SubclassA", x)) return("REF_At_GH9_SubclassA")
  if (grepl("At1g70710|SubclassB", x)) return("REF_At_GH9_SubclassB")
  if (grepl("At4g11050|SubclassC", x)) return("REF_At_GH9_SubclassC")
  if (grepl("Clostridium|Bacteria", x, ignore.case=TRUE)) return("OUTGROUP_Bacteria_GH9")
  if (grepl("Physcomitrium|Moss", x, ignore.case=TRUE)) return("OUTGROUP_Moss_GH9")
  return(x)
})
writeXStringSet(c(readAAStringSet("GH9_candidates.faa"), refs_gh9), "GH9_tree_input.fasta")

names(refs_gh18) <- sapply(names(refs_gh18), function(x) {
  if (grepl("NP_001319999|NP_001320000|NP_001319998|NP_193710", x)) return("REF_At_GH18_1")
  if (grepl("TEW93018|Serratia", x, ignore.case=TRUE)) return("OUTGROUP_Bacteria")
  if (grepl("NP_010848|Saccharomyces", x, ignore.case=TRUE)) return("OUTGROUP_Fungi")
  return(x)
})
writeXStringSet(c(readAAStringSet("GH18_candidates.faa"), refs_gh18), "GH18_tree_input.fasta")

names(refs_gh19) <- sapply(names(refs_gh19), function(x) {
  if (grepl("AEC10291", x)) return("REF_At_GH19_ClassI")
  if (grepl("AAA32768", x)) return("REF_At_GH19_ClassII")
  if (grepl("AEE78295", x)) return("REF_At_GH19_ClassIV")
  if (grepl("AEC10295", x)) return("REF_At_GH19_ClassIV_2")
  if (grepl("Streptomyces|PPA43959", x, ignore.case=TRUE)) return("OUTGROUP_Bacteria")
  if (grepl("Trichoderma|AFD36222", x, ignore.case=TRUE)) return("OUTGROUP_Fungi")
  return(x)
})
writeXStringSet(c(readAAStringSet("GH19_candidates.faa"), refs_gh19), "GH19_tree_input.fasta")

# 9. Assign Subclasses using BLAST Top-Hits
all_refs <- c(refs_gh9, refs_gh18, refs_gh19)
writeXStringSet(all_refs, "All_References.faa")
makeblastdb("All_References.faa", dbtype = "prot")
ref_db <- blast(db = "All_References.faa", type = "blastp")
blast_res <- predict(ref_db, readAAStringSet("GH_candidates.faa"))

colnames(blast_res) <- c("QueryID","SubjectID","Perc.Ident","Alignment.Length",
                         "Mismatches","Gap.Openings","Q.start","Q.end",
                         "S.start","S.end","E","Bits")
top_hits <- blast_res[!duplicated(blast_res$QueryID), c("QueryID", "SubjectID")]
top_hits$Assigned_Class <- gsub("REF_At_GH9_", "", top_hits$SubjectID)
top_hits$Assigned_Class <- gsub("REF_At_GH18_", "", top_hits$Assigned_Class)
top_hits$Assigned_Class <- gsub("REF_At_GH19_", "", top_hits$Assigned_Class)
top_hits$Assigned_Class <- gsub("_[123]", "", top_hits$Assigned_Class) 
top_hits$Assigned_Class[grepl("OUTGROUP", top_hits$Assigned_Class)] <- "Divergent/Unclassified"

table_1_final <- table_1_clean %>%
  left_join(top_hits, by = c("SubjectID" = "QueryID")) %>%
  mutate(Subclass = case_when(
    Assigned_Class == "AEC10291.1" ~ "Class I",
    Assigned_Class == "AAA32768.1" ~ "Class II",
    Assigned_Class == "AEE78295.1" ~ "Class IV",
    Assigned_Class == "AEC10295.1" ~ "Class IV",
    grepl("NP_001|NP_193", Assigned_Class) ~ "Class III/V",
    Assigned_Class == "ANM65868.1" ~ "Subclass A",
    Assigned_Class == "ANM66179.1" ~ "Subclass B",
    Assigned_Class == "NP_177228.1" ~ "Subclass C", # FIXED TYPO HERE (was NP77228.1)
    Assigned_Class == "AFD36222.1" ~ "Outgroup (Fungi)",
    Assigned_Class == "XP_024358577.1" ~ "Outgroup (Moss)",
    grepl("TEW93018|PPA43959", Assigned_Class) ~ "Outgroup (Bacteria)",
    is.na(Assigned_Class) ~ "Unclassified",
    TRUE ~ Assigned_Class
  )) %>%
  select(-Assigned_Class)

write.table(table_1_final, "Table1_FINAL_with_class.tsv", sep="\t", row.names=FALSE, quote=FALSE)
print(table(table_1_final$Target_Family, table_1_final$Subclass))
