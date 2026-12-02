# ==============================================================================
# 03_Pathogen_Reciprocal_BLAST.R
# Description: Extracts PCWDEs and effectors from the C. asianum genome, then 
#              performs a reciprocal BLASTp against the Mango GH candidates.
# Inputs: GCA_009806415.1_ASM980641v1_protein.faa, GCA_009806415.1_ASM980641v1_genomic.gff, GH_candidates.faa
# Outputs: Pathogen_Virulence_Factors.faa, Reciprocal_Best_Hits.tsv
# ==============================================================================

library(dplyr)
library(stringr)
library(readr)
library(tidyr)
library(Biostrings)
library(rBLAST)

# 1. Load Pathogen FASTA + GFF
prot <- readAAStringSet("GCA_009806415.1_ASM980641v1_protein.faa")
prot_df <- data.frame(protein_id = sub(" .*", "", names(prot)), 
                      sequence = as.character(prot), stringsAsFactors = FALSE)

gff_cds <- read_tsv("GCA_009806415.1_ASM980641v1_genomic.gff", comment = "#", 
                    col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"),
                    col_types = cols(.default = "c")) %>%
  filter(type == "CDS") %>%
  mutate(protein_id = str_extract(attributes, "protein_id=[^;]+") %>% str_remove("^protein_id="),
         product    = str_extract(attributes, "product=[^;]+") %>% str_remove("^product="))

# 2. Extract Pathogen Virulence Factors
pcwde_regex    <- regex("glycoside hydrolase|pectate lyase|polygalacturonase|cellulase|xylanase|carbohydrate esterase|polysaccharide lyase|cutinase|CAZy|GH[0-9]+|PL[0-9]+|CE[0-9]+", ignore_case = TRUE)
effector_regex <- regex("LysM|CFEM|cerato-platanin|effector|avirulence|\\bAvr|small secreted|candidate secreted", ignore_case = TRUE)

pathogen_virulence <- gff_cds %>%
  filter(str_detect(product, pcwde_regex) | str_detect(product, effector_regex)) %>%
  distinct(protein_id, .keep_all = TRUE) %>%
  left_join(prot_df, by = "protein_id") %>%
  filter(!is.na(sequence))

writeXStringSet(AAStringSet(pathogen_virulence$sequence) %>% setNames(pathogen_virulence$protein_id), 
                "Pathogen_Virulence_Factors.faa")

# 3. Run Reciprocal BLAST
mango_candidates <- readAAStringSet("GH_candidates.faa")
virulence_seqs <- readAAStringSet("Pathogen_Virulence_Factors.faa")

makeblastdb("Pathogen_Virulence_Factors.faa", dbtype = "prot")
makeblastdb("GH_candidates.faa", dbtype = "prot")
pathogen_db <- blast(db = "Pathogen_Virulence_Factors.faa", type = "blastp")
mango_db    <- blast(db = "GH_candidates.faa", type = "blastp")

apply_thresholds <- function(res, query_lengths) {
  colnames(res)[1:12] <- c("QueryID","SubjectID","Perc.Ident","Alignment.Length",
                           "Mismatches","Gap.Openings","Q.start","Q.end",
                           "S.start","S.end","E","Bits")
  res %>%
    mutate(QueryID = sub(" .*", "", QueryID),
           qcov = Alignment.Length / query_lengths[QueryID] * 100) %>%
    filter(E <= 1e-5, Perc.Ident >= 30, qcov >= 50)
}

mango_lengths    <- setNames(width(mango_candidates), sub(" .*", "", names(mango_candidates)))
pathogen_lengths <- setNames(width(virulence_seqs), names(virulence_seqs))

res_fwd <- predict(pathogen_db, mango_candidates) %>% apply_thresholds(mango_lengths)
res_rev <- predict(mango_db, virulence_seqs) %>% apply_thresholds(pathogen_lengths)

# 4. Find Reciprocal Best Hits (RBH)
best_fwd <- res_fwd %>% group_by(QueryID) %>% slice_min(E, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(mango_id = QueryID, pathogen_id = SubjectID)
best_rev <- res_rev %>% group_by(QueryID) %>% slice_min(E, n = 1, with_ties = FALSE) %>%
  ungroup() %>% select(pathogen_id = QueryID, mango_id = SubjectID)

reciprocal_hits <- inner_join(best_fwd, best_rev, by = c("mango_id", "pathogen_id"))
write_tsv(reciprocal_hits, "Reciprocal_Best_Hits.tsv")
