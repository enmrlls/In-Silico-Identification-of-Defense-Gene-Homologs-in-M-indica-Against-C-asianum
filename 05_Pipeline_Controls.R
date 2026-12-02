# ==============================================================================
# 05_Pipeline_Controls.R
# Description: Performs Positive, Negative, and Decoy FDR controls to validate 
#              the BLASTp identification pipeline.
# Inputs: M_indica_proteome.faa, GH_queries.faa
# Outputs: Negative_Control_Housekeeping.faa, Decoy_Proteome.faa (Console metrics)
# ==============================================================================

# 1. Load Libraries
library(Biostrings)
library(rBLAST)

# 2. Load the Mango Proteome
proteome <- readAAStringSet("M_indica_proteome.faa")

# Build the main search database
makeblastdb("M_indica_proteome.faa", dbtype = "prot")
mango_db <- blast(db = "M_indica_proteome.faa", type = "blastp")

# ==========================================
# SECTION A: POSITIVE CONTROL
# Expectation: Should return > 0 hits (Proves pipeline can find a known gene)
# ==========================================
cat("\n--- Running Positive Control ---\n")
# Held-out Arabidopsis Class I chitinase (not in our original query set)
pos_control <- AAStringSet(c("At_Chitinase" = "MAKPTSRNDRFALFFITLIFLILTVSKPVASQNCGCASDFCCSKYGYCGTTDEFCGEGCQAGPCRSSGGGGDPAVSLEGTVTPDFFNSILNQRGDCPGKGFYTHDTFMAAANSYPSFGASISKREIAAFFAHVAQETGFMCYIEEIDGPAKAASGEYCDTEKPEFPCAQGKGYYGRGAIQLSWNYNYGLCGKALDENLLASPEKVAQDQVLAFKTAFWFWTTNVRTSFKSGFGATIRAVNSRECSGGDSTAKAANRIKYFQDYCGKLGVAPGDNLTC"))

pos_res <- predict(mango_db, pos_control)
pos_filtered <- pos_res[pos_res$evalue <= 1e-5, ]
cat("Positive Control Hits (Expected: > 0):", nrow(pos_filtered), "\n")

# ==========================================
# SECTION B: NEGATIVE CONTROL
# Expectation: Should return 0 hits (Proves pipeline doesn't match random noise)
# ==========================================
cat("\n--- Running Negative Control ---\n")
# Take 5 random Mango sequences and shuffle their amino acids
set.seed(123)
random_seqs <- proteome[sample(1:length(proteome), 5)]
shuffled_seqs <- lapply(random_seqs, function(seq) {
  paste(sample(strsplit(as.character(seq), "")[[1]]), collapse = "")
})
shuffled_seqs <- AAStringSet(unlist(shuffled_seqs))
names(shuffled_seqs) <- paste0("SHUFFLED_", names(random_seqs))

neg_res <- predict(mango_db, shuffled_seqs)
neg_filtered <- neg_res[neg_res$evalue <= 1e-5, ]
cat("Negative Control Hits (Expected: 0):", nrow(neg_filtered), "\n")

# ==========================================
# SECTION C: DECOY FDR (Reversed Proteome)
# Expectation: Should return 0 hits (Proves E-value threshold is strict)
# ==========================================
cat("\n--- Running Decoy FDR Estimation ---\n")
# 1. Build the reversed proteome
reversed_proteome <- reverse(proteome)
names(reversed_proteome) <- paste0("DECOY_", names(proteome))
writeXStringSet(reversed_proteome, "Decoy_Proteome.faa")

# 2. Build the Decoy database and run BLAST
makeblastdb("Decoy_Proteome.faa", dbtype = "prot")
decoy_db <- blast(db = "Decoy_Proteome.faa", type = "blastp")

# 3. Load the original 38 queries and BLAST them against the decoy database
queries <- readAAStringSet("GH_queries.faa")
decoy_res <- predict(decoy_db, queries)

# 4. Filter and calculate FDR
decoy_filtered <- decoy_res[decoy_res$evalue <= 1e-5, ]
cat("Decoy Hits (Expected: 0):", nrow(decoy_filtered), "\n")

# Calculate empirical FDR 
# (Assuming you already know you had 881 real raw hits from the target DB)
real_hits_count <- 881 
fdr <- nrow(decoy_filtered) / real_hits_count
cat("Empirical FDR:", round(fdr * 100, 2), "%\n")