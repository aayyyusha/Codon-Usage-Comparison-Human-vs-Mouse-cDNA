###############################################
# Comparative Codon Usage: Human, Mouse
###############################################

# Load libraries
library(Biostrings)
library(dplyr)
library(ggplot2)
library(plotly)
library(tidyr)
library(nortest)

# -----------------------------
# 1. Define genome files
# -----------------------------
genomes <- list(
  Human = "Homo_sapiens.GRCh38.cdna.all.fa",
  Mouse = "Mus_musculus.GRCm39.cdna.all.fa"
  
)

# -----------------------------
# 2. Function to extract codons from ATG → stop
# -----------------------------
extract_cds_codons <- function(seq) {
  s <- as.character(seq)
  start_pos <- regexpr("ATG", s)[1]
  if (start_pos == -1) return(character(0))
  coding_seq <- substring(s, start_pos)
  codons <- substring(coding_seq,
                      seq(1, nchar(coding_seq), 3),
                      seq(3, nchar(coding_seq), 3))
  codons <- codons[nchar(codons) == 3]
  stops <- c("TAA", "TAG", "TGA")
  stop_index <- which(codons %in% stops)
  if (length(stop_index) > 0) codons <- codons[1:min(stop_index)]
  return(codons)
}

# Genetic code mapping
codon_table <- GENETIC_CODE
aa_df <- data.frame(codon = names(codon_table), aa = as.vector(codon_table))

# -----------------------------
# 3. Process genomes
# -----------------------------
results_list <- list()
top_bottom_list <- list()

for (genome_name in names(genomes)) {
  cat("\nProcessing genome:", genome_name, "\n")
  fasta_file <- genomes[[genome_name]]
  cdna_seqs <- readDNAStringSet(fasta_file)
  
  # Extract codons
  all_codons <- unlist(lapply(cdna_seqs, extract_cds_codons), use.names = FALSE)
  
  codon_df <- data.frame(codon = all_codons) %>%
    count(codon, name = "obs_count") %>%
    inner_join(aa_df, by = "codon")
  
  # RSCU calculation
  rscu_df <- codon_df %>%
    group_by(aa) %>%
    mutate(expected = sum(obs_count) / n(),
           RSCU = obs_count / expected) %>%
    ungroup() %>%
    mutate(aa2 = ifelse(codon %in% c("TAA","TAG","TGA"), "*", aa))
  
  results_list[[genome_name]] <- rscu_df
  
  # Histogram
  print(
    ggplot(rscu_df, aes(x = RSCU)) +
      geom_histogram(binwidth = 0.25, fill = "steelblue", color = "black") +
      labs(title = paste0(genome_name, ": RSCU Distribution"), x = "RSCU", y = "Frequency") +
      theme_minimal()
  )
  
  # ----------------------------------------
  # Histogram: Normality Test
  # Interpretation:if p > 0.05: RSCU likely normally distributed.
  # p < 0.05: Reject normality, RSCU not normally distributed.
  # Q plot should show points close to the line if normal.
  # ----------------------------------------
  # Anderson-Darling test (requires nortest package)
  ad_test <- ad.test(rscu_df$RSCU)
  print(ad_test)
  
  # Check p-value and print interpretation
  if(ad_test$p.value > 0.05){
    print("RSCU Distribution is normal")
  } else {
    print("RSCU Distribution is not normal")
  }
  
  # ----------------------------------------
  # QQ Plot (visual check for normality)
  # ----------------------------------------
  print(ggplot(rscu_df, aes(sample = RSCU)) +
    stat_qq(color = "darkred") +
    stat_qq_line(color = "black") +
    labs(
      title = "Q-Q Plot of RSCU Values",
      x = "Theoretical Quantiles",
      y = "Sample Quantiles"
    ) +
    theme_minimal())
  
  # Add indicator column
  rscu_df <- rscu_df %>%
    mutate(RSCU_one = RSCU == 1)
  
  # Barplot
  print(
    ggplot(rscu_df, aes(x = reorder(codon, RSCU), y = RSCU, fill = aa)) +
      geom_bar(stat = "identity") +
      coord_flip() +
      labs(title = paste0(genome_name, ": Codon Usage (RSCU)"),
           x = "Codon",
           y = "RSCU") +
      theme_minimal()
  )
  
  # Heatmap + interactive
  heat_plot <- ggplot(rscu_df, aes(x = aa2, y = codon, fill = RSCU,
                                   text = paste0("Codon: ", codon,
                                                 "<br>Amino Acid: ", aa2,
                                                 "<br>RSCU: ", round(RSCU, 3)))) +
    geom_tile(color = "white") +  # base heatmap tiles
    # Overlay rectangle outlines for codons with RSCU == 1
    geom_tile(data = subset(rscu_df, RSCU_one == TRUE),
              aes(x = aa2, y = codon),
              fill = NA, color = "grey", size = 0.6, inherit.aes = FALSE) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 1) +
    labs(title = paste0(genome_name, ": RSCU Heatmap"),
         x = "Amino Acid", y = "Codon", fill = "RSCU") +
    theme_minimal()
  
  # Print static and interactive plots
  print(heat_plot)
  print(ggplotly(heat_plot, tooltip = "text"))
  
  # Store most & least used codons *with RSCU*
  codon_table_df <- rscu_df %>%
    group_by(aa2) %>%
    summarize(
      most_used = codon[which.max(RSCU)],
      most_used_RSCU = RSCU[which.max(RSCU)],
      least_used = codon[which.min(RSCU)],
      least_used_RSCU = RSCU[which.min(RSCU)]
    ) %>%
    ungroup() %>%
    mutate(Genome = genome_name)
  
  top_bottom_list[[genome_name]] <- codon_table_df
}

# -----------------------------
# 4. Comparison table w/ Codon (RSCU)
# -----------------------------
comparison_df <- bind_rows(top_bottom_list) %>%
  mutate(
    most_used = paste0(most_used, " (", round(most_used_RSCU, 3), ")"),
    least_used = paste0(least_used, " (", round(least_used_RSCU, 3), ")")
  ) %>%
  select(Genome, aa2, most_used, least_used) %>%
  pivot_longer(cols = c(most_used, least_used),
               names_to = "Usage",
               values_to = "Codon_RSCU") %>%
  unite("Genome_Usage", Genome, Usage, sep = "_") %>%
  pivot_wider(names_from = aa2, values_from = Codon_RSCU)

cat("\nComparison Table:\n")
print(comparison_df)

# Save CSV
write.csv(comparison_df, "codon_RSCU_comparison.csv", row.names = FALSE)
cat("\nSaved: codon_RSCU_comparison.csv\n")