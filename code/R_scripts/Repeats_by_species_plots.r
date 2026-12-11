# Read in the data for the plots, merge them together
repeat_summary<-read.csv("/Users/Johanna/Desktop/PRFB/Songbird_transElements/repeat_summary_v2.csv")
genome_list<-read.csv("/Users/Johanna/Desktop/PRFB/Songbird_transElements/pass_genomes_list.csv")
merged_stats<-merge(repeat_summary, genome_list, by = "species")

merged_stats <-merged_stats %>%
  mutate(Total = LINE + LTR + DNA + SINE + other + unknown + simple_repeats + Satellite + tandem_repeats)


# Read in species order (based on phylogeny)
tree <- read.tree("/Users/Johanna/Desktop/PRFB/Songbird_transElements/Passeriformes_5k_100p_rooted.newick")
tip_acc <- sub("_(\\d+)$", ".\\1", tree$tip.label)
idx <- match(tip_acc, genome_list$accession)
tree$tip.label <- genome_list$species[idx]

is_tip <- tree$edge[, 2] <= Ntip(tree)
species_order <- tree$tip.label[tree$edge[is_tip, 2]]
species_order <- gsub("_", " ", species_order)

# get data matrix for each set of chromosomes
autosomes <- subset(merged_stats, chr =="Autosomes")
Z <- subset(merged_stats, chr =="Z")
W <- subset(merged_stats, chr =="W")


colors_plot <- colorRampPalette(brewer.pal(12, "Paired"))(12)

rep_cols <- c("LINE", "LTR", "DNA", "SINE", "other", "unknown",
              "simple_repeats", "Satellite", "tandem_repeats")


# Make plot for the autosomes based on the species order in the phylogeny
autosomes_long <- autosomes %>%
  select(species, Total, Group, LongRead,all_of(rep_cols)) %>%
  arrange(LongRead != "Y", Total) %>%
  arrange(Group != "oscine", Total) %>%    # sort by oscine or suboscine
  mutate(species = fct_inorder(gsub("_", " ", species))) %>%
  pivot_longer(all_of(rep_cols), names_to = "repeat_class", values_to = "prop") %>%
  mutate(repeat_class = factor(repeat_class, levels = rev(rep_cols)))


autosomes_long$species <- factor(autosomes_long$species, levels = rev(species_order))
autosomal_byspecies<-ggplot(autosomes_long, aes(x = species, y = prop * 100, fill = repeat_class)) +
  geom_col(width = 0.85) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_fill_brewer(palette = "Paired", breaks = rep_cols) +
  labs(x = NULL, y = "Autosomal repeat content (%)", fill = "Repeat class") +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_text(face = "italic", size = 6),
        panel.grid.major.y = element_blank())
ggsave(autosomal_byspecies, file = "repeats_autosomal_byspecies_grouped_phylo_order.png", device="png", width = 7, height = 10)

# Now for the Z chromosome
Z_long <- Z %>%
  select(species, Total, LongRead, all_of(rep_cols)) %>%
  arrange(LongRead != "Y", Total) %>%    # sort by oscine or suboscine
  mutate(species = fct_inorder(gsub("_", " ", species))) %>%
  pivot_longer(all_of(rep_cols), names_to = "repeat_class", values_to = "prop") %>%
  mutate(repeat_class = factor(repeat_class, levels = rev(rep_cols)))
Z_long$species <- factor(Z_long$species, levels = rev(species_order))


Zchrom_byspecies<-ggplot(Z_long, aes(x = species, y = prop * 100, fill = repeat_class)) +
  geom_col(width = 0.85) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_fill_brewer(palette = "Paired", breaks = rep_cols) +
  labs(x = NULL, y = "Z Chromosome repeat content (%)", fill = "Repeat class") +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_text(face = "italic", size = 6),
        panel.grid.major.y = element_blank())


ggsave(Zchrom_byspecies, file = "repeats_Zchrom_byspecies.png", device="png", width = 7, height = 10)


# Now for the W chromosome
W_long <- W %>%
  select(species, Total, LongRead, all_of(rep_cols)) %>%
  arrange(LongRead != "oscine", Total) %>%    # sort by oscine or suboscine
  mutate(species = fct_inorder(gsub("_", " ", species))) %>%
  pivot_longer(all_of(rep_cols), names_to = "repeat_class", values_to = "prop") %>%
  mutate(repeat_class = factor(repeat_class, levels = rev(rep_cols)))
W_long$species <- factor(W_long$species, levels = rev(species_order))

Wchrom_byspecies<-ggplot(W_long, aes(x = species, y = prop * 100, fill = repeat_class)) +
  geom_col(width = 0.85) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_fill_brewer(palette = "Paired", breaks = rep_cols) +
  labs(x = NULL, y = "W Chromosome repeat content (%)", fill = "Repeat class") +
  theme_minimal(base_size = 10) +
  theme(axis.text.y = element_text(face = "italic", size = 6),
        panel.grid.major.y = element_blank())

ggsave(Wchrom_byspecies, file = "repeats_Wchrom_byspecies.png", device="png", width = 7, height = 10)