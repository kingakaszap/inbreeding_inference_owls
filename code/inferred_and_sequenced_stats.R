# libs
library(tidyverse)

# read in data
inferred_stats <- read.table("master_project/data/inferred_stats_from_0507vcf.txt", 
                             header = FALSE, comment.char = "#",
                             col.names = c("PSC", "id", "sample", "hom_ref", "het", "hom_alt",
                                           "ts", "tv", "indel", "missing", "singleton", 
                                           "depth", "col13", "col14"))

sequenced_stats <- read.table("master_project/data/sequenced_stats_from_0507vcf.txt", 
                              header = FALSE, comment.char = "#",
                              col.names = c("PSC", "id", "sample", "hom_ref", "het", "hom_alt",
                                            "ts", "tv", "indel", "missing", "singleton", 
                                            "depth", "col13", "col14"))

# load inferred IDs and remove from sequenced
inferred_ids <- readLines("master_project/data/inferred_ids.txt")
sequenced_stats_clean <- sequenced_stats %>%
  filter(!sample %in% inferred_ids)

# add source and combine
inferred_stats$source <- "inferred"
sequenced_stats_clean$source <- "sequenced"
combined_stats <- rbind(inferred_stats, sequenced_stats_clean)

# calculate proportions
combined_stats <- combined_stats %>%
  mutate(
    total = hom_ref + het + hom_alt,
    prop_hom_ref = hom_ref / total,
    prop_het = het / total,
    prop_hom_alt = hom_alt / total,
    prop_missing = missing / (total + missing)
  )

# summary
combined_stats %>%
  group_by(source) %>%
  summarise(
    mean_prop_hom_ref = mean(prop_hom_ref),
    mean_prop_het = mean(prop_het),
    mean_prop_hom_alt = mean(prop_hom_alt),
    mean_prop_missing = mean(prop_missing),
    n = n()
  )

# t tests
t.test(prop_hom_ref ~ source, data = combined_stats)
t.test(prop_het ~ source, data = combined_stats)
t.test(prop_hom_alt ~ source, data = combined_stats)
t.test(prop_missing ~ source, data = combined_stats)

# plot genotype proportions
plot_stats <- combined_stats %>%
  select(sample, source, prop_hom_ref, prop_het, prop_hom_alt) %>%
  pivot_longer(cols = starts_with("prop_"),
               names_to = "genotype_class",
               values_to = "proportion") %>%
  mutate(genotype_class = factor(genotype_class,
                                 levels = c("prop_hom_ref", "prop_het", "prop_hom_alt"),
                                 labels = c("Hom ref", "Het", "Hom alt")))

ggplot(plot_stats, aes(x = source, y = proportion, fill = source)) +
  geom_boxplot(outlier.shape = NA) +
 # geom_jitter(width = 0.2, alpha = 0.3, size = 0.5) +
  facet_wrap(~genotype_class, scales = "free_y") +
  theme_bw() +
  labs(x = "Source", y = "Proportion of genotypes", fill = "Source")
