# 2025-03 --- 2026
# finding different subsets of the pedigree, 
# based on families, and who is genotyped vs who is not.

# libraries and data ----
library(tidyverse)
library(readr)
pedigree <- read_csv("master_project/data/coreccted_consensus_pedigree.txt")
# View(pedigree)
nrow(pedigree) # 11526
str(pedigree)
# add FamilyID column to pedigree based on parents
pedigree$FamilyID <- paste(pedigree$MumId, pedigree$DadId, sep = "_")

sequenced <- read_csv("master_project/data/RingIds_seq1.txt") # individuals who are sequenced
# View(sequenced)
str(sequenced)
nrow(sequenced) # 3085

# compare sequenced with vcf - should correspond
ids_in_vcf <- readLines("master_project/data/ids_in_vcf.txt")
ids_in_vcf <- data.frame( ID = ids_in_vcf)
#View(ids_in_vcf)
nrow(ids_in_vcf) # 3102 - a bit more than in the sequenced list I got.

ids_in_new_vcf <- readLines("master_project/data/new_accuracy_test/input_vcf_ids.txt")
bad_ids <- readLines("master_project/data/new_accuracy_test/bad_ids_to_cut_from_vcf.txt")
ids_in_new_vcf <- ids_in_new_vcf[!ids_in_new_vcf %in% bad_ids]

sum(sequenced$RingId %in% ids_in_new_vcf)   # how many match
sequenced$RingId[!sequenced$RingId %in% ids_in_new_vcf] # why,??
length(ids_in_new_vcf)

# check correspondance
all(sequenced$RingId %in% ids_in_vcf$ID) # true - good

# sequenced parents with >= 2 sequenced children -----

# rows where no parental id is missing ie we know both parents identity
full_families <- pedigree %>%
  filter(!is.na(MumId) & !is.na(DadId))
nrow(full_families) # 8506

# rows where both parents are sequenced
sequenced_parents <- full_families %>% 
  filter(MumId %in% sequenced$RingId & DadId %in% sequenced$RingId)
nrow(sequenced_parents) # 3830

# nuclear families of 3, where everyone is sequenced (parents might be the same in multiple rows)
sequenced_child <- sequenced_parents %>% 
  filter(RingId %in% sequenced$RingId)
nrow(sequenced_child)
# 1767
#View(sequenced_child)
# safety check - all they are in the vcf?
all_ids_seq_child <- unique(c(sequenced_child$RingId, 
                    sequenced_child$MumId, 
                    sequenced_child$DadId))

all(all_ids_seq_child %in% ids_in_vcf$ID) # true 

# how many children associated with each sequenced parent from these families? (ie all 3 sequenced)
mum_counts <- table(sequenced_child$MumId)  # count how many times each mum appears with different sequenced child
# this can only be in rows where the dad too is sequenced
dad_counts <- table(sequenced_child$DadId) # how many times each dad appears.
# this can only be in rows where the mum too is sequenced

multiple_mums <- names(mum_counts[mum_counts >= 2])
# if a sequenced mum has multiple sequenced children in nuc.fams where the dad too is sequenced
multiple_dads <- names(dad_counts[dad_counts >= 2])
# if a sequenced dad has multiple sequenced children in nuc.fams where the mum too is sequenced

sequenced_families_2_children <- sequenced_child %>% #  rows where child and parents sequenced
  filter(MumId %in% multiple_mums & DadId %in% multiple_dads) # include parents only who appear multiple times
# (but not necessarily together.)
# potential issue: parents might occur multiple times but with different partners,
# i.e there might not be 2 children per family id, just per Parent ID.

write.csv(sequenced_families_2_children, file = "master_project/data/sequenced_families_2_children.csv", row.names = FALSE)


nrow(sequenced_families_2_children)
# 1701 children satisfy these conditions
#View(sequenced_families_2_children)
# safety check again 
all_ids_multiple_children <- unique(c(sequenced_families_2_children$RingId, 
                                      sequenced_families_2_children$MumId, 
                                      sequenced_families_2_children$DadId))
all (all_ids_multiple_children %in% ids_in_vcf$ID) # yes all these individuals are sequenced

summary <- sequenced_families_2_children %>% 
  group_by(MumId, DadId) %>% 
    tally(name = "Children")
#View(summary)
# 410 family structures. I.e. 410 unique parental combinations where both parents, and 1 (sometimes 1 but oh well) or more children
# are sequenced.

length(unique(sequenced_families_2_children$MumId)) # 303 mums present with these conditions
# so also include mums imputed based on 1 chick - good actually !

# remove mum id-s
# i.e. these are the id-s that were first input to snipar as a basis for fake imputation.
test_data_mom_removed <- sequenced_families_2_children 
test_data_mom_removed$MumId <- NA 
  
# text file of ID-s - with mother removed (remember that in pedigree, she needs to be kept)
ids_test_data_no_mum <- unique(unlist(test_data_mom_removed))
ids_test_data_no_mum <- ids_test_data_no_mum[!is.na(ids_test_data_no_mum)]
nomum_ids <- data.frame( ID = ids_test_data_no_mum )
#View(nomum_ids)
# check again with vcf 
all(nomum_ids$ID%in% ids_in_vcf$ID) 
# as per, issues were the NA-s


# write df
write.table(nomum_ids, "master_project/data/test_ids_no_mum.txt",row.names = FALSE,
            col.names = FALSE, quote = FALSE)

# triple check
final_nomum_ids <- read.table("master_project/data/test_ids_no_mum.txt",header = FALSE,stringsAsFactors = FALSE)                         

all(final_nomum_ids$V1%in% ids_in_vcf$ID)  # amazing i can finally move on :')

# Export mom id-s to have the vcf to check imputation against
# & in second run, I did it the other way round and just removed the mums but kept the whole genotype file
# for the whole rest of the population
test_data_just_mom_ids <- sequenced_families_2_children 
test_data_just_mom_ids$RingId <- NA 
test_data_just_mom_ids$DadId <- NA
test_data_just_mom_ids$FamilyID <- NA
#View(test_data_just_mom_ids)

test_data_just_mom_ids <- unique(unlist(test_data_just_mom_ids))
test_data_just_mom_ids <- test_data_just_mom_ids[!is.na(test_data_just_mom_ids)]
mum_ids <- data.frame( ID = test_data_just_mom_ids )
#View(mum_ids)
all(mum_ids$ID%in% ids_in_vcf$ID) # great

write.table(mum_ids, "master_project/data/test_mum_ids_intended.txt",row.names = FALSE, col.names = FALSE,
            quote = FALSE) # mum id-s to remove from genotype file


# 2 children 1 parent? ----
# mum sequenced, 2 children or more also sequenced, dad not sequenced----
mums <- pedigree %>% filter(MumId %in% sequenced$RingId) %>% 
  filter(RingId %in% sequenced$RingId) %>% 
  filter(!DadId %in% sequenced$RingId ) %>% na.omit()

mum_counts2 <- table(mums$MumId)
# View(mum_counts2)
multiple_mums_2 <- names(mum_counts2[mum_counts2 >= 2])
length(multiple_mums_2) # 71

filtered_mums <- mums %>%
  filter(MumId %in% multiple_mums_2)
# View(filtered_mums) 

# how many families with this setup
summary_mums <- filtered_mums %>%
  group_by(MumId, DadId) %>%
  tally(name = "count")
# View(summary_mums) # 77-2 = 75 why is it not the same as 71 before whoooo

# dad sequenced, 2 children or more also sequenced, mum not sequenced ----
dads <- pedigree %>% filter(DadId %in% sequenced$RingId) %>% 
  filter(RingId %in% sequenced$RingId) %>% 
  filter(!MumId %in% sequenced$RingId) %>% na.omit()

dad_counts2 <- table(dads$DadId)
multiple_dads2 <- names(dad_counts2[dad_counts2 >= 2])
filtered_dads <- dads %>% 
  filter(DadId %in% multiple_dads2)
# View(filtered_dads)

summary_dads <- filtered_dads %>%
  group_by(MumId, DadId) %>%
  tally(name = "count")
# View(summary_dads) # 56-7 = 49 


# where both parents missing, but 2+ children? -----
no_parents <- pedigree %>% filter(!DadId %in% sequenced$RingId) %>% 
  filter(RingId %in% sequenced$RingId) %>% 
  filter(!MumId %in% sequenced$RingId) %>%  na.omit()
# View(no_parents)
summary_noparents <- no_parents %>% group_by(FamilyID) %>% 
  tally(name = "count") %>% 
  filter(count >1)
no_parents<- no_parents %>% filter(FamilyID %in% summary_noparents$FamilyID)
nrow(summary_noparents) # 47


# how many unsequenced children in the pedigree? -----
unsequenced_children <- pedigree %>% filter(!RingId %in% sequenced$RingId)
nrow(unsequenced_children)
nrow(unsequenced_children)/nrow(pedigree) # wow 73.32 of individuals ("children") in pedigree not sequenced
 
sequenced_children <- pedigree %>% filter(RingId %in% sequenced$RingId)
nrow(sequenced_children) # 3085


# families where both parents, but not all siblings ----

# sequenced IDs as a character vector
sequenced_ids <- as.character(sequenced$RingId)

# summarise per family
family_summary <- pedigree %>% group_by(FamilyID, MumId, DadId) %>% # just for safety - should be the same grouping
  summarise(num_children = n(),
    num_sequenced_children = sum(RingId %in% sequenced_ids),
    num_unsequenced_children = sum(!(RingId %in% sequenced_ids)),
    both_parents_sequenced = all(c(MumId, DadId) %in% sequenced_ids),
    .groups = "drop")
# View(family_summary)
write.csv(family_summary, file = "master_project/data/families_summary.csv", row.names = FALSE)

not_all_children <- family_summary %>%
  filter(both_parents_sequenced, num_children > 1, num_sequenced_children > 0,num_unsequenced_children > 0)
nrow(not_all_children) # 354
View(not_all_children)
write.csv(not_all_children, file = "master_project/data/both_parents_not_all_chicks.csv", row.names = FALSE)

# id-s of the children, for grm
children_not_all <- pedigree %>%
  inner_join(not_all_children, # i wonder whats the dif between inner join and left join
             by = c("FamilyID", "MumId", "DadId"))
children_ids <- children_not_all %>% 
  pull(RingId) %>%
  unique()
writeLines(children_ids,"master_project/data/children_ids_for_grm.txt")

# make the long df for inbreeding, with children id-s

# keep only sequenced children
sequenced_children_grm <- children_not_all %>%
  filter(RingId %in% sequenced_ids)

sequenced_children_grm <- sequenced_children_grm %>%
  group_by(FamilyID, MumId, DadId) %>%
  mutate(child_number = row_number()) %>%
  ungroup()

parents_children_df_grm <- sequenced_children_grm %>%
  select(FamilyID, MumId, DadId, child_number, RingId) %>%
  pivot_wider(names_from = child_number,
    values_from = RingId,
    names_prefix = "child_")
View(parents_children_df_grm)

write.csv(parents_children_df_grm, file = "master_project/data/parents_and_sequenced_children_long_df.csv", row.names = FALSE)
# renamed later !!!!

# and now with new vcf, write the same df-----

# summarise per family
family_summary_new_vcf <- pedigree %>% group_by(FamilyID, MumId, DadId) %>% # just for safety - should be the same grouping
  summarise(num_children = n(),
            num_sequenced_children = sum(RingId %in% ids_in_new_vcf),
            num_unsequenced_children = sum(!(RingId %in% ids_in_new_vcf)),
            both_parents_sequenced = all(c(MumId, DadId) %in% ids_in_new_vcf),
            .groups = "drop")
# View(family_summary)
write.csv(family_summary_new_vcf, file = "master_project/data/families_summary_new_vcf.csv", row.names = FALSE)

not_all_children_new_vcf <- family_summary_new_vcf %>%
  filter(both_parents_sequenced, num_children > 1, num_sequenced_children > 0,num_unsequenced_children > 0)
nrow(not_all_children_new_vcf) # 306 ???
write.csv(not_all_children, file = "master_project/data/both_parents_not_all_chicks_new_vcf.csv", row.names = FALSE)


# make the long df for inbreeding, with children id-s

children_not_all_new_vcf <- pedigree %>%
  inner_join(not_all_children_new_vcf, # i wonder whats the dif between inner join and left join
             by = c("FamilyID", "MumId", "DadId"))

# keep only sequenced children
sequenced_children_grm_new_vcf <- children_not_all_new_vcf %>%
  filter(RingId %in% ids_in_new_vcf)

sequenced_children_grm_new_vcf <- sequenced_children_grm_new_vcf %>%
  group_by(FamilyID, MumId, DadId) %>%
  mutate(child_number = row_number()) %>%
  ungroup()

parents_children_df_grm_new_vcf<- sequenced_children_grm_new_vcf %>%
  select(FamilyID, MumId, DadId, child_number, RingId) %>%
  pivot_wider(names_from = child_number,
              values_from = RingId,
              names_prefix = "child_")
View(parents_children_df_grm_new_vcf)

write.csv(parents_children_df_grm_new_vcf, file = "master_project/data/new_vcf_parents_and_sequenced_children_long_df.csv", row.names = FALSE)


# but also for all families, where all chicks had been sequenced too----
any_children_new_vcf <- family_summary_new_vcf %>%
  filter(both_parents_sequenced, num_children > 0, num_sequenced_children > 0)
  nrow(any_children_new_vcf) # 306 ???
write.csv(any_children_new_vcf, file = "master_project/data/both_parents_any_chicks_new_vcf.csv", row.names = FALSE)

# make the long df for inbreeding, with children id-s

children_any_new_vcf <- pedigree %>%
  inner_join(any_children_new_vcf, # i wonder whats the dif between inner join and left join
             by = c("FamilyID", "MumId", "DadId"))

# keep only sequenced children
any_sequenced_children_grm_new_vcf <- children_any_new_vcf %>%
  filter(RingId %in% ids_in_new_vcf)

any_sequenced_children_grm_new_vcf <- any_sequenced_children_grm_new_vcf %>%
  group_by(FamilyID, MumId, DadId) %>%
  mutate(child_number = row_number()) %>%
  ungroup()

any_parents_children_df_grm_new_vcf<- any_sequenced_children_grm_new_vcf %>%
  select(FamilyID, MumId, DadId, child_number, RingId) %>%
  pivot_wider(names_from = child_number,
              values_from = RingId,
              names_prefix = "child_")
View(any_parents_children_df_grm_new_vcf)

write.csv(any_parents_children_df_grm_new_vcf, file = "master_project/data/ANY_new_vcf_parents_and_sequenced_children_long_df.csv", row.names = FALSE)



# include inferred id-s----
# read in inf mums
sequenced <- read_csv("master_project/data/RingIds_seq1.txt") # individuals who are sequenced
in_vcf <- read.table("master_project/data/ids_in_vcf.txt", header = FALSE, sep = "")
in_vcf<- in_vcf %>% dplyr::rename(RingId = V1)
inferred <- read_csv("master_project/data/ids_inferred_snipar.csv")
inferred<- as.data.frame(inferred)
str(inferred)
str(sequenced)
inferred<- inferred %>% dplyr::rename( RingId =  ID)
length(intersect(inferred$RingId, sequenced$RingId)) # LOL 108

inferred <- inferred %>%anti_join(sequenced, by = "RingId")
nrow(inferred) # 113 - will survive
length(unique(inferred$RingId))

library(readxl)
males <- read_excel("master_project/data/males_id_no_dups.xlsx")
males <- males %>% select(-families)
males <- males %>% rename(RingId = real_male)
length(unique(males$RingId)) # 90 only

all_ids_inferred <- bind_rows(inferred,males)
length(unique(all_ids_inferred$RingId))


# sequenced IDs as a character vector
inferred_ids <- as.character(all_ids_inferred$RingId)

# summarise per family
family_summary_inferred <- pedigree %>%
  group_by(FamilyID, MumId, DadId) %>%
  summarise( num_children = n(),
    num_sequenced_children = sum(RingId %in% sequenced_ids | RingId %in% inferred_ids),
    num_unsequenced_children = sum(!(RingId %in% sequenced_ids | RingId %in% inferred_ids)),
    both_parents_sequenced = all(c(MumId, DadId) %in% c(sequenced_ids, inferred_ids)),
    .groups = "drop")
# View(family_summary)
write.csv(family_summary, file = "master_project/data/families_summary.csv", row.names = FALSE)

not_all_children_inferred <- family_summary_inferred %>%
  filter(both_parents_sequenced, num_children > 1, num_sequenced_children > 0,num_unsequenced_children > 0)
nrow(not_all_children_inferred) # 455 ????
View(not_all_children_inferred)
write.csv(not_all_children, file = "master_project/data/both_parents_not_all_chicks.csv", row.names = FALSE)

newstuff <- anti_join(not_all_children_inferred, not_all_children, by = "FamilyID")
View(newstuff)
# get relatives of to-be-imputed individuals ----
inds_to_impute <- rbind(filtered_mums, filtered_dads, no_parents )
# View(inds_to_impute)
all(inds_to_impute$RingId %in% c(filtered_mums$RingId, filtered_dads$RingId, no_parents$RingId)) # safety

inds_to_impute <- inds_to_impute %>%  select(-FamilyID)
# extract individuals ID-s
inds_to_impute_vector <- unique(unlist(inds_to_impute, use.names = FALSE))
length(inds_to_impute_vector) # 903 ? 
inds_to_impute_df <- data.frame(ID = inds_to_impute_vector)
# View(inds_to_impute_df)
write.table(inds_to_impute_df, 
            "master_project/data/ids_for_imputation_all.txt",
            row.names = FALSE,
            col.names = FALSE,
            quote = FALSE)
# i dont think i actually used this.
# make the sequenced families 2 children but based on the vcf- no real diff-----

# rows where both parents are sequenced
sequenced_parents_vcf <- full_families %>% filter(MumId %in% ids_in_vcf$ID & DadId %in% ids_in_vcf$ID)
nrow(sequenced_parents_vcf) # 3844 not a huge dif

# nuclear families of 3, where everyone is sequenced (parents might be the same in multiple rows)
sequenced_child_vcf <- sequenced_parents %>% filter(RingId %in% ids_in_vcf$ID)
nrow(sequenced_child_vcf)
# 1771 basically no dif
# safety check - all they are in the vcf?
all_ids_seq_child_vcf <- unique(c(sequenced_child_vcf$RingId, 
                              sequenced_child_vcf$MumId, 
                              sequenced_child_vcf$DadId))

all(all_ids_seq_child_vcf %in% ids_in_vcf$ID) # true 

# how many children associated with each sequenced parent from these families? (ie all 3 sequenced)
mum_counts_vcf <- table(sequenced_child_vcf$MumId)  # count how many times each mum appears with different sequenced child
# this can only be in rows where the dad too is sequenced
dad_counts_vcf <- table(sequenced_child_vcf$DadId) # how many times each dad appears.
# this can only be in rows where the mum too is sequenced

multiple_mums_vcf <- names(mum_counts_vcf[mum_counts >= 2])
# if a sequenced mum has multiple sequenced children in nuc.fams where the dad too is sequenced
multiple_dads_vcf <- names(dad_counts_vcf[dad_counts >= 2])
# if a sequenced dad has multiple sequenced children in nuc.fams where the mum too is sequenced

sequenced_families_2_children_vcf <- sequenced_child_vcf %>% #  rows where child and parents sequenced
  filter(MumId %in% multiple_mums_vcf & DadId %in% multiple_dads_vcf) # include parents only who appear multiple times

write.csv(sequenced_families_2_children_vcf, file = "master_project/data/sequenced_families_2_children-BASED_ON_VCF.csv", row.names = FALSE)

nrow(sequenced_families_2_children_vcf) # 1705. cant be doing so much

summary_vcf <- sequenced_families_2_children_vcf %>% 
  group_by(MumId, DadId) %>% 
  tally(name = "Children")
View(summary_vcf) # this is still 410
# 410 family structures. I.e. 410 unique parental combinations where both parents, and 2 or more children
# are sequenced.

length(unique(sequenced_families_2_children_vcf$MumId)) # 303 mums present with these conditions

# make family df for id-ing females and their chicks-----
wide_families <- full_families %>%
  group_by(FamilyID) %>%
  mutate(child_n = row_number()) %>%   # index offspring within each family
  pivot_wider(names_from = child_n,
    values_from = RingId,
    names_prefix = "child_")
View(wide_families)
# but only with sequenced children kept,
# and also add a flag as to whether the mum and dad are sequenced.
length(ids_in_new_vcf)

wide_families_snipar <- full_families %>%
  # keep only offspring that are sequenced
  filter(RingId %in% ids_in_new_vcf) %>%
  # add flags for parents
  mutate(mum_sequenced = MumId %in% ids_in_new_vcf,
    dad_sequenced = DadId %in% ids_in_new_vcf) %>%
  
  group_by(FamilyID, MumId, DadId, mum_sequenced, dad_sequenced) %>%
  mutate(child_n = row_number()) %>%
  
  pivot_wider( names_from = child_n,values_from = RingId,
    names_prefix = "child_")
View(wide_families_snipar)  
