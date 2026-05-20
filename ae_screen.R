library(haven)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)

##### Screening
ast_screen <- read_dta("C:/Users/ZenBook/Dropbox/ADASTRA_Analysis/Data/ASTInterimScreening.dta")
ast_enrol <- read_dta("C:/Users/ZenBook/Dropbox/ADASTRA_Analysis/Data/ASTInterimEnrolment.dta")
mol_screen2 <- ast_screen %>% filter(scrdat >= "2025-01-29" & scrdat <= "2026-04-04",
                           Site %in% c("np003", "la008", "th001")) %>% arrange(scrid)
mol_enrol2 <- ast_enrol %>% filter(scrdat >= "2025-01-29" & scrdat <= "2026-04-04",
                                       Site %in% c("np003", "la008", "th001")) %>% arrange(scrid)
# Use this instead!!
mol_screen <- ast_screen %>% filter(
  (Site == "th001" & scrdat >= "2025-01-29 00:00:00" & scrdat <= "2026-04-04 00:00:00")|
    (Site=='la008' & scrdat >= "2025-04-22 00:00:00" & scrdat <= "2026-04-04 00:00:00")|
    (Site=='np003' & scrdat >= "2025-04-24 00:00:00" & scrdat <= "2026-04-04 00:00:00")) %>% arrange(scrid)
mol_enrol <- ast_enrol %>% filter(
  (Site == "th001" & scrdat >= "2025-01-29 00:00:00" & scrdat <= "2026-04-04 00:00:00")|
  (Site=='la008' & scrdat >= "2025-04-22 00:00:00" & scrdat <= "2026-04-04 00:00:00")|
    (Site=='np003' & scrdat >= "2025-04-24 00:00:00" & scrdat <= "2026-04-04 00:00:00")) %>% arrange(scrid)

# Extract patients whose screening data are not here
# nepal = 79 (molnupiravir) 
# thailand = 489 506 508 510 516 561 568 581 595 600 609 618 624 683 686 687 691 856
# not in SHINY screen data yet 
# nepal 85 93 96 98 100 101 102 103 104 105 109 110 and if theere is any after this pls lmk
# thailand 949 950 954 1004 1008 and if there is any after this pls lmk
# laos has some screening but not shown in SHINY, not sure where the latest screening is now
missing_scrid_long <- mol_screen %>%
  mutate(
    scrid_num = as.integer(str_extract(scrid, "\\d+$"))
  ) %>%
  group_by(Site) %>%
  summarise(
    missing_num = list(setdiff(
      seq(min(scrid_num, na.rm = TRUE),
          max(scrid_num, na.rm = TRUE)),
      scrid_num
    )),
    .groups = "drop"
  ) %>%
  unnest(missing_num)

missing_scrid_long

# Extract patients who fail screening
mol_fail_screen <- mol_screen %>% filter(is.na(ieenryn))

# Extract reasons for failure for each patient
fail_detail <- mol_fail_screen %>%
  select(scrid, ieage:exvacc) %>%
  select(-ie_ageyr, -ie_agemo, -expregrs) %>%
  mutate(across(-scrid, as.numeric)) %>%
  pivot_longer(
    cols = -scrid,
    names_to = "criterion",
    values_to = "value"
  ) %>%
  filter(
    (str_starts(criterion, "ie") & value == 0) |
      (str_starts(criterion, "ex") & value == 1)
  )

# Some patients reappear
fail_detail_dup <- fail_detail %>%
  group_by(scrid) %>%
  filter(n() > 1) %>%
  ungroup()
molpax_fail_screen %>% filter(scrid %in% fail_detail_dup$scrid)

fail_detail_nodup <- fail_detail %>%
  group_by(scrid) %>%
  filter(n() == 1) %>%
  ungroup()

##### Missing qPCR
# Nepal has a lot, starting from 50 onward -- Songkran BRB
# Laos all done
# Thailand 859 862 1001 onward (DOUBLE CHECK)
##### AE/SAE
molpax_dat <- read_csv("D:/PLATCOV-Molnupiravir-Paxlovid-Combination/Analysis_Data/MolPax_combination_analysis.csv")
IDs <- unique(molpax_dat$ID)

plt_ae <- read_dta("C:/Users/ZenBook/Dropbox/PLATCOV_Analysis/Data/InterimAE.dta")
plt_sae <- read_dta("C:/Users/ZenBook/Dropbox/PLATCOV_Analysis/Data/PLATCOV_SAE.dta")
plt_ae_molpax <- plt_ae %>% filter(Label %in% IDs)

trt_lookup <- molpax_dat %>%
  select(ID, Trt) %>%
  distinct()

plt_ae_molpax <- plt_ae_molpax %>%
  mutate(Label = as.character(Label)) %>%
  left_join(
    trt_lookup %>% mutate(ID = as.character(ID)),
    by = c("Label" = "ID")
  )

table(plt_ae_molpax$Trt, plt_ae_molpax$ae_rel)
table(plt_ae_molpax$Trt, plt_ae_molpax$ae_higrad)

# Grade 3 or worse
plt_ae_molpax_gr3 <- plt_ae_molpax %>% filter(ae_higrad >= 3)

# Not NSD
plt_ae_molpax_study_drug <- plt_ae_molpax %>% filter(Trt != "No Study Drug")
table(plt_ae_molpax_study_drug$Trt) # Right now miss 100 rows for ae_rel

# NSD (7, all grade 3)
plt_ae_molpax_nsd <- plt_ae_molpax %>% filter(Trt == "No Study Drug")

# Look at those that are related, right now miss 100 rows which need to be explored more
plt_ae_molpax_rel <- plt_ae_molpax %>% filter(ae_rel != 1)
table(plt_ae_molpax_rel$Trt)

plt_ae_molpax_rel_isna <- plt_ae_molpax %>% filter(is.na(ae_rel))
write.csv(plt_ae_molpax_rel_isna, "D:/PLATCOV-Molnupiravir-Paxlovid-Combination/plt_ae_molpax_no_relation.csv",
          row.names = F, quote = F)
plt_ae_molpax_highgrad_isna <- plt_ae_molpax %>% filter(is.na(ae_higrad))
write.csv(plt_ae_molpax_highgrad_isna, "D:/PLATCOV-Molnupiravir-Paxlovid-Combination/plt_ae_molpax_no_severity.csv",
          row.names = F, quote = F)

# Create ae_final column for ae tabulation
plt_ae_molpax_rel2 <- plt_ae_molpax_rel %>%
  mutate(
    ae_symp_label   = as.character(as_factor(ae_symp)),
    ae_lababn_label = as.character(as_factor(ae_lababn)),
    ae_term_clean   = str_squish(as.character(ae_term)),
    ae_term_clean   = na_if(ae_term_clean, "")
  ) %>%
  mutate(
    ae_final = case_when(
      !is.na(ae_term_clean) ~ ae_term_clean,
      !is.na(ae_symp_label) & ae_symp_label != "N/A" ~ ae_symp_label,
      !is.na(ae_lababn_label) & ae_lababn_label != "N/A" ~ ae_lababn_label,
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(
    ae_final = str_to_lower(ae_final),   # standardise case first
    ae_final = str_squish(ae_final)
  ) %>%
  mutate(
    ae_final = case_when(
      ae_final %in% c("bitter tatse", "bitter taste", "dysgeusia") ~ "dysgeusia",
      ae_final %in% c("dry mouth", "dry mouth") ~ "dry mouth",
      ae_final %in% c("fibrinogen decreased", "fibriogen decreased") ~ "fibrinogen decreased",
      ae_final %in% c("mouth ucer", "mouth ulcer") ~ "mouth ulcer",
      TRUE ~ ae_final
    )
  )

plt_ae_molpax_rel_tab <- table(plt_ae_molpax_rel2$Trt, plt_ae_molpax_rel2$ae_final)
View(plt_ae_molpax_rel_tab)


plt_ae_molpax2 <- plt_ae_molpax %>% filter(Trt != "No Study Drug") %>%
  mutate(
    ae_symp_label   = as.character(as_factor(ae_symp)),
    ae_lababn_label = as.character(as_factor(ae_lababn)),
    ae_term_clean   = str_squish(as.character(ae_term)),
    ae_term_clean   = na_if(ae_term_clean, "")
  ) %>%
  mutate(
    ae_final = case_when(
      !is.na(ae_term_clean) ~ ae_term_clean,
      !is.na(ae_symp_label) & ae_symp_label != "N/A" ~ ae_symp_label,
      !is.na(ae_lababn_label) & ae_lababn_label != "N/A" ~ ae_lababn_label,
      TRUE ~ NA_character_
    )
  ) %>%
  mutate(
    ae_final = str_to_lower(ae_final),   # standardise case first
    ae_final = str_squish(ae_final)
  ) %>%
  mutate(
    ae_final = case_when(
      ae_final %in% c("bitter tatse", "bitter taste", "dysgeusia") ~ "dysgeusia",
      ae_final %in% c("dry mouth", "dry mouth") ~ "dry mouth",
      ae_final %in% c("fibrinogen decreased", "fibriogen decreased") ~ "fibrinogen decreased",
      ae_final %in% c("mouth ucer", "mouth ulcer") ~ "mouth ulcer",
      TRUE ~ ae_final
    )
  )

plt_ae_molpax_tab <- table(plt_ae_molpax2$Trt, plt_ae_molpax2$ae_final)
View(plt_ae_molpax_tab)

write.csv(plt_ae_molpax_tab, "D:/PLATCOV-Molnupiravir-Paxlovid-Combination/plt_ae_molpax_tab.csv",
          row.names = F, quote = F)
write.csv(plt_ae_molpax_rel_tab, "D:/PLATCOV-Molnupiravir-Paxlovid-Combination/plt_ae_molpax_rel_tab.csv",
          row.names = F, quote = F)

# SAE
plt_sae_molpax <- plt_ae_molpax %>% filter(ae_serious != 0)

write.csv(plt_sae_molpax, "D:/PLATCOV-Molnupiravir-Paxlovid-Combination/plt_sae_molpax.csv",
          row.names = F, quote = F)
attr(plt_sae_molpax$ae_rel, "labels")
attr(plt_sae_molpax$ae_higrad, "labels")
