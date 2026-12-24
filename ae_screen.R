library(haven)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)

##### Screening
ast_screen <- read_dta("C:/Users/kantapong/Dropbox/ADASTRA_Analysis/Data/ASTInterimScreening.dta")
ast_enrol <- read_dta("C:/Users/kantapong/Dropbox/ADASTRA_Analysis/Data/ASTInterimEnrolment.dta")

# Use this instead!!
mol_screen <- ast_screen %>% filter(
  (Site == "th001" & scrdat >= "2025-01-29 00:00:00" & scrdat <= "2026-04-03 00:00:00")|
    (Site=='la008' & scrdat >= "2025-04-22 00:00:00" & scrdat <= "2026-04-03 00:00:00")|
    (Site=='np003' & scrdat >= "2025-04-24 00:00:00" & scrdat <= "2026-04-03 00:00:00")) %>% arrange(scrid)
mol_enrol <- ast_enrol %>% filter(
  (Site == "th001" & scrdat >= "2025-01-29 00:00:00" & scrdat <= "2026-04-03 00:00:00")|
  (Site=='la008' & scrdat >= "2025-04-22 00:00:00" & scrdat <= "2026-04-03 00:00:00")|
    (Site=='np003' & scrdat >= "2025-04-24 00:00:00" & scrdat <= "2026-04-03 00:00:00")) %>% arrange(scrid)

# Extract patients whose enrol data are not here
missing_enrol_long <- mol_enrol %>%
  mutate(
    enrol_num = as.integer(str_extract(Label, "\\d+$"))
  ) %>%
  group_by(Site) %>%
  summarise(
    missing_num = list(setdiff(
      seq(min(enrol_num, na.rm = TRUE),
          max(enrol_num, na.rm = TRUE)),
      enrol_num
    )),
    .groups = "drop"
  ) %>%
  unnest(missing_num) %>% filter(!(Site == "th001" & missing_num >= 864 & missing_num <= 1000))

# Extract patients whose screening data are not here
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
  unnest(missing_num) %>% filter(!(Site == "th001" & missing_num >= 957 & missing_num <= 1000))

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

mol_fail_screen %>% filter(scrid %in% fail_detail_dup$scrid)

fail_detail_nodup <- fail_detail %>%
  group_by(scrid) %>%
  filter(n() == 1) %>%
  ungroup()

table(fail_detail_nodup$criterion)
##### Missing qPCR
# Nepal has a lot, starting from 50 onward
# Laos all done
# Thailand 859 862 1001 onward (DOUBLE CHECK)
##### AE/SAE
molnu_dat <- read_csv("D:/ADASTRA-Molnupiravir/Analysis_Data/Molnupiravir_analysis.csv")
IDs <- unique(molnu_dat$ID)

ast_ae <- read_dta("C:/Users/kantapong/Dropbox/ADASTRA_Analysis/Data/ASTAE.dta")
ast_sae <- read_dta("C:/Users/kantapong/Dropbox/ADASTRA_Analysis/Data/ASTSAE.dta")
ast_ae_molnu <- ast_ae %>% filter(Label %in% IDs)

trt_lookup <- molnu_dat %>%
  select(ID, Trt) %>%
  distinct()

ast_ae_molnu <- ast_ae_molnu %>%
  mutate(Label = as.character(Label)) %>%
  left_join(
    trt_lookup %>% mutate(ID = as.character(ID)),
    by = c("Label" = "ID")
  )

table(ast_ae_molnu$Trt, ast_ae_molnu$ae_rel)
table(ast_ae_molnu$Trt, ast_ae_molnu$ae_higrad)

# Grade 3 or worse --> all of them
ast_ae_molnu_gr3 <- ast_ae_molnu %>% filter(ae_higrad >= 3)

# Not NSD (1 for Balox and 1 for Molnu)
ast_ae_molnu_study_drug <- ast_ae_molnu %>% filter(Trt != "No Study Drug")
table(ast_ae_molnu_study_drug$Trt)

# NSD (2, all grade 3)
ast_ae_molnu_nsd <- ast_ae_molnu %>% filter(Trt == "No Study Drug")

# Look at those that are related, which is 0
ast_ae_molnu_rel <- ast_ae_molnu %>% filter(ae_rel != 1)
table(ast_ae_molnu_rel$Trt)

ast_ae_molnu2 <- ast_ae_molnu %>%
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

ast_ae_molnu_tab <- table(ast_ae_molnu2$Trt, ast_ae_molnu2$ae_final)
View(ast_ae_molnu_tab)

write.csv(ast_ae_molnu_tab, "D:/ADASTRA-Molnupiravir/Analysis_Data/ast_ae_molnu_tab.csv",
          row.names = F, quote = F)

# SAE
ast_sae_molnu <- ast_sae %>% filter(Label %in% IDs)
write.csv(ast_sae_molnu, "D:/ADASTRA-Molnupiravir/Analysis_Data/ast_sae_molnu.csv",
          row.names = F, quote = F)
