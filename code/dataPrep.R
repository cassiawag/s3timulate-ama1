library(tidyverse)
library(readstata13)
library(lubridate)

# Change wd
setwd("~/Work/projects/malaria/s3timulate-ama1-public")

# Loading data
ids_prism <- read_csv('data/IDs_in_S3timulate.csv')
prism_ng <- read.dta13('data/meta/PRISM Nagongera cohort study all clinic visits database through September 30th 2017.dta', nonint.factors=TRUE)
prism1 <- read.dta13('data/meta/PRISM cohort study all clinic visits database through June 30th 2016 FINAL.dta', nonint.factors=TRUE)
prism2 <- read.dta13('data/meta/PRISM 2 all visits database FINAL.dta', nonint.factors=TRUE)
prism1_ind <- read_tsv('data/meta/PRISM_cohort_Participants.txt')

# Formatting variables

prism1_ind$Household_Id <- as.character(prism1_ind$Household_Id)
prism1_ind$Participant_Id <- as.character(prism1_ind$Participant_Id)
prism_ng$hhid <- as.character(prism_ng$hhid)
prism_ng$id <- as.character(prism_ng$id)
prism_ng$uniqueid <- as.character(prism_ng$uniqueid)
#prism_ng$agecat <- as_factor(prism_ng$agecat)
prism1$id <- as.character(prism1$id)
prism1$hhid <- as.character(prism1$hhid)
prism1$uniqueid <- as.character(prism1$uniqueid)
prism2$cohortid <- as.character(prism2$cohortid)
prism2$hhid <- as.character(prism2$hhid)
prism2$uniqueid <- as.character(prism2$uniqueid)

## Generate match up of hhid to siteid in PRISM studies
prism1.hhsite <- prism1 %>%
  select(hhid, siteid) %>%
  distinct()

prism_ng.hhsite <- prism_ng %>%
  select(hhid,siteid) %>% 
  distinct()

prism2$siteid <- 'Tororo'
prism2.hhsite <- prism2 %>%
  select(hhid,siteid) %>%
  distinct()

prism.hhsite <- prism1.hhsite %>%
  full_join(prism_ng.hhsite) %>%
  full_join(prism2.hhsite) %>%
  distinct()

write_csv(prism.hhsite, 'data/meta/prism_hhsite.csv')

# quick filtering down ginormous bc1 & prism datasets
prism1.filt <- prism1 %>%
  filter(id %in% ids_prism$value)
prism_ng.filt <- prism_ng %>%
  filter(id %in% ids_prism$value)
prism2.filt <- prism2 %>%
  filter(cohortid %in% ids_prism$value)
prism1_ind.filt <- prism1_ind %>%
  filter(Participant_Id %in% ids_prism$value)

# Check filtered:
p1_ids = unique(prism1.filt$id)
pNG_ids = unique(prism_ng.filt$id)
p2_ids = unique(prism2.filt$cohortid)
prism_ids = unique(c(p1_ids,pNG_ids, p2_ids))
length(pNG_ids %in% p1_ids) == length(pNG_ids)

# PRISM MERGE
prism_ng.trim <- prism_ng.filt %>%
  rename("cohortid"= "id") %>%
  select(uniqueid, 
         cohortid, 
         hhid, 
         siteid,
         date, 
         monthyear,
         dayssinceenrollment,
         age,
         agecat,
         dob,
         enrolldate,
         osantimalarial, 
         complicatedmalaria,
         sevmalcat,
         febrile,
         fever,
         malaria,
         malariacat,
         BSdich,
         visittype,
         temperature,
         weight,
         height,
         hemoglobin,
         species,
         LAMP,
         parasitedensity,
         gametocytes)

prism1.trim <- prism1.filt %>%
  rename("cohortid" = "id") %>%
  select(uniqueid, 
         cohortid, 
         hhid, 
         siteid,
         date, 
         monthyear,
         dayssinceenrollment,
         age,
         agecat,
         dob,
         enrolldate,
         osantimalarial, 
         complicatedmalaria,
         sevmalcat,
         febrile,
         fever,
         malaria,
         malariacat,
         BSdich,
         visittype,
         temperature,
         weight,
         height,
         hemoglobin,
         species,
         LAMP,
         parasitedensity,
         gametocytes)

prism1.trim.full<- prism1 %>%
  rename("cohortid" = "id") %>%
  select(uniqueid, 
         cohortid, 
         hhid, 
         siteid,
         date, 
         monthyear,
         dayssinceenrollment,
         age,
         agecat,
         dob,
         enrolldate,
         osantimalarial, 
         complicatedmalaria,
         sevmalcat,
         febrile,
         fever,
         malaria,
         malariacat,
         BSdich,
         visittype,
         temperature,
         weight,
         height,
         hemoglobin,
         species,
         LAMP,
         parasitedensity,
         gametocytes)

prism2.trim <- prism2.filt %>%
  rename("sex" = "gender") %>%
  select(uniqueid, 
         cohortid, 
         hhid,
         date, 
         monthyear,
         dow,
         dow2nd,
         withdrawnreason,
         withdrawnreason2nd,
         enrolstatus,
         ageyrs,
         agecat,
         dob,
         sex,
         enrolldate,
         osantimalarial,
         febrile,
         fever,
         BSdich,
         malaria,
         malariacat,
         visittype,
         temperature,
         weight,
         height,
         hemoglobin,
         speciesPCR,
         parasitedensity,
         bsreading,
         gametocytes,
         barcode,
         qpcr,
         cerebral,
         severeanemia)

prism1_ind.trim <- prism1_ind.filt %>%
  rename("alpha_gtype" = "Alpha-thalassemia genotype [EUPATH_0000034]",
         "cd36_gtype" = "CD36 genotype [EUPATH_0000737]",
         "g6pd_gtype" = "G6PD genotype [EUPATH_0000033]",
         "hbs_gtype" = "HbS genotype [EUPATH_0000035]",
         "withdrawnreason" = "Reason for withdrawal [EUPATH_0000208]",
         "sex" = "Sex [PATO_0000047]",
         "cohortid" = "Participant_Id",
         "hhid" = "Household_Id"
         ) %>%
  select(cohortid,
         alpha_gtype,
         cd36_gtype,
         g6pd_gtype,
         hbs_gtype,
         withdrawnreason,
         sex)

prism1_ind.trim.full <- prism1_ind %>%
  rename("alpha_gtype" = "Alpha-thalassemia genotype [EUPATH_0000034]",
         "cd36_gtype" = "CD36 genotype [EUPATH_0000737]",
         "g6pd_gtype" = "G6PD genotype [EUPATH_0000033]",
         "hbs_gtype" = "HbS genotype [EUPATH_0000035]",
         "withdrawnreason" = "Reason for withdrawal [EUPATH_0000208]",
         "sex" = "Sex [PATO_0000047]",
         "cohortid" = "Participant_Id",
         "hhid" = "Household_Id"
  ) %>%
  select(cohortid,
         alpha_gtype,
         cd36_gtype,
         g6pd_gtype,
         hbs_gtype,
         withdrawnreason,
         sex)

## How is PRISM1 different from PRISM_Nagongera?
max(prism_ng.trim$date)
min(prism_ng.trim$date)
max(prism1.trim[prism1.trim$cohortid %in% pNG_ids,]$date)
min(prism1.trim[prism1.trim$cohortid %in% pNG_ids,]$date)

df_prism1 <- prism1.trim %>%
  filter(!cohortid %in% pNG_ids) %>%
  full_join(prism_ng.trim) %>%
  left_join(prism1_ind.trim) %>%
  mutate(study = "PRISM1")

df_prism1_full <- prism1.trim.full %>%
  left_join(prism1_ind.trim.full)

write_tsv(df_prism1_full,'data/prism1_allVisits.tsv')

## Did I leave anything behind in the merge?
anti_join(prism1_ind.trim, prism1.trim)

## NOPE EVERYTHING MERGED!! Yeehah!

## Prep for PRISM2 merge
df_prism1$osantimalarial <- as_factor(df_prism1$osantimalarial)
prism2.trim$study = "PRISM2"
prism2.trim <- prism2.trim %>%
  rename("age" = "ageyrs")

## Merging PRISM 1 & PRISM2
df_prism <- df_prism1 %>%
  full_join(prism2.trim)

## Note: For malaria, coded AL treatment failure as uncomplicated malaria <= 14 days since last treated with AL
## coded
only_metadata <- df_prism %>%
  mutate(monthyear = as_date(ifelse(is.na(monthyear), update(date,mday=1),monthyear))) %>%
  mutate(dayssinceenrollment = ifelse(is.na(dayssinceenrollment), enrolldate-date, dayssinceenrollment)) %>%
  mutate(agecat = as_factor(ifelse(age<0.5,"< 6 months", ifelse(age< 5, "6 months - < 5 years", "5 - < 10 years")))) %>%
  mutate(agecat = fct_relevel(agecat, "< 6 months", "6 months - < 5 years")) %>%
  mutate(osantimalarial = ifelse(osantimalarial == 0 | osantimalarial == "no", "No",ifelse(osantimalarial== 1,"Yes",osantimalarial))) %>%
  select(-sevmalcat, -cerebral, -severeanemia, -fever, -febrile, -gametocytes, -barcode, -dow2nd, -withdrawnreason2nd, -dow, -withdrawnreason,-bsreading, -speciesPCR) %>%
  group_by(cohortid) %>%
  mutate(lastvisit = max(date)) %>%
  ungroup() %>%
  mutate(visittype = ifelse(visittype == "Enrollment" | visittype == "enrollment visit", "Enrollment", ifelse(visittype == "Not routine" | visittype=="non-routine visit" | visittype=="Non-routine visit", "Non-routine",ifelse(visittype=="Routine"|visittype=="routine visit"|visittype=="Routine visit", "Routine", ifelse(visittype=="T-cell visit","T-cell","Birth"))))) %>%
  mutate(BSdich = ifelse(BSdich=="Negative"|BSdich=="Negative BS", "Negative", ifelse(BSdich=="Positive"|BSdich=="Positive BS", "Positive", BSdich))) %>%
  mutate(LAMP = ifelse(LAMP=="No result"|LAMP=="Sample missing",NA,ifelse(LAMP=="Negative","Negative",ifelse(LAMP=="Positive","Positive",LAMP)))) %>%
  mutate(newmalaria = ifelse(malaria=="No malaria"|malaria=="no malaria diagnosed today","No malaria",malaria)) %>%
  mutate(newmalaria = ifelse(malaria=="New uncomplicated malaria treated with AL"|malaria=="uncomplicated malaria > 14 days since last episode = AL"|malaria=="Uncomplicated(AL)","New uncomplicated malaria",newmalaria)) %>%
  mutate(newmalaria = ifelse(malaria == "Uncomplicated malaria <= 14 days since last treated with AL"|malaria=="AL treatment failure","Uncomplicated malaria <= 14 days since last treated with AL",newmalaria)) %>%
  mutate(newmalaria = ifelse(malaria == "New complicated malaria treated with Quinine"|malaria=="Complicated malaria(Quinine or artesunate)","New complicated malaria",newmalaria)) %>%
  mutate(newmalaria = ifelse(malaria == "Complicated malaria <= 14 days since last treated with AL"|malaria=="complicated malaria < = 14 days since treatment with AL = Quinine or  IV artesunate"|malaria=="Quinine/artesunate treatment failure (quinine+clinda)","Complicated malaria <= 14 days since treatment with AL, Quinine or Artesunate", newmalaria)) %>%
  mutate(newmalaria = ifelse(is.na(malaria),"No malaria",newmalaria)) %>%
  select(-malaria) %>%
  rename("malaria" = "newmalaria") %>%
  mutate(sympmalaria = ifelse(malaria=="No malaria", "No","Yes")) %>%
  mutate(complicatedmalaria = ifelse(malaria=="New complicated malaria"|malaria=="Complicated malaria <= 14 days since treatment with AL, Quinine or Artesunate","Yes","No")) %>%
  mutate(malcat = ifelse(is.na(parasitedensity),"Blood smear not done",ifelse(sympmalaria=="Yes","Symptomatic malaria",ifelse(parasitedensity>0,"Blood smear positive/no malaria",NA)))) %>%
  mutate(malcat = ifelse(parasitedensity==0, ifelse(LAMP=="Negative"|qpcr==0,"Blood smear negative/LAMP/qpcr negative",NA),malcat)) %>%
  mutate(malcat = ifelse(is.na(malcat),ifelse(LAMP=="Positive"|qpcr==0,"Blood smear negative/LAMP/qpcr positive",NA),malcat)) %>%
  mutate(malcat = ifelse(is.na(malcat),"Blood smear negative/LAMP/qpcr not done",malcat)) %>%
  mutate(malcat = ifelse(is.na(parasitedensity),"Blood smear not done",malcat)) %>%
  select(-malariacat) %>%
  rename("malariacat"="malcat")

## Write out dataset to file
write_tsv(only_metadata, "data/metadata_visitlevel.tsv")
