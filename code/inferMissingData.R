library(tidyverse)
library(lubridate)
library(VGAM)

# Change wd
setwd("~/Work/projects/malaria/s3timulate-ama1-public")

# Load data
meta = read_tsv('results/metadata_visitlevel_eir.tsv')
haps = read_tsv('results/validated_seekdeep_2024-05-28_dedup.tsv')
hhsite = read_csv('data/meta/prism_hhsite.csv') 

# Data cleaning
meta$cohortid = as.character(meta$cohortid)
meta$hhid = as.character(meta$hhid)
haps$subjectID = as.character(haps$subjectID)
hhsite$siteid = as.character(hhsite$siteid)
sites = hhsite$siteid
names(sites) = hhsite$hhid

meta <- meta %>%
  unite("id_date",cohortid,date,remove=FALSE) %>%
  mutate(log_pdens = log10(merged_pardens)) %>%
  mutate(site = ifelse(group != 'BC1',sites[hhid],'BC1')) %>%
  filter(cohortid != '3238')

ids = unique(meta$cohortid)

idsite <- meta %>%
  select(cohortid,site) %>%
  distinct()

csite = idsite$site
names(csite) = idsite$cohortid

haps <- haps %>%
  filter(subjectID %in% ids) %>%
  mutate(site = csite[subjectID]) %>%
  mutate(group = ifelse((studyCode=='BC1')|(studyCode=='EXVIVO'),'BC1','PRISM'))

meta.prism <- meta %>%
  filter(group=='PRISM')

haps.prism <- haps %>%
  filter(group=='PRISM')

bySample.prism <- haps.prism %>%
  group_by(s_Sample, id_date) %>%
  count() %>%
  rename("n_haplos" = "n")

meta.prism.merged <- meta.prism %>%
  left_join(bySample.prism) %>%
  mutate(missingSeq = ifelse(anyparasites=='Yes',if_else(is.na(n_haplos),'Yes','No'),NA))

prismSeqIDs <- meta.prism.merged %>%
  filter(missingSeq=='No') %>%
  select(cohortid) %>%
  distinct() %>%
  pull()

prismMissingSeqIDs <- meta.prism.merged %>%
  filter(missingSeq=='Yes') %>%
  select(cohortid) %>%
  distinct() %>%
  pull()

noSeqPRISM <- setdiff(prismMissingSeqIDs,prismSeqIDs)

prism.NeverSim <- meta.prism.merged %>%
  filter(cohortid %in% noSeqPRISM) %>%
  filter(anyparasites=='Yes')

prism.seq <- meta.prism.merged %>%
  filter(anyparasites=='Yes') %>%
  filter(missingSeq=='No')

prism.missingSeq <- meta.prism.merged %>%
  filter(anyparasites=='Yes') %>%
  filter(missingSeq=='Yes') %>%
  filter(!cohortid %in% noSeqPRISM) %>%
  arrange(cohortid,date)

# Model fitting
nozero_pois_vec = function(lambda) {
  numbers = rpois(1000,lambda)
  pos = numbers[numbers>0][1]
  return(pos)
}

nozero_nb_vec = function(x) {
  coef = x[1]
  alpha = x[2]
  mu = exp(coef)
  theta = 1/exp(alpha)
  numbers = rnbinom(1000,size=theta,mu=mu)
  pos = numbers[numbers>0][1]
  return(pos)
}
 
model.pois <- glm(n_haplos ~ merged_pardens,family='poisson',data=prism.seq)
summary(model.pois)
ll.pois = logLik(model.pois)

model.pois.id <- glm(n_haplos ~ cohortid,family='poisson',data=prism.seq)
summary(model.pois.id)
ll.pois.id = logLik(model.pois.id)

model.pois.site <- glm(n_haplos ~ site,family='poisson',data=prism.seq)
summary(model.pois.site)
ll.pois.site = logLik(model.pois.site)

model.pospois <- vglm(n_haplos ~ site, data = prism.seq,family = pospoisson)
summary(model.pospois)
ll.pospois = logLik(model.pospois)

model.nb <- MASS::glm.nb(n_haplos~site,data=prism.seq,link='log')
summary(model.nb)
ll.nb = logLik(model.nb)

model.posnb <- vglm(n_haplos~site, data=prism.seq,family=posnegbinomial)
summary(model.posnb)
ll.posnb = logLik(model.posnb)

model.posnb.pdens <- vglm(n_haplos~merged_pardens, data=prism.seq,family=posnegbinomial)
summary(model.posnb.pdens)
ll.posnb.pdens = logLik(model.posnb.pdens)

predpois <- predict(model.pospois,prism.missingSeq) 
prednb <- predict(model.posnb, prism.missingSeq)
prednb.pdens <- predict(model.posnb.pdens,prism.missingSeq)

n_haplos_pois = sapply(predpois,nozero_pois_vec)
n_haplos_nb = apply(prednb,1, nozero_nb_vec)
n_haplos_nb.pdens = apply(prednb.pdens,1, nozero_nb_vec)

df1 = data.frame(cbind(n_haplos = n_haplos_pois,model='posPoisson.site'))
df2 = data.frame(cbind(n_haplos = n_haplos_nb, model= 'posNegBinom.site'))
df3 = data.frame(cbind(n_haplos = n_haplos_nb.pdens, model='posNegBinom.pdens'))

df <- rbind(df1,df2,df3) 
df %>%
  mutate(n_haplos = as.numeric(n_haplos)) %>%
  ggplot(aes(x=n_haplos,color=model,fill=model)) +
  geom_histogram(position=position_dodge()) +
  ylim(0,160)

ggsave('figs/simulatedCOI_by_model.pdf',dpi=300,height=4,width=6)


n_haplos_nb

mean(n_haplos_nb)
mean(n_haplos_pois)

### Negative Binomial
prism.missingSeq$n_haplos = n_haplos_nb

for (row in seq(1,195,1)) {
  id_date = prism.missingSeq[row,]$id_date
  date = prism.missingSeq[row,]$date
  subjectID = prism.missingSeq[row,]$cohortid
  site = prism.missingSeq[row,]$site
  n_hap = prism.missingSeq[row,]$n_haplos
  haps = haps.prism$h_popUID
  l = 0
  while (l != n_hap) {
    result = sample(haps,n_hap,replace=FALSE)
    l = length(unique(result))
  }
  add = tibble(id_date = rep(id_date,n_hap), date=rep(date,n_hap),subjectID = rep(subjectID,n_hap),site=rep(site,n_hap),h_popUID =unique(result))
  if (row==1) {
    df <- add
  } else {
    df <- bind_rows(df,add)
  }
}

haps.prism.sim <- full_join(haps.prism,df)

meta.prism.sim <- full_join(prism.missingSeq,prism.seq) %>%
  arrange(date,cohortid)

write_tsv(meta.prism.sim, 'results/metadata_prism_sim.tsv')
write_tsv(haps.prism.sim, 'results/haps_prism_sim.tsv')

### Negative binomial with haps from site only
prism.missingSeq$n_haplos = n_haplos_nb

for (row in seq(1,195,1)) {
  id_date = prism.missingSeq[row,]$id_date
  date = prism.missingSeq[row,]$date
  subjectID = prism.missingSeq[row,]$cohortid
  site = prism.missingSeq[row,]$site
  n_hap = prism.missingSeq[row,]$n_haplos
  haps = haps.prism[haps.prism$site==site,]$h_popUID
  #haps = haps.prism$h_popUID
  l = 0
  while (l != n_hap) {
    result = sample(haps,n_hap,replace=FALSE)
    l = length(unique(result))
  }
  add = tibble(id_date = rep(id_date,n_hap), date=rep(date,n_hap),subjectID = rep(subjectID,n_hap),site=rep(site,n_hap),h_popUID =unique(result))
  if (row==1) {
    df <- add
  } else {
    df <- bind_rows(df,add)
  }
}

haps.prism.sim <- full_join(haps.prism,df)

meta.prism.sim <- full_join(prism.missingSeq,prism.seq) %>%
  arrange(date,cohortid)

write_tsv(meta.prism.sim, 'results/metadata_prism_sim_bySite.tsv')
write_tsv(haps.prism.sim, 'results/haps_prism_sim_bySite.tsv')

### From PDens
prism.missingSeq$n_haplos = n_haplos_nb.pdens

for (row in seq(1,195,1)) {
  id_date = prism.missingSeq[row,]$id_date
  date = prism.missingSeq[row,]$date
  subjectID = prism.missingSeq[row,]$cohortid
  site = prism.missingSeq[row,]$site
  n_hap = prism.missingSeq[row,]$n_haplos
  haps = haps.prism$h_popUID
  l = 0
  while (l != n_hap) {
    result = sample(haps,n_hap,replace=FALSE)
    l = length(unique(result))
  }
  add = tibble(id_date = rep(id_date,n_hap), date=rep(date,n_hap),subjectID = rep(subjectID,n_hap),site=rep(site,n_hap),h_popUID =unique(result))
  if (row==1) {
    df <- add
  } else {
    df <- bind_rows(df,add)
  }
}

haps.prism.sim <- full_join(haps.prism,df)

meta.prism.sim <- full_join(prism.missingSeq,prism.seq) %>%
  arrange(date,cohortid)

write_tsv(meta.prism.sim, 'results/metadata_prism_sim_Pdens.tsv')
write_tsv(haps.prism.sim, 'results/haps_prism_sim_Pdens.tsv')

### Positive Poisson
prism.missingSeq$n_haplos = n_haplos_pois

for (row in seq(1,195,1)) {
  id_date = prism.missingSeq[row,]$id_date
  date = prism.missingSeq[row,]$date
  subjectID = prism.missingSeq[row,]$cohortid
  site = prism.missingSeq[row,]$site
  n_hap = prism.missingSeq[row,]$n_haplos
  haps = haps.prism$h_popUID
  l = 0
  while (l != n_hap) {
    result = sample(haps,n_hap,replace=FALSE)
    l = length(unique(result))
  }
  add = tibble(id_date = rep(id_date,n_hap), date=rep(date,n_hap),subjectID = rep(subjectID,n_hap),site=rep(site,n_hap),h_popUID =unique(result))
  if (row==1) {
    df <- add
  } else {
    df <- bind_rows(df,add)
  }
}

haps.prism.sim <- full_join(haps.prism,df)

meta.prism.sim <- full_join(prism.missingSeq,prism.seq) %>%
  arrange(date,cohortid)

write_tsv(meta.prism.sim, 'results/metadata_prism_sim_poisson.tsv')
write_tsv(haps.prism.sim, 'results/haps_prism_sim_poisson.tsv')

