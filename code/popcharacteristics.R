library(tidyverse)
library(lubridate)

# Change wd
setwd("~/Work/projects/malaria/s3timulate-ama1-public")

# Load data
meta = read_tsv('results/metadata_visitlevel_eir.tsv')
haps = read_tsv('results/validated_seekdeep_2024-05-28_dedup.tsv')
hhsite = read_csv('data/meta/prism_hhsite.csv')
prism_ids = read_tsv('data/seq/attemptedSeq_2024-06-10.tsv')

# Futz with data
hhsite$siteid = as.character(hhsite$siteid)
sites = hhsite$siteid
names(sites) = hhsite$hhid
meta$cohortid = as.character(meta$cohortid)
haps$subjectID = as.character(haps$subjectID)

meta <- meta %>%
  mutate(site = ifelse(group != 'BC1',sites[hhid],'BC1')) %>%
  mutate(ageyr = ceiling(age)) %>%
  mutate(fsymp = ifelse(sympmalaria=="Yes",1,0)) %>%
  filter(cohortid!=3238)
meta$sympmalaria = factor(meta$sympmalaria,levels=c("No","Yes"))

ids = unique(meta$cohortid)

idsite <- meta %>%
  select(cohortid,site) %>%
  distinct()

csite = idsite$site
names(csite) = idsite$cohortid

haps = haps %>%
  filter(subjectID %in% ids) %>%
  mutate(site = csite[subjectID]) %>%
  mutate(group = ifelse((studyCode=='BC1')|(studyCode=='EXVIVO'),'BC1','PRISM')) %>%
  mutate(moyr = floor_date(date, "month"))

unique(haps$site)

anyP = meta %>%
  filter(anyparasites=='Yes')

## Do WB have more clones than DBS?
haps %>%
  group_by(s_Sample,sampleType,group) %>%
  count() %>%
  ggplot(aes(x=n, y = after_stat(density),color=sampleType,fill=sampleType)) +
  geom_histogram(position='dodge')

bySampleType <- haps %>%
  group_by(s_Sample,sampleType,group) %>%
  count()

wilcox.test(bySampleType[bySampleType$sampleType=='DNA (DBS)',]$n,bySampleType[bySampleType$sampleType=='DNA (WB)',]$n)  

## Individuals across time plots
plot_smears_by_age <- function(visits){
  visits %>%
    mutate(bloodcat = ifelse(malariacat=="Blood smear negative/LAMP/qpcr negative" | malariacat == "Blood smear negative/LAMP/qpcr not done",
                             'Negative blood smear', 
                             ifelse(malariacat == "Blood smear negative/LAMP/qpcr positive",
                                    'Asymptomatic parasitemia,\nLAMP(+)',
                                    ifelse(malariacat =="Blood smear positive/no malaria",
                                           'Asymptomatic parasitemia,\nmicroscopy(+)',
                                           malariacat)))) %>%
    ggplot(aes(x=age, y=cohortid)) +
    geom_point(aes(color=bloodcat),size=1.5) +
    scale_color_manual(name = '', guide = 'legend',values = c('Negative blood smear'='#62B3AC','Asymptomatic parasitemia,\nLAMP(+)' = '#E7E72F', 'Asymptomatic parasitemia,\nmicroscopy(+)' = '#F07B33', 'Blood smear not done'= 'grey', 'Symptomatic malaria'='#B10808')) +
    theme_minimal() +
    theme(axis.text.y = element_blank())
}


sampleIndividuals <- meta %>%
  filter(siteid !='BC1') %>%
  select(cohortid) %>% distinct %>%
  sample_n(10)

samplePRISM <- meta%>%
  filter(cohortid %in% sampleIndividuals$cohortid) %>%
  mutate(cohortid = factor(cohortid))

plot_smears_by_age(samplePRISM) + 
  ylab('Individual') +
  xlab('Age') +
  theme(legend.position = "bottom", legend.margin = margin(t = -10, unit = "pt")) +
  guides(color = guide_legend(nrow = 2)) +
  scale_x_continuous(expand = c(-0.1, 0.9),breaks=seq(0,8,1)) +
  scale_y_discrete(expand = c(0, 1))
ggsave('figs/manuscript/example_individuals.pdf',dpi=300,height=2.3,width=7)

prism <- meta %>% 
  filter(siteid!='BC1')

length(unique(prism$cohortid))

prism %>%
  filter(!is.na(meir)) %>%
  group_by(site) %>% summarise(meanEIR = mean(meir), sdEIR = sd(meir))
mean(prism[!is.na(prism$meir),]$meir)
sd(prism[!is.na(prism$meir),]$meir)

prismI <- prism %>%
  select(sex,age,cohortid,site,hhid) %>%
  group_by(cohortid,site,hhid) %>%
  summarise(maxage = max(age),sex=max(sex)) %>%
  ungroup()

prismI %>% 
  group_by(site) %>% summarise(mean = mean(maxage), sd = sd(maxage))
mean(prismI$maxage)
sd(prismI$maxage)

prismI %>% 
  group_by(site,sex) %>% summarise(n = n())

prismI %>% group_by(sex) %>% summarise(n=n())

prismI %>% 
  group_by(site,sex) %>% summarise(n = n())

prismI %>% select(hhid,site) %>% distinct() %>%
  group_by(site) %>% summarise(n=n())

prismI %>% select(hhid,site) %>% distinct()

asymp <- prism %>%
  filter(anyparasites=='Yes') %>% filter(sympmalaria=='No') %>%
  group_by(cohortid,site) %>% summarise(nAsymp=n()) %>%
  ungroup()

mean(asymp$nAsymp)
sd(asymp$nAsymp)

asymp %>% group_by(site) %>% summarise(avg=mean(nAsymp),sd=sd(nAsymp),min=min(nAsymp))

symp <- prism %>%
  filter(sympmalaria=='Yes') %>%
  group_by(cohortid,site) %>% summarise(nSymp=n()) %>%
  ungroup()

mean(symp$nSymp)
sd(symp$nSymp)

symp %>% group_by(site) %>% summarise(avg=mean(nSymp),sd=sd(nSymp),min=min(nSymp))


##### PRISM

prism = meta %>%
  filter(cohortid %in% prism_ids$cohortid) %>%
  #left_join(prism_ids) %>%
  #filter(date <= lastDate) %>%
  mutate(asymp = if_else((sympmalaria=="No") & (anyparasites=="Yes"), TRUE, FALSE)) %>%
  mutate(logmEIR = log10(meir)) %>%
  mutate(logPdens = log10(merged_pardens)) %>%
  group_by(cohortid) %>%
  mutate(siteid = first(siteid)) %>%
  mutate(maxage = max(age)) %>%
  mutate(mincumeir = min(cumeir,na.rm=TRUE)) %>%
  mutate(maxcumeir = max(cumeir,na.rm=TRUE)) %>%
  mutate(minEIRDate = if_else(cumeir==mincumeir, date,NA)) %>%
  mutate(maxEIRDate = if_else(cumeir == maxcumeir,date,NA)) %>%
  ungroup()

prismPerson <- prism %>%
  group_by(cohortid,sex,hhid,siteid,avg_eir_full) %>%
  summarise(maxage = max(age), 
            minage = min(age),
            years = max(age) - min(age),
            asymp = sum(asymp== TRUE),
            symp = sum(sympmalaria=='Yes'),
            studyEIR = max(maxcumeir) - min(mincumeir),
            studyEIRyrs = as.numeric(max(maxEIRDate,na.rm=TRUE) - min(minEIRDate,na.rm=TRUE),units="days")/365) %>%
  mutate(avgcumeir = studyEIR/studyEIRyrs)

table(prismPerson$sex,prismPerson$siteid)

prismHH = prism %>%
  select(hhid,siteid) %>%
  distinct()

table(prismHH$siteid)

prismPerson %>%
  group_by(siteid)


tabled = prismPerson %>%
  group_by(siteid) %>%
  summarise(meanage = mean(maxage),
            sdmaxage = sd(maxage),
            minmaxage = min(maxage),
            maxmaxage = max(maxage),
            theminage = mean(minage),
            sdminage = sd(minage),
            minminage = min(minage),
            maxminage = max(minage),
            meanasymp = mean(asymp),
            sdasymp = sd(asymp),
            minasymp = min(asymp),
            maxasymp = max(asymp),
            meansymp = mean(symp),
            sdsymp = sd(symp),
            minsymp = min(symp),
            maxsymp = max(symp),
            meaneir = mean(avgcumeir),
            sdeir = sd(avgcumeir),
            minEIR = min(avgcumeir),
            maxEIR = max(avgcumeir),
            meanyears = mean(years),
            sdyears = sd(years),
            minyears = min(years),
            maxyears = max(years))

mean(prismPerson$minage)
sd(prismPerson$minage)

mean(prismPerson[prismPerson$siteid=='Jinja',]$minage)
sd(prismPerson[prismPerson$siteid=='Jinja',]$minage)

mean(prismPerson[prismPerson$siteid=='Kanungu',]$minage)
sd(prismPerson[prismPerson$siteid=='Kanungu',]$minage)

mean(prismPerson[prismPerson$siteid=='Tororo',]$minage)
sd(prismPerson[prismPerson$siteid=='Tororo',]$minage)

mean(prismPerson$maxage)
sd(prismPerson$maxage)

mean(prismPerson$years)
sd(prismPerson$years)

mean(prismPerson$asymp)
sd(prismPerson$asymp)

mean(prismPerson$symp)
sd(prismPerson$symp)

mean(prismPerson$avgcumeir)
sd(prismPerson$avgcumeir)

###### Figuring
prism %>%
  ggplot(aes(x=age,y=logmEIR, color=siteid,fill=siteid)) +
  
  geom_smooth(method="loess")

sitecolors = c("#B6BB6F","#3E885B","#264653")##85BDA6"
sitecolors = c("#FAC748",'#8390FA',"#1D2F6F")
sitecolors = c("#1D2F6F",'#2B9327',"#D3D009")
sitecolors_r = c("#D3D009","#2B9327","#1D2F6F")
palette_check(sitecolors,plot=TRUE)

prism %>%
  #mutate(siteid = factor(siteid, levels=c("Tororo","Kanungu","Jinja"))) %>%
  ggplot(aes(x=siteid,y=logmEIR, color=siteid,fill=siteid)) +
  geom_violin() +
  scale_color_manual(values=sitecolors_r) +
  scale_fill_manual(values=sitecolors_r) +
  theme_minimal() +
  xlab('') +
  ylab('Log10(Monthly EIR)') +
  scale_x_discrete(labels=c("Jinja" = "Walukuba", "Kanungu" = "Kihihi",
                            "Tororo" = "Nagongera")) +
  theme(legend.position="none",axis.text.x=element_text(size=11,color='black',angle=45),)
ggsave('figs/manuscript/logmeir_site.pdf',dpi=300,height=2,width=2)

prism %>%
  filter(anyparasites=='Yes') %>%
  #filter(age>=1) %>%
  
  #filter(is.na(qpcr)) %>%
  mutate(siteid = factor(siteid, levels=c("Tororo","Kanungu","Jinja"))) %>%
  ggplot(aes(x=age,y=temperature, color=siteid,fill=siteid)) +
  scale_color_manual(values=sitecolors,name='',labels=c("Walukuba","Kihihi","Nagongera")) +
  scale_fill_manual(values=sitecolors,name='',labels=c("Walukuba","Kihihi","Nagongera")) +
  geom_point(alpha=0.3,size=1) +
  geom_smooth(method="gam") +
  theme_minimal() +
  theme(legend.position="none") +
  ylab('Temperature (Celsius)') +
  xlab('Age')
ggsave('figs/manuscript/temp_age_site.pdf',dpi=300,height=2,width=2.45)
prism %>%
  filter(anyparasites=='Yes') %>%
  #filter(age>=1) %>%
  #filter(is.na(qpcr)) %>%
  mutate(siteid = factor(siteid, levels=c("Tororo","Kanungu","Jinja"))) %>%
  
  ggplot(aes(x=age,y=logPdens, color=siteid,fill=siteid)) +
  scale_color_manual(values=sitecolors,name='',labels=c("Walukuba","Kihihi","Nagongera")) +
  scale_fill_manual(values=sitecolors,name='',labels=c("Walukuba","Kihihi","Nagongera")) +
  geom_point(alpha=0.3,size=1) +
  geom_smooth(method="gam") +
  theme_minimal() +
  theme(legend.position="none") +
  ylab('Log10(Parasite density)') +
  xlab('Age') +
  ylim(1,6)
ggsave('figs/manuscript/pdens_age_site.pdf',dpi=300,height=2,width=2.45)

prismPerson %>%
  mutate(sympYr = symp/years) %>%
  mutate(asympYr = asymp/years) %>% 
  group_by(siteid) %>%
  summarize(medSymp = median(sympYr), medAsymp = median(asympYr)) -> medians



scales::hue_pal()(3)


prismPerson %>%
  mutate(asympYr = asymp/years) %>%
  ggplot(aes(x=asympYr,color=siteid,fill=siteid)) +
  geom_histogram(position='dodge') +
  geom_vline(data = medians,
             aes(xintercept = medAsymp),
             color = "black",
             linetype = "dashed",
             linewidth = 0.8) +
  # scale_color_manual(name='',values=c("black")) +
  scale_color_manual(name='',
                     labels=c(
                       "Jinja"="Walukuba",
                       "Kanungu"="Kihihi",
                       "Tororo"="Nagongera"
                     ),
                     values=c("#F8766D","#00BA38","#619CFF")) +
  scale_fill_manual(name='',
                    labels=c(
                      "Jinja"="Walukuba",
                      "Kanungu"="Kihihi",
                      "Tororo"="Nagongera"
                    ),
                    values=c("#F8766D","#00BA38","#619CFF")) +
  theme_minimal() +
  xlab('Average asymptomatic,\nparasite(+) visits per year') +
  ylab('Count') +
  facet_wrap(siteid~.,ncol=1,    labeller = as_labeller(c(
    "Jinja"="Walukuba",
    "Kanungu"="Kihihi",
    "Tororo"="Nagongera"
  ))) +
  theme(legend.position = 'none',
        axis.title.x = element_text(size = 10, family= 'Helvetica'),
        axis.title.y = element_text(size = 10, family= 'Helvetica'),
        axis.text.x = element_text(size = 9, family= 'Helvetica'),                  # X-axis tick label font size
        axis.text.y = element_text(size = 9, family= 'Helvetica'),
        strip.text = element_text(size=10, family='Helvetica') # Legend text font size
  ) +
  scale_x_continuous(breaks = seq(0, 5, by = 1))
ggsave('figs/manuscript/asymp_per_year_site.pdf',dpi=300,height=4,width=3)

og_colors = c("#F8766D","#00BA38","#619CFF")
new_colors = colorspace::darken(og_colors, amount = 0.4)

prismPerson %>%
  mutate(sympYr = symp/years) %>%ggplot(aes(x=sympYr,color=siteid,fill=siteid)) +
  geom_histogram(position='dodge') +
  geom_vline(data = medians,
             aes(xintercept = medSymp),
             color = "black",
             linetype = "dashed",
             linewidth = 0.8) +
  # scale_color_manual(name="",values=c("black")) +
  scale_color_manual(name='',
                     labels=c(
                       "Jinja"="Walukuba",
                       "Kanungu"="Kihihi",
                       "Tororo"="Nagongera"
                     ),
                     values = new_colors) +
  scale_fill_manual(name='',
                    labels=c(
                      "Jinja"="Walukuba",
                      "Kanungu"="Kihihi",
                      "Tororo"="Nagongera"
                    ),
                    values = new_colors) +
  theme_minimal() +
  xlab('Average symptomatic malaria\nepisodes per year') +
  ylab('Count') +
  facet_wrap(siteid~.,ncol=1,    labeller = as_labeller(c(
    "Jinja"="Walukuba",
    "Kanungu"="Kihihi",
    "Tororo"="Nagongera"
  ))) +
  theme(legend.position = 'none',
        axis.title.x = element_text(size = 10, family= 'Helvetica'),
        axis.title.y = element_text(size = 10, family= 'Helvetica'),
        axis.text.x = element_text(size = 9, family= 'Helvetica'),                  # X-axis tick label font size
        axis.text.y = element_text(size = 9, family= 'Helvetica'),
        strip.text = element_text(size=10, family='Helvetica') # Legend text font size
  ) +
  scale_x_continuous(breaks = seq(0, 8, by = 1))

ggsave('figs/manuscript/symp_per_year_site.pdf',dpi=300,height=4,width=3)
