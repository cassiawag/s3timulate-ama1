library(tidyverse)
library(lme4)
library(ggpubr)

# Change wd
setwd("~/Work/projects/malaria/s3timulate-ama1-public")

# Loading & cleaning data
# Load dataset
ama1 = as.matrix(read_csv('results/ama1_distances.txt'))
c1 = as.matrix(read_csv('results/c1_distances.txt'))
c1l = as.matrix(read_csv('results/c1l_distances.txt'))
mode(ama1) <- "integer"
rownames(ama1) = colnames(ama1)
mode(c1) <- "integer"
rownames(c1) = colnames(c1)
mode(c1l) <- "integer"
rownames(c1l) = colnames(c1l)


lookupAMA1 <- function(x,y) { 
  result = NA
  end = c()
  for (valuex in x) { 
    #if (length(x) == 1) {
    result = 20
    for (value in y) { 
      test = ama1[valuex,value]
      #test = ama1[x,value]
      if (test < result) {
        result = test
      }
    } 
    end = append(end, result)
    if (20 %in% end) {
      end = NULL
    }
  }
  return(mean(end))
}

lookupC1 <- function(x,y) { 
  result = NA
  end = c()
  for (valuex in x) { 
    #if (length(x) == 1) {
    result = 20
    for (value in y) { 
      test = c1[valuex,value]
      #test = c1[x,value]
      if (test < result) {
        result = test
      }
    } 
    end = append(end, result)
    if (20 %in% end) {
      end = NULL
    }
  }
  return(mean(end))
}

lookupC1L <- function(x,y) { 
  result = NA
  end = c()
  for (valuex in x) { 
    #if (length(x) == 1) {
    result = 20
    for (value in y) { 
      test = c1l[valuex,value]
      #test = c1l[x,value]
      if (test < result) {
        result = test
      }
    } 
    end = append(end, result)
    if (20 %in% end) {
      end = NULL
    }
  }
  return(mean(end))
}

clean_infections = function(path) {
  infections <- read_tsv(path) %>%
    mutate(sampleType = if_else(fakeSeq=='Yes','simulated', sampleType)) %>%
    mutate(timeSinceInfect = if_else(is.na(timeSinceInfect), 1095,timeSinceInfect)) %>%
    mutate(timeSinceC1L = if_else(is.na(timeSinceC1L), 1095,timeSinceC1L)) %>%
    mutate(logTime = log10(timeSinceInfect)) %>%
    mutate(ageyr = ceiling(age)) %>%
    mutate(logClones = log10(clonesBefore)) %>%
    mutate(logINumber = log10(infectNumber)) %>%
    mutate(logMNumber = log10(malariaNumber)) %>%
    mutate(catInfections = ifelse(infectNumber <= 5, '01-05', ifelse(infectNumber  <= 10, '06-10', ifelse(infectNumber  <=15, '11-15', ifelse(infectNumber  <=20, '16-20', ifelse(clonesBefore<=30, '21-30', '30+')))))) %>%
    mutate(catClones = ifelse(clonesBefore <= 5, '01-05', ifelse(clonesBefore <= 10, '06-10', ifelse(clonesBefore <=20, '11-20', ifelse(clonesBefore<=30, '21-30', ifelse(clonesBefore <= 40, '31-40', ifelse(clonesBefore <= 50, '41-50', '50+')))))))  %>%
    mutate(alphaThal = ifelse(alpha_gtype == 'Alpha + thalassemia', 'Yes', 'No')) %>%
    mutate(sickle = ifelse(hbs_gtype == 'Hb ss' | hbs_gtype == 'Hb as', 'Yes', 'No')) %>%
    mutate(cd36Het = ifelse(cd36_gtype == 'Heterozygous', 'Yes', 'No')) %>%
    mutate(g6pd = ifelse(g6pd_gtype == 'Hemizygote (male)', 'Yes', 'No')) %>%
    mutate(logTimeAMA1 = log10(timeSinceAMA1)) %>%
    mutate(logTimeC1 = log10(timeSinceC1)) %>%
    mutate(logTimeC1L = log10(timeSinceC1L)) %>%
    mutate(mal15 = ifelse(malariaNumber >= 15, 1, 0)) %>%
    mutate(highDens = ifelse(logPdens>= 2.2, 1,0)) %>%
    mutate(mNumber_adj = malariaNumber/5) %>%
    mutate(infectNumber_adj = infectNumber/5) %>%
    mutate(clonesBefore_adj = clonesBefore/5) %>%
    mutate(c1l_last42 = ifelse(timeSinceC1L < 42, 1, 0))
  infections$catClones = factor(infections$catClones, levels = c("01-05", "06-10", "11-20","21-30","31-40","41-50", "50+"))
  infections$catInfections = factor(infections$catInfections, levels = c("01-05", "06-10", "11-15", "16-20","21-30","30+"))
  infections[sapply(infections, is.infinite)] <- NA
  infections$haps <- gsub("[{' '}]", "", infections$haps)  # Remove curly braces
  infections$haps <- strsplit(infections$haps, ",")
  infections <- infections %>%
    group_by(cohortid) %>%
    mutate(oldhap = lag(haps)) %>% 
    mutate(oldfake = lag(fakeSeq)) %>%
    ungroup() 
  
  
  infections$ama1distance = mapply(lookupAMA1, x=infections$haps,y= infections$oldhap)
  infections$c1distance = mapply(lookupC1, x=infections$haps,y= infections$oldhap)
  infections$c1ldistance = mapply(lookupC1L,x=infections$haps,y= infections$oldhap)
  return(infections)
}


infections <- clean_infections('results/prism_infectionsImputed.tsv')


infections.microscopic <- clean_infections('results/prism_infectionsImputed_microscopic.tsv')

infections.trim <- clean_infections('results/prism_infectionsImputed_trimRoutine.tsv') 

infections.0 <- clean_infections('results/prism_infectionsImputed_missing0.tsv')
infections.skip1 <- clean_infections('results/prism_infectionsImputed_skip1.tsv')
infections.skip2 <- clean_infections('results/prism_infectionsImputed_skip2.tsv')
infections.skip3 <- clean_infections('results/prism_infectionsImputed_skip3.tsv')
infections.skip4 <- clean_infections('results/prism_infectionsImputed_skip4.tsv')
infections.skip5 <- clean_infections('results/prism_infectionsImputed_skip5.tsv')

prism <- read_tsv('results/prism_allvisits_eir.tsv') %>%
  filter(date < '2014-12-01') %>%
  arrange(cohortid, date) %>%
  filter(anyparasites=='Yes') %>%
  mutate(date2 = lag(date)) %>%
  mutate(timeSinceInfect = date - date2) %>%
  mutate(symptomatic = ifelse(malariacat=='Symptomatic malaria',1,0))

prism <- prism %>% group_by(cohortid) %>%
  summarise(mindate = min(date), n = n()) %>%
  merge(prism) %>%
  group_by(cohortid) %>%
  mutate(malariaNumber = cumsum(symptomatic)) %>%
  ungroup() %>%
  mutate(malariaNumber = ifelse(symptomatic==1, malariaNumber-1, malariaNumber)) %>%
  mutate(logMNumber = log10(malariaNumber)) %>%
  mutate(timeSinceInfect = ifelse(mindate==date, NA, timeSinceInfect)) %>%
  mutate(logTime = log10(timeSinceInfect)) %>%
  mutate(logmEIR = log10(meir)) %>%
  mutate(logaEIR = log10(aeir)) %>%
  mutate(logavgEIR = log10(avg_eir)) %>% 
  mutate(logcumEIR = log10(cumeir)) %>%
  filter(age<6) %>%
  mutate(logPdens = log10(merged_pardens)) %>%
  mutate(alphaThal = ifelse(alpha_gtype == 'Alpha + thalassemia', 'Yes', 'No')) %>%
  mutate(sickle = ifelse(hbs_gtype == 'Hb ss' | hbs_gtype == 'Hb as', 'Yes', 'No')) %>%
  mutate(cd36Het = ifelse(cd36_gtype == 'Heterozygous', 'Yes', 'No')) %>%
  mutate(g6pd = ifelse(g6pd_gtype == 'Hemizygote (male)', 'Yes', 'No')) %>%
  select(-avg_eir_full, -avg_eir_after) %>%
  rename(site = siteid) %>%
  mutate(ageyr = ceiling(age))

prism[sapply(prism, is.infinite)] <- NA

infections.preIRS <- infections %>%
  filter(date < '2014-12-01') %>%
  select(-avg_eir_full, -avg_eir_after,-logavgEIR_full,-logavgEIR_after)

infections.postIRS <- infections %>%
  filter(date >= '2014-12-01') %>%
  select(-avg_eir, -avg_eir_full,-logavgEIR_full,-logavgEIR) %>%
  rename(avg_eir = avg_eir_after) %>%
  rename(logavgEIR = logavgEIR_after)

infections <- infections %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.microscopic <- infections.microscopic %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.0 <- infections.0 %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.skip1 <- infections.skip1 %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.skip2 <- infections.skip2 %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.skip3 <- infections.skip3 %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.skip4 <- infections.skip4 %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)

infections.skip5 <- infections.skip5 %>%
  select(-avg_eir, -avg_eir_after,-logavgEIR,-logavgEIR_after) %>%
  rename(avg_eir = avg_eir_full) %>%
  rename(logavgEIR = logavgEIR_full)




## Code
plot_coef = function(df, title) {
  plot <- df %>%
    filter(Variable != '(Intercept)') %>%
    ggplot(aes(y=Variable,x=Estimate,color=dataset,fill=dataset)) +
    geom_vline(xintercept=0,linetype='dashed') +
    geom_pointrange(size=0.3,aes(xmin=`2.5 %`, xmax=`97.5 %`),position=position_dodge(width=0.6))+
    theme_minimal() +
    ylab('') +
    xlab('Estimated coefficient') +
    theme(axis.text.y=element_text(size=11,color='black')) +
    ggtitle(title)
  return(plot)
}

plot_many_coef = function(df, color) {
  plot <- df %>%
    filter(variable != '(Intercept)') %>%
    ggplot(aes(y=variable,x=Estimate,color=.data[[color]],fill=.data[[color]])) +
    geom_vline(xintercept=0,linetype='dashed') +
    geom_pointrange(size=0.5,aes(xmin=`2.5 %`, xmax=`97.5 %`),position=position_dodge(width=0.6))+
    theme_minimal() +
    ylab('') +
    xlab('Estimated coefficient') +
    theme(axis.text.y=element_text(size=11,color='black')) 
  return(plot)
}

pdens_mod <- function(x,df) {
  lmer(substitute(logPdens ~ i + (1|cohortid), list(i = as.name(x))), data = df[(df$age>=1),],na.action=na.exclude)
}

temp_mod <- function(x,df) {
  lmer(substitute(temperature ~ i + (1|cohortid), list(i = as.name(x))), data = df[(df$age>=1),],na.action=na.exclude)
}

pdens_multi <- function(x,df) {
  lmer(substitute(logPdens ~ i + age + sickle + logmEIR + logTime + (1|cohortid), list(i = as.name(x))), data = df[(df$age>=1),],na.action=na.exclude)
}

temp_multi <- function(x,df) {
  lmer(substitute(temperature ~ i + logPdens + age + sickle + logmEIR + logTime + (1|cohortid), list(i = as.name(x))), data = df[(df$age>=1),],na.action=na.exclude)
}

get.coefs <- function(x) {
  df = data.frame(coef(summary(x)))
  l = nrow(df)+2
  df = cbind(df,confint(x,level=0.90)[3:l,])
  df = cbind(df, confint(x)[3:l,])
  df = cbind(df, confint(x,level=0.99)[3:l,])
  df = cbind(df, confint(x, level=0.999)[3:l,])
  return(df)
}

merge_coef = function(coef, out) {
  for (i in seq(1,length(coef))) {
    l= nrow(coef[[i]])
    if (i==1) {
      df = coef[[i]][2:l,]
    } else {
      new_df = coef[[i]][2:l,]
      df = rbind(df,new_df)
    }
  }
  df = cbind(variable = rownames(df), df, Outcome=out)
  return(df)
}

many_uni <- function(varlist,df,reglist,cat) {
  pdens_models <- lapply(varlist, pdens_mod,df=df)
  pdens_coef = lapply(pdens_models,get.coefs)
  pdens_results = merge_coef(pdens_coef, 'log10(Parasite density)')
  temp_models = lapply(varlist, temp_mod,df=df)
  temp_coef = lapply(temp_models,get.coefs)
  temp_results = merge_coef(temp_coef, 'Temperature')
  results = rbind(pdens_results,temp_results)
  results$variable = factor(results$variable, levels=reglist,labels=names(reglist))
  results = cbind(results,vartype=cat)
  return(results)
}

many_multi <- function(varlist,df,reglist,cat) {
  pdens_models <- lapply(varlist, pdens_multi,df=df)
  pdens_coef = lapply(pdens_models,get.coefs)
  pdens_results = merge_coef(pdens_coef, 'log10(Parasite density)')
  temp_models = lapply(varlist, temp_multi,df=df)
  temp_coef = lapply(temp_models,get.coefs)
  temp_results = merge_coef(temp_coef, 'Temperature')
  results = rbind(pdens_results,temp_results)
  results$variable = factor(results$variable, levels=reglist,labels=names(reglist))
  results = cbind(results,vartype=cat)
  return(results)
}

temp_uni <- function(x,df,dataName) {
  fit = lmer(substitute(temperature ~ i + (1|cohortid), list(i = as.name(x))), data = df,na.action=na.exclude)
  df = data.frame(coef(summary(fit)))
  l = nrow(df)+2
  df = cbind(Variable = rownames(df),df, confint(fit)[3:l,],dataset=dataName)
  plot = plot_coef(df,paste('Outcome = Temperature, Data = ',dataName))
  ggsave(paste('figs/',dataName,'/temp_',x,'_mixedEffects.pdf',sep=""), plot,dpi=300, width=4,height=4)
}

plot_scatter <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(x), y=get(y))) +
    geom_point(aes(color=site,fill=site),alpha=0.3) +
    geom_smooth(color='black',method='gam') + 
    theme_minimal() +
    xlab(x) +
    ylab(y) + 
    stat_cor(method = "pearson")
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'.pdf',sep=""),plot,dpi=300,width=6,height=4)
}

plot_scatter_color <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(x), y=get(y),color=site,fill=site)) +
    geom_point(alpha=0.3) +
    geom_smooth(color='black',method='gam') + 
    theme_minimal() +
    xlab(x) +
    ylab(y) + 
    stat_cor(method = "pearson")
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'.pdf',sep=""),plot,dpi=300,width=2,height=2)
}

plot_scatter_site <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(x), y=get(y))) +
    geom_point(aes(color=site,fill=site),alpha=0.3) +
    geom_smooth(color='black',method='gam') + 
    theme_minimal() +
    xlab(x) +
    ylab(y) + 
    stat_cor(method = "pearson") +
    facet_grid(site ~ .)
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'_site.pdf',sep=""),plot,dpi=300,width=6,height=8)
}

plot_scatter_age <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(x), y=get(y))) +
    geom_point(aes(color=site,fill=site),alpha=0.3) +
    geom_smooth(color='black',method='gam') + 
    theme_minimal() +
    xlab(x) +
    ylab(y) +
    stat_cor(method = "pearson") +
    facet_wrap(vars(ageyr))
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'_age.pdf',sep=""),plot,dpi=300,width=8,height=8)
}

plot_dist <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(y), color=get(x),fill=get(x))) +
    geom_density(alpha=0.3) + 
    xlab(x) +
    ylab(y) +
    theme_minimal()
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'.pdf',sep=""),plot,dpi=300,width=6,height=4)
}

plot_dist_site <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(y), color=get(x),fill=get(x))) +
    geom_density(alpha=0.3) + 
    xlab(x) +
    ylab(y) +
    theme_minimal() +
    facet_grid(site ~ .)
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'_site.pdf',sep=""),plot,dpi=300,width=6,height=8)
}

plot_dist_age <- function(y,yname,x,df,dataName) {
  plot <- df %>%
    ggplot(aes(x=get(y), color=get(x),fill=get(x))) +
    geom_density(alpha=0.3) + 
    xlab(x) +
    ylab(y) +
    theme_minimal() +
    facet_wrap(vars(ageyr))
  ggsave(paste('figs/',dataName,'/',yname, '_',x,'_age.pdf',sep=""),plot,dpi=300,width=8,height=8)
}



plot_relationships <- function(x,df,dataName) {
  for (y in outcomes) {
    yname = names(which(outcomes==y))
    if (!x %in% cat) {
      plot_scatter(y,yname,x,df,dataName)
      plot_scatter_site(y,yname,x,df,dataName)
      if (x != 'age') {
        plot_scatter_age(y,yname,x,df,dataName)
      }
    } else {
      plot_dist(y,yname,x,df,dataName)      
      plot_dist_site(y,yname,x,df,dataName)      
      plot_dist_age(y,yname,x,df,dataName)      
      }
    }
  }

## Explore variables one by one
cat = c('sex','catInfections','catClones','g6pd_gtype','g6pd','cd36_gtype','cd36Het','alpha_gtype','alphaThal','hbs_gtype','sickle')
varlist<- c('sex','infectNumber','logINumber', 'catInfections', 'clonesBefore','logClones','catClones','propAMA1Pop', 'propAMA1Seen','logTimeAMA1','propC1Pop', 'propC1Seen','logTimeC1','propC1LPop', 'propC1LSeen','logTimeC1L','logTime','malariaNumber','logMNumber', 'logmEIR','logaEIR','cumeir','logcumEIR','avg_eir','logavgEIR', 'g6pd_gtype','g6pd','cd36_gtype','cd36Het','alpha_gtype','alphaThal','hbs_gtype','sickle')
varlist.prism<- c('sex','logTime','malariaNumber','logMNumber', 'logmEIR','logaEIR','cumeir','logcumEIR','avg_eir','logavgEIR', 'g6pd_gtype','g6pd','cd36_gtype','cd36Het','alpha_gtype','alphaThal','hbs_gtype','sickle')
outcomes = c('logPdens','temperature')
names(outcomes) = c('pdens','temp')
indiv.var <- c('sex','sickle','cd36Het','alphaThal','g6pd')
names(indiv.var) <- c('Sex','Sickle cell trait/disease', 'CD36 Heterozygosity', 'Alpha Thalassemia', 'G6PD deficiency')
indiv.reg <- c('g6pdYes','alphaThalYes','cd36HetYes','sickleYes','sexMale')
names(indiv.reg) <- c( 'G6PD deficiency','Alpha Thalassemia', 'CD36 Heterozygosity', 'Sickle cell trait/disease','Sex: Male')
mosquito.var <- c('logmEIR','logcumEIR')
names(mosquito.var) <- c('log10(Monthly EIR)', 'log10(cumulative EIR)')
cum.var <- c('logmEIR','logcumEIR','infectNumber_adj','clonesBefore_adj','age','mNumber_adj','COIinfection')
names(cum.var) <- c('log10(monthly EIR)','log10(cumulative EIR)', '5 additional\ninfections', '5 additional clones\nseen previously','Age','5 additional\nmalaria episodes', 'COI infection')
gen.var <- c('infectNumber_adj', 'clonesBefore_adj','COIinfection')
names(gen.var) <- c('5 additional\ninfections', '5 additional clones\nseen previously', 'COI infection')
waning.var <- c('infections_3mo','infections_6mo','logTime')
names(waning.var) <- c('Infections in past 3 mos', 'Infections in past 6 mos', 'log10(Days since\nlast infection)')
antigen.var <- c('logTimeC1L','propC1LSeen','c1ldistance','C1LBefore','c1l_last42')
names(antigen.var) <- c('log10(Days since\n last seen C1L)','Prop of C1L\nseen before','Distance from\nlast C1L','Previous C1L\nexposures', 'Seen any C1L\nin past 6 weeks')
iData <- list(infections,infections.preIRS,infections.postIRS,infections.trim)
names(iData) = c('s3tim','s3tim_preIRS', 's3tim_postIRS', 's3tim_routineT')

indiv.results = many_uni(indiv.var, infections,indiv.reg,'individual')
cum.results = many_uni(cum.var,infections,cum.var,'general')
waning.results = many_uni(waning.var,infections,waning.var,'waning')
antigen.results = many_uni(antigen.var,infections,antigen.var,'antigen')
genetic.results = many_uni(gen.var,infections,gen.var,'infections')

some_results = rbind(antigen.results,genetic.results) %>%
  mutate(colorVar = paste(Outcome,vartype)) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),'.',
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Univariate')

all_results = rbind(antigen.results, cum.results, waning.results, indiv.results) %>%
  mutate(colorVar = paste(Outcome,vartype)) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),'.',
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(location = -1.1)
univariate = plot_many_coef(all_results,'colorVar')

colors = c('palegreen3','#b19cd9','#5981b1','firebrick1',
           'forestgreen','slateblue4','#15273c','firebrick4')

univariate + 
  #xlim(-1.4,0.8) +
  scale_fill_manual(values=colors) +
  scale_color_manual(values=colors) + geom_text(aes(x=location,y=variable,label=signif),size=8,position=position_dodge2(width=0.7,preserve="total",padding=0.5))
ggsave('figs/manuscript/uni_all.pdf',dpi=300,height=7, width=7)

plot_many_coef(indiv.results,'#5981b1','#15273c')
ggsave('figs/uni_individual.pdf',dpi=300,height=4, width=6)
plot_many_coef(mosquito.results,'firebrick1','firebrick4')
ggsave('figs/uni_mosq.pdf',dpi=300,height=4, width=6)
plot_many_coef(cum.results, 'palegreen3','forestgreen')
ggsave('figs/uni_cum.pdf',dpi=300,height=4, width=6)
plot_many_coef(waning.results,'#b19cd9','slateblue4')
ggsave('figs/uni_waning.pdf',dpi=300,height=4, width=6)
plot_many_coef(antigen.results,'gray68','gray18')
ggsave('figs/uni_antigen.pdf',dpi=300,height=4, width=6)

univariate_byData = function(data,dataName) {
  pdens_uni('age',data,dataName)
  temp_uni('age',data,dataName)
  plot_relationships('age',data,dataName)
  
  pdens_uni('COIinfection',data[(data$age>1) & (data$fakeSeq=='No'),],dataName)
  temp_uni('COIinfection',data[(data$age>1) & (data$fakeSeq=='No'),],dataName)
  plot_relationships('COIinfection',data[(data$age>1) & (data$fakeSeq=='No'),],dataName)
  
  pdens_uni('COIcurrent',data[(data$age>1) & (data$fakeSeq=='No'),],dataName)
  temp_uni('COIcurrent',data[(data$age>1) & (data$fakeSeq=='No'),],dataName)
  plot_relationships('COIcurrent',data[(data$age>1) & (data$fakeSeq=='No'),],dataName)
  
  for (variable in varlist) {
    pdens_uni(variable,data[(data$age>1),],dataName)
    temp_uni(variable,data[(data$age>1),],dataName)
    plot_relationships(variable,data[(data$age>1),],dataName)
  }
}

lapply(names(iData), function(x) univariate_byData(iData[[x]], x))

pdens_uni('age',prism,'prism_preIRS')
temp_uni('age',prism,'prism_preIRS')
plot_relationships('age',prism,'prism_preIRS')

for (variable in varlist.prism) {
  pdens_uni(variable,prism[(prism$age>1),],'prism_preIRS')
  temp_uni(variable,prism[(prism$age>1),],'prism_preIRS')
  plot_relationships(variable,prism[(prism$age>1),],'prism_preIRS')
}


## Some suggested interactions:
scd_age.T = lmer(temperature ~ sickle*factor(ageyr) + (1|cohortid), data = infections[(infections$age>=1),])
get.coefs(scd_age.T)
scd_age.P = lmer(logPdens ~ sickle*factor(ageyr) + (1|cohortid), data = infections[(infections$age>=1),])
get.coefs(scd_age.P)

cummeir.P = lmer(logPdens ~ logmEIR*logcumEIR + (1|cohortid), data = infections[(infections$age>=1),])
get.coefs(cummeir.P)
cummeir.T = lmer(temperature ~ logmEIR*logcumEIR + (1|cohortid), data = infections[(infections$age>=1),])
get.coefs(cummeir.T)

g6pd_sex = lmer(temperature ~ g6pd*sex + (1|cohortid), data = infections[(infections$age>=1),])
get.coefs(g6pd_sex)

multi.T1 = lmer(temperature ~ sickle + age + logPdens + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
get.coefs(multi.T1)
multi.T2 = lmer(temperature ~ sickle + age + logmEIR + logTime + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.T5 = lmer(temperature ~ sickle + age + logmEIR + logTime + logPdens + (1|cohortid),  data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.T3 = lmer(temperature ~ sickle*factor(ageyr) + logPdens + (1|cohortid),  data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.T4 = lmer(temperature ~ sickle*factor(ageyr) + logPdens + logmEIR + logTime + (1|cohortid),  data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
logLik(multi.T1)
logLik(multi.T2)
logLik(multi.T3)
logLik(multi.T4)
anova(multi.T1,multi.T5, multi.T4,multi.T3)
anova(multi.T1, multi.T3)

multi.P1 = lmer(logPdens ~ sickle + age + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.P1.5 = lmer(logPdens ~ sickle:factor(ageyr) + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.P2 = lmer(logPdens ~ sickle*factor(ageyr)age+ (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.P3 = lmer(logPdens ~ sickle + age + logmEIR + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.P4 = lmer(logPdens ~sickle + age + logmEIR + logTime + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
multi.P5 = lmer(logPdens ~ sickle + age + logmEIR + infections_3mo + (1|cohortid), data = infections[(infections$age>=1) & !(is.na(infections$logTime)) & !(is.na(infections$logmEIR)),])
anova(multi.P1, multi.P1.5, multi.P2)
anova(multi.P1, multi.P2)
anova(multi.P1.5, multi.P2)
anova(multi.P1, multi.P3,multi.P4)
anova(multi.P4,multi.P5)

# Multivariable analysis

pdens_multi <- function(x,df) {
  lmer(substitute(logPdens ~ i + sickle + logmEIR + logTime + (1|cohortid), list(i = as.name(x))), data = df[(df$age>=1),],na.action=na.exclude)
}

temp_multi <- function(x,df) {
  lmer(substitute(temperature ~ i + logPdens + age + sickle  + (1|cohortid), list(i = as.name(x))), data = df[(df$age>=1),],na.action=na.exclude)
}


many_multi <- function(varlist,df,reglist,cat) {
  pdens_models <- lapply(varlist, pdens_multi,df=df)
  print(pdens_models)
  print(lapply(pdens_models,summary))
  pdens_coef = lapply(pdens_models,get.coefs)
  pdens_results = merge_coef(pdens_coef, 'log10(Parasite density)')
  temp_models = lapply(varlist, temp_multi,df=df)
  temp_coef = lapply(temp_models,get.coefs)
  temp_results = merge_coef(temp_coef, 'Temperature')
  results = rbind(pdens_results,temp_results)
  results$variable = factor(results$variable, levels=reglist,labels=names(reglist))
  results = cbind(results,vartype=cat)
  return(results)
}


cum.multi = many_multi(cum.var, infections, cum.var, 'general')
gen.multi = many_multi(gen.var, infections,gen.var,'infections')
antigen.multi = many_multi(antigen.var,infections,antigen.var,'antigen')

multi.results = rbind(cum.multi,gen.multi,antigen.multi) %>%
#multi.results = rbind(gen.multi,antigen.multi) %>%
  mutate(colorVar = paste(Outcome,vartype)) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted')

total.genetic = rbind(some_results,multi.results) %>%
  mutate(location = -0.535)

total.genetic$oddsratio = factor(total.genetic$oddsratio,levels=c('Univariate','Adjusted'))

multivariate = plot_many_coef(total.genetic,'colorVar')

colors2 = c('palegreen3','#b19cd9',
           'forestgreen','slateblue4')

colors = c('firebrick1','palegreen3','#5981b1','#b19cd9',
           'firebrick4','forestgreen','#15273c','slateblue4')

multivariate

multivariate + 
  #xlim(-1.4,0.8) +
  scale_fill_manual(values=colors2) +
  scale_color_manual(values=colors2) + geom_text(aes(x=location,y=variable,label=signif),size=6.5,position=position_dodge2(width=0.7,preserve="total",padding=0.5)) +
  facet_grid(. ~ oddsratio) +
  theme(axis.text.y=element_text(size=11,color='black'),strip.text=element_text(size=11,color='black'),legend.position = 'None') 
ggsave('figs/manuscript/OR_strainGeneral.pdf',dpi=300,width=6.7,height=4.3)


# Adjustor coefficients
pdens.multi.base <- function(df) {
  lmer(logPdens ~ sickle + logmEIR + logTime + (1|cohortid), data = df[(df$age>=1),],na.action=na.exclude)
}

temp.multi.base <- function(x,df) {
  lmer(temperature ~ logPdens + age + sickle  + (1|cohortid), data = df[(df$age>=1),],na.action=na.exclude)
}


many.multi.base <- function(df,reglist.P,reglist.T) {
  pdens_model <- pdens.multi.base(df=df)
  pdens_coef = get.coefs(pdens_model) %>%
    mutate(Outcome = 'Log10(Parasite density)')
  pdens_coef = cbind(variable = rownames(pdens_coef),pdens_coef)
  pdens_coef$variable = factor(pdens_coef$variable, levels=reglist.P,labels=names(reglist.P))
  temp_model = temp.multi.base(df=df)
  temp_coef = get.coefs(temp_model) %>%
    mutate(Outcome = 'Temperature')
  temp_coef = cbind(variable = rownames(temp_coef),temp_coef)
  temp_coef$variable = factor(temp_coef$variable, levels=reglist.T,labels=names(reglist.T))
  results = rbind(pdens_coef,temp_coef)
  return(results)
}
base.p = c('sickleYes','logmEIR','logTime')
names(base.p) = c('Sickle cell\ntrait/disease', 'Log10(monthly\nEIR)', 'Log10(Days since\nparasite(+) visit)')
base.t = c('logPdens','age','sickleYes')
names(base.t) = c('Log10(Parasite\ndensity)','Age', 'Sickle cell\ntrait/disease')
base.multi = many.multi.base(infections,base.p,base.t) %>%
  mutate(data='Missing seq\nsimulated')
base.multi.missing = many.multi.base(infections.0,base.p,base.t) %>%
  mutate(data='Missing seq\nomitted')

color3 = c('#898c8a','black')

base.multi.comb = rbind(base.multi,base.multi.missing)
base.multi.pdens = base.multi.comb %>%
  filter(Outcome=='Log10(Parasite density)')
base.multi.temp = base.multi.comb %>%
  filter(Outcome=='Temperature')

base.pdens = plot_many_coef(base.multi.pdens,'data')
base.pdens +
  scale_color_discrete(type=color3,name='Dataset') +
  scale_fill_discrete(type=color3,name='Dataset') +
  ggtitle('Parasite density')
ggsave('figs/manuscript/pdens_glm.pdf',dpi=300,width=4,height=2.5)

base.temp = plot_many_coef(base.multi.temp,'data')
base.temp +
  scale_color_discrete(type=color3,name='Dataset') +
  scale_fill_discrete(type=color3,name='Dataset') +
  ggtitle('Temperature') +
  theme(legend.position='none')
ggsave('figs/manuscript/temp_glm.pdf',dpi=300,width=3,height=2.5)

## Missing
gen.multi.missing = many_multi(gen.var, infections.0,gen.var,'infections')
antigen.multi.missing = many_multi(antigen.var,infections.0,antigen.var,'antigen')

multi.missingSeq = rbind(gen.multi.missing,antigen.multi.missing) %>%
  mutate(colorVar = paste(Outcome,vartype)) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') %>%
  mutate(location=-0.535) %>%
  mutate(skips = 'Missing data\nomitted')

multivariate.missing = plot_many_coef(multi.missingSeq,'colorVar')

colors2 = c('palegreen3','#b19cd9',
            'forestgreen','slateblue4')

silver = c('#898c8a','#898c8a','#898c8a','#898c8a')
colors = c('firebrick1','palegreen3','#5981b1','#b19cd9',
           'firebrick4','forestgreen','#15273c','slateblue4')

multivariate.missing + 
  #xlim(-1.4,0.8) +
  scale_fill_manual(values=silver) +
  scale_color_manual(values=silver) + geom_text(aes(x=location,y=variable,label=signif),size=6.5,position=position_dodge2(width=0.7,preserve="total",padding=0.5)) +
  facet_grid(. ~ Outcome) +
  theme(axis.text.y=element_text(size=11,color='black'),strip.text=element_text(size=11,color='black'),legend.position = 'None') +
  xlab('Adjusted estimated coefficient')
ggsave('figs/manuscript/OR_strainGeneral_missingSeq.pdf',dpi=300,width=6.7,height=4.5)

## Skips
gen.multi.skip0 = many_multi(gen.var, infections,gen.var,'infections')
antigen.multi.skip0 = many_multi(antigen.var,infections,antigen.var,'antigen')
gen.multi.skip1 = many_multi(gen.var, infections.skip1,gen.var,'infections')
antigen.multi.skip1 = many_multi(antigen.var,infections.skip1,antigen.var,'antigen')
gen.multi.skip2 = many_multi(gen.var, infections.skip2,gen.var,'infections')
antigen.multi.skip2 = many_multi(antigen.var,infections.skip2,antigen.var,'antigen')
gen.multi.skip3 = many_multi(gen.var, infections.skip3,gen.var,'infections')
antigen.multi.skip3 = many_multi(antigen.var,infections.skip3,antigen.var,'antigen')
gen.multi.skip4 = many_multi(gen.var, infections.skip4,gen.var,'infections')
antigen.multi.skip4 = many_multi(antigen.var,infections.skip4,antigen.var,'antigen')
gen.multi.skip5 = many_multi(gen.var, infections.skip5,gen.var,'infections')
antigen.multi.skip5 = many_multi(antigen.var,infections.skip5,antigen.var,'antigen')

multi.skip0 = rbind(gen.multi.skip0,antigen.multi.skip0) %>%
  mutate(skips=0) %>%
  mutate(colorVar = skips) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') 

multi.skip1 = rbind(gen.multi.skip1,antigen.multi.skip1) %>%
  mutate(skips=1) %>%
  mutate(colorVar = skips) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') 

multi.skip2 = rbind(gen.multi.skip2,antigen.multi.skip2) %>%
  mutate(skips=2) %>%
  mutate(colorVar = skips) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') 

multi.skip3 = rbind(gen.multi.skip3,antigen.multi.skip3) %>%
  mutate(skips=3) %>%
  mutate(colorVar = skips) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') 

multi.skip4 = rbind(gen.multi.skip4,antigen.multi.skip4) %>%
  mutate(skips=4) %>%
  mutate(colorVar = skips) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') 

multi.skip5 = rbind(gen.multi.skip5,antigen.multi.skip5) %>%
  mutate(skips=5) %>%
  mutate(colorVar = skips) %>%
  mutate(signif = ifelse(sign(`5 %`)!=sign(`95 %`),'',
                         ifelse(sign(`2.5 %`)!=sign(`97.5 %`),".",
                                ifelse(sign(`0.5 %`)!=sign(`99.5 %`),'*',
                                       ifelse(sign(`0.05 %`)!=sign(`99.95 %`),'**','***'))))) %>%
  mutate(oddsratio = 'Adjusted') 

multi.skips = rbind(multi.skip0,multi.skip1,multi.skip2,multi.skip3,multi.skip4,multi.skip5) %>%
  mutate(location=-0.63) %>%
  mutate(colorVar = factor(colorVar))

multivariate.skips = plot_many_coef(multi.skips,'colorVar')

multivariate.skips+ 
  #xlim(-1.4,0.8) +
  scale_color_discrete(name='Number of\ndetection skips?') +
  scale_fill_discrete(name='Number of\ndetection skips?') +
  geom_text(aes(x=location,y=variable,label=signif),size=6.5,position=position_dodge2(width=0.7,preserve="total",padding=0.5)) +
  facet_grid(. ~ Outcome) +
  theme(axis.text.y=element_text(size=11,color='black'),strip.text=element_text(size=11,color='black'),legend.position = 'bottom') +
  xlab('Adjusted estimated coefficient')
ggsave('figs/manuscript/OR_strainGeneral_skips.pdf',dpi=300,width=6.7,height=6)



## Robustness
multi.skips$skips = as.character(multi.skips$skips)
multi.robust = full_join(multi.missingSeq,multi.skips) %>%
  mutate(location = -0.65)
multi.robust$skips = factor(multi.robust$skips,levels=c(0,'Missing data\nomitted', 1, 2, 3, 4, 5), labels = c('Missing data\nsimulated; 0 skips', 'Missing data\nomitted','1 skip','2 skips','3 skips','4 skips','5 skips'))
multivariate.robust= plot_many_coef(multi.robust,'skips')

colors.robust = c('black','#898c8a',"#F8766D","#A3A500","#00BF7D","#00B0F6","#E76BF3")

multivariate.robust+ 
  #xlim(-1.4,0.8) +
  scale_color_manual(name='Dataset',values=colors.robust) +
  scale_fill_manual(name='Dataset',values=colors.robust) +
  geom_text(aes(x=location,y=variable,label=signif),size=6.5,position=position_dodge2(width=0.7,preserve="total",padding=0.5)) +
  facet_grid(. ~ Outcome) +
  theme(axis.text.y=element_text(size=11,color='black'),strip.text=element_text(size=11,color='black'),legend.position = 'right') +
  xlab('Adjusted estimated coefficient')
ggsave('figs/manuscript/OR_strainGeneral_robust.pdf',dpi=300,width=7,height=8)


## Plot relationships

pal1 = c('firebrick1','#b19cd9')
pal2 = c('#54083e','#18392b')
pal3 = c('#731D5B','#336E56')
palette_check(pal1, plot = TRUE)
palette_check(pal2, plot = TRUE)
palette_check(pal3,plot=TRUE)

colors = c('firebrick1','palegreen3','#5981b1','#b19cd9',
           'firebrick4','forestgreen','#15273c','slateblue4')

infections %>%
  group_by(cohortid) %>% 
  summarise(maxage = max(age)) %>%
  right_join(infections) %>%
  filter(maxage>5.5) %>%
  #mutate(cohortid = as.factor(cohortid)) %>%
  ggplot(aes(x=infectNumber, y=logPdens)) +
  geom_point(alpha=0.4) +
  geom_smooth(method='gam') + 
  theme_minimal() +
  xlab('Number of infections') +
  ylab('Log10(Parasite density)') #+ 
#stat_cor(method = "pearson")
ggsave('figs/manuscript/pdens_infectNumber_s3tim.pdf',dpi=300,width=2.1,height=2)



infections %>%
  ggplot(aes(x=infectNumber, y=logPdens,fill=simPdens,color=simPdens)) +
  geom_point(alpha=0.3) + #,color='#b19cd9',fill='#b19cd9') +
  scale_color_manual(values=c('#b19cd9','#7E8282'), labels=c("","LAMP(+) only"),name="") +
  scale_fill_manual(values=c('#b19cd9','#7E8282'), labels=c("","LAMP(+) only"),name="") +
  geom_smooth(color='#b19cd9',fill='#b19cd9',method='gam') + 
  theme_minimal() +
  theme(legend.position="none") + 
  xlab('Number of infections') +
  ylab('Log10(Parasite density)') #+ 
#stat_cor(method = "pearson")
ggsave('figs/manuscript/pdens_infectNumber_s3tim.pdf',dpi=300,width=2.2,height=2.1)

infections %>%
  ggplot(aes(x=infectNumber, y=logPdens,fill=simPdens,color=simPdens)) +
  geom_point(alpha=0.3) + #,color='#b19cd9',fill='#b19cd9') +
  scale_color_manual(values=c('#b19cd9','#7E8282'), labels=c("","LAMP(+) only"),name="") +
  scale_fill_manual(values=c('#b19cd9','#7E8282'), labels=c("","LAMP(+) only"),name="") +
  geom_smooth(color='#b19cd9',fill='#b19cd9',method='gam') + 
  theme_minimal() +
  guides(
    color = guide_legend(
      override.aes = list(alpha = 1)
    )
  ) + 
  xlab('Number of infections') +
  ylab('Log10(Parasite density)') #+ 
#stat_cor(method = "pearson")
ggsave('figs/manuscript/pdens_infectNumber_s3tim_legend.pdf',dpi=300,width=4,height=2.1)

infections %>%
  ggplot(aes(x=infectNumber, y=temperature)) +
  geom_point(alpha=0.2,color='slateblue4',fill='slateblue4',size=2) +
  geom_smooth(color='slateblue4',fill='slateblue4',method='gam') + 
  theme_minimal() +
  xlab('Number of infections') +
  ylab('Temperature (Celsius)') #+ 
#stat_cor(method = "pearson")
ggsave('figs/manuscript/temp_infectNumber_s3tim.pdf',dpi=300,width=3,height=2.5)



infections.microscopic %>%
  ggplot(aes(x=infectNumber, y=logPdens)) +
  geom_point(alpha=0.1,color='#336E56',fill='#336E56') +
  geom_smooth(color='#336E56',fill='#336E56',method='gam') + 
  theme_minimal() +
  xlab('Number of infections') +
  ylab('Log10(Parasite density)') #+ 
#stat_cor(method = "pearson")
#ggsave('figs/manuscript/pdens_infectNumber_s3tim.pdf',dpi=300,width=2.1,height=2)


infections %>%
    ggplot(aes(x=AMA1Before, y=logPdens)) +
    geom_point(alpha=0.1,color='#731D5B',fill='#731D5B') +
    geom_smooth(color='#731D5B',fill='#731D5B',method='gam') + 
    theme_minimal() +
    xlab('Number of exposures\nto AMA1 haplotype') +
    ylab('Log10(Parasite density)') #+ 
    #stat_cor(method = "pearson")
ggsave('figs/manuscript/pdens_ama1before_s3tim.pdf',dpi=300,width=2.2,height=2.1)

infections %>%
  ggplot(aes(x=C1LBefore, y=logPdens,fill=simPdens,color=simPdens)) +
  geom_point(alpha=0.1) + #,color='palegreen3',fill='palegreen3',) +
  scale_color_manual(values=c('palegreen3','#7E8282'), labels=c("","LAMP(+) only"),name="") +
  scale_fill_manual(values=c('palegreen3','#7E8282'), labels=c("","LAMP(+) only"),name="") +
  geom_smooth(color='palegreen3',fill='palegreen3',method='gam') + 
  theme_minimal() +
  theme(axis.title.y = element_text(hjust = 1),legend.position="none")+
  xlab('Average number of exposures\nto C1L haplotype(s)') +
  ylab('Log10(Parasite density)') #+ 
ggsave('figs/manuscript/pdens_c1before_s3tim.pdf',dpi=300,width=2.2,height=2.1)

infections %>%
  ggplot(aes(x=C1LBefore, y=temperature)) +
  geom_point(alpha=0.1,color='forestgreen',fill='forestgreen',size=2) +
  geom_smooth(color='forestgreen',fill='forestgreen',method='gam') + 
  theme_minimal() +
  xlab('Average number of exposures\nto C1L haplotype(s)') +
  ylab('Temperature (Celsius)')# + 
  #stat_cor(method = "pearson")
ggsave('figs/manuscript/temp_C1LBefore_s3tim.pdf',dpi=300,width=3,height=2.5)

infections %>%
  ggplot(aes(x=propC1LSeen, y=logPdens)) +
  geom_point(alpha=0.2,color='#731D5B',fill='#731D5B',size=2) +
  geom_smooth(color='#731D5B',fill='#731D5B',method='gam') + 
  theme_minimal() +
  xlab('Proportion of C1L seen previously') +
  ylab('Log10(Parasite Density)')# + 
#stat_cor(method = "pearson")
ggsave('figs/manuscript/pdens_C1LSeen_s3tim.pdf',dpi=300,width=3,height=2.5)

infections %>%
  ggplot(aes(x=propC1LSeen, y=temperature)) +
  geom_point(alpha=0.2,color='#731D5B',fill='#731D5B',size=2) +
  geom_smooth(color='#731D5B',fill='#731D5B',method='gam') + 
  theme_minimal() +
  xlab('Proportion of C1L seen previously') +
  ylab('Temperature (Celsius)')# + 
#stat_cor(method = "pearson")
ggsave('figs/manuscript/temp_C1LSeen_s3tim.pdf',dpi=300,width=3,height=2.5)

infections %>%
  ggplot(aes(x=age, y=temperature)) +
  geom_point(alpha=0.2,color='#731D5B',fill='#731D5B',size=2) +
  geom_smooth(color='#731D5B',fill='#731D5B',method='gam') + 
  theme_minimal() +
  xlab('Age') +
  ylab('Temperature (Celsius)')# + 
#stat_cor(method = "pearson")
#ggsave('figs/manuscript/temp_C1LBefore_s3tim.pdf',dpi=300,width=3,height=2.5)

infections %>%
  ggplot(aes(x=age, y=infectNumber)) +
  geom_point(alpha=0.2,color='#731D5B',fill='#731D5B',size=2) +
  geom_smooth(color='#731D5B',fill='#731D5B',method='gam') + 
  theme_minimal() +
  xlab('Age') +
  ylab('Infection number')# + 
#stat_cor(method = "pearson")
#ggsave('figs/manuscript/temp_C1LBefore_s3tim.pdf',dpi=300,width=3,height=2.5)



cor.test(infections$infectNumber, infections$logPdens)
cor.test(infections$C1LBefore, infections$logPdens)


cor.test(infections$infectNumber, infections$temperature)
cor.test(infections$C1LBefore, infections$temperature)
