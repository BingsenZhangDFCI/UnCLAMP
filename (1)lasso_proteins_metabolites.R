library(tidyverse) 
library(glmnet)
library(forcats)
library(ggpubr)
library(ggridges)

setwd("C:/Bingsen/HPOxiMouse/liver_pos_lasso2")
bat_all<- read.delim("C:/Bingsen/HPOxiMouse/liver_pos_lasso2/(0)corrected_matrix_protein_metabolite_liver_massfeature_t.tsv",header=TRUE, stringsAsFactors = F)

bat_protein<-bat_all%>%
  filter(type=="protein")%>%
  select(-type)

depvar0<- bat_all%>%
  filter(type=="metabolite")%>%
  select(-type)

depvar<-as.data.frame(t(depvar0[,2:ncol(depvar0)]))
colnames(depvar)<-depvar0$analyte
rownames(depvar)<-colnames(depvar0[,2:ncol(depvar0)])
depvar$Sample_ID1<-rownames(depvar)



#replace inf with NA
bat_protein<-do.call(data.frame,lapply(bat_protein, function(x) replace(x, is.infinite(x),NA)))

# remove percent NA values that are larger than 50 samples
bat_protein<-bat_protein[rowMeans(is.na(bat_protein[,2:ncol(bat_protein)]))<.306,]
# for validation only 
#bat_protein<-bat_protein%>%filter(!(analyte%in%(coef_variable$metabolites)))


col_names<-bat_protein$analyte
row_names<-colnames(bat_protein[,2:ncol(bat_protein)])

df<-as.data.frame(t(bat_protein[,2:ncol(bat_protein)]))
colnames(df)<-col_names
rownames(df)<-row_names
df$Sample_ID1<-rownames(df)
##scaling 0-100##
#fn <- function(x) x * 100/max(x, na.rm = TRUE)
#indep_var_scaled<-as.data.frame(lapply(bat_protein[,c(2:371)], fn))
indep_var_scaled<-df
protein_scaled <- indep_var_scaled
db_select<-depvar

#make sure tables are sorted before run next line!!!
protein_scaled<-left_join(protein_scaled,db_select,by="Sample_ID1")%>%select(-Sample_ID1)

##lasso##
indep_var_scaled_noNA<-indep_var_scaled[ , colSums(is.na(indep_var_scaled)) == 0]%>%select(-Sample_ID1)
indep_var_scaled_1<-indep_var_scaled%>%select(-Sample_ID1)

indep_var_scaled_noNA_scale<- data.frame(lapply(indep_var_scaled_noNA, function(x) scale(x, center = FALSE, scale = max(x, na.rm = TRUE)/100)))

#i ="Succinate"

coef_final <- data.frame(metabolites = character(0))

for (i in colnames(depvar)){

list<-as.matrix(depvar%>%dplyr::select(i))

#non-scaled

if(any(is.na(list))==T){
  next
} else{

set.seed=100000000
lasso_fat_mass <-cv.glmnet(as.matrix(indep_var_scaled_noNA), list, weights = NULL, offset = NULL, lambda = NULL,
                           type.measure = c("default", "mse", "deviance", "class", "auc", "mae","C"), 
                           nfolds = 10, foldid = NULL, alignment = c("lambda",  "fraction"), 
                           grouped = TRUE, keep = FALSE, parallel = FALSE,
                           gamma = c(0, 0.25, 0.5, 0.75, 1), relax = FALSE, trace.it = 1)


plot(lasso_fat_mass)
coef(lasso_fat_mass)
lasso_fat_mass

coef_lasso<-as.matrix(coef(lasso_fat_mass)[c(2:nrow(coef(lasso_fat_mass))),])
coef_matrix<-as.data.frame(coef_lasso)
coef_matrix$metabolites<-rownames(coef_matrix)
coef_variable<-coef_matrix[coef_matrix$V1!=0,]

indep_var_scaled_noNA_select<-indep_var_scaled_noNA%>%select(coef_variable$metabolites)
indep_var_scaled_noNA_select$fat_mass<-depvar$fat_mass


##p5-Coef of 5 lasso predictors##
if(nrow(coef_variable)==0){
  next
} else {
hits_plot<-coef_variable %>%
  mutate(name = fct_reorder(metabolites, V1)) %>%
  ggplot( aes(x=name, y=V1)) +
  ylab(paste0(i,"_coefficient"))+
  geom_bar(stat="identity", fill="#f68060", alpha=.6, width=.4) +
  coord_flip() +
  xlab("") +
  theme_bw()


##p5-pearson r of prediction##
protein_scaled$lasso_predict<-predict(lasso_fat_mass, as.matrix(indep_var_scaled_noNA))
prediction_plot<-ggscatter(protein_scaled, x = "lasso_predict", y = i, 
          add = "reg.line", conf.int = TRUE, 
          cor.coef = TRUE, cor.method = "pearson",
          xlab = "lasso_prediction", ylab = paste0(i,"_abundance"))

coef_matrix1<-coef_matrix%>%
  dplyr::select(metabolites, V1)%>%
  dplyr::rename(!!i:=V1)

i1<-gsub("\\/", "_or_", i)
ggsave(paste0("C:/Bingsen/HPOxiMouse/liver_pos_lasso2/meta",i1,"_hitsplot.pdf"), plot=hits_plot,width = 10, height = 10, units = "in")
ggsave(paste0("C:/Bingsen/HPOxiMouse/liver_pos_lasso2/meta",i1,"_predictionplot.pdf"),plot=prediction_plot, width = 5, height = 5, units = "in")
write_tsv(coef_matrix1, paste0("C:/Bingsen/HPOxiMouse/liver_pos_lasso2/meta", i1, "_score.tsv"))

if(i==colnames(depvar)[[1]]){
  
  coef_final<-coef_matrix1
  
  
}else{
  coef_final<-left_join(coef_final,coef_matrix1,by="metabolites")
}}}

print(i)
}


#write_tsv(coef_final,"/Users/haopengxiao/Dropbox (Partners HealthCare)/HP/Job search/12062022/lasso/all/metabolite_lasso_list.tsv")

#db<-read.delim("/Users/haopengxiao/Dropbox (Partners HealthCare)/HP/Job search/12062022/lasso/all/metabolite_lasso_list.tsv")


# protein centric plots
db1<-db
db1$count <- rowSums(db[,2:ncol(db)]!=0)

db1$protein<-"protein"
db1<-db1%>%dplyr::filter(count>0)

ggplot(db1, aes(x = count,y=protein)) +
  geom_density_ridges(scale = 4)

hist(db1$count,breaks=31)

db2<-db1%>%select(metabolites,count)%>%filter(count>=10)

ggplot(db2,aes(x=fct_rev(fct_reorder(metabolites, count)),y=count))+
  geom_bar(stat="identity")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

# look for specific protein
db_3<-db%>%filter(grepl("\\$Plin3",metabolites))
db3<-db_3[, colSums(db_3 != 0) > 0]
db4<-as.data.frame(t(db3))
db4$metabolites<-rownames(db4)
db4<-(db4[-1,])

ggplot(db4,aes(x=fct_rev(fct_reorder(metabolites, V1)),y=V1))+
  geom_bar(stat="identity")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
  ylab("coefficient")+
  xlab("Plin3")


####metabolite centric plots
db5<-as.data.frame(t(db[,2:ncol(db)]))
colnames(db5)<-db$metabolites
db5$metabolites<-rownames(db5)
db5<-db5[,c(ncol(db5),1:(ncol(db5)-1))]

db5$count <- rowSums(db5[,2:ncol(db5)]!=0)

db5$protein<-"metabolites"
db6<-db5%>%dplyr::filter(count>0)

ggplot(db6, aes(x = count,y=protein)) +
  geom_density_ridges(scale = 4)

hist(db6$count,breaks=81)

db7<-db6%>%select(metabolites,count)%>%filter(count>=10)

ggplot(db2,aes(x=fct_rev(fct_reorder(metabolites, count)),y=count))+
  geom_bar(stat="identity")+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

#scaled
#lasso_fat_mass <-cv.glmnet(as.matrix(indep_var_scaled_noNA_scale), depvar$Succinate, weights = NULL, offset = NULL, lambda = NULL,
                        #   type.measure = c("default", "mse", "deviance", "class", "auc", "mae","C"), 
                         #  nfolds = 10, foldid = NULL, alignment = c("lambda",  "fraction"), 
                          # grouped = TRUE, keep = FALSE, parallel = FALSE,
                          # gamma = c(0, 0.25, 0.5, 0.75, 1), relax = FALSE, trace.it = 0)

#plot(lasso_fat_mass)
#coef(lasso_fat_mass)
#lasso_fat_mass

#coef_lasso<-as.matrix(coef(lasso_fat_mass)[c(2:nrow(coef(lasso_fat_mass))),])
#coef_matrix<-as.data.frame(coef_lasso)
#coef_matrix$metabolites<-rownames(coef_matrix)
#coef_variable<-coef_matrix[coef_matrix$V1!=0,]

#indep_var_scaled_noNA_select<-indep_var_scaled_noNA%>%select(coef_variable$metabolites)
#indep_var_scaled_noNA_select$fat_mass<-depvar$fat_mass


