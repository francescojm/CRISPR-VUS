# Set working directory to root folder 

################## PART 1

set.seed(123)

library(tidyverse)
library(ggrepel)
library(pheatmap)

# Setting paths
pathdata <- "data"
resultPath <- "results/"
figures_dir <- file.path(resultPath, "_figures_source")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

######################
### Cell lines with mutations in driver genes of other tissues
### Are they mis-classified cell lines?
######################
##import expression data
load(paste(pathdata, "/Robj/basal_exp.RData", sep=""))
load(paste(pathdata, "/Robj/proteome_mat.RData", sep=""))
load(paste(pathdata, "/Robj/drugs_lnIC50_gdscAll.RData", sep=""))

###loading input data
gene_annot <- read_csv(paste(pathdata, "/raw/gene_identifiers_20241212.csv", sep=""))
### gene_identifiers_20191101 downloaded from https://cog.sanger.ac.uk/cmp/download/gene_identifiers_20241212.csv on 20250221

CMP_annot <- read_csv(paste(pathdata,"/raw/model_list_20241120.csv", sep="")) 
### model_list_20240110.csv downloaded from https://cog.sanger.ac.uk/cmp/download/model_list_20241120.csv on 20250129

scaled_depFC<-read.csv(paste(pathdata,'/raw/CRISPRGeneEffect.csv', sep=""), row.names = 1)
colnames(scaled_depFC)<-gsub("\\..*","",colnames(scaled_depFC))
###scaled essentiality matrices downloaded from https://depmap.org/portal/data_page/?tab=allData on 20250129 (24Q4)

toremove<-which(is.na(CMP_annot$model_id[match(rownames(scaled_depFC),CMP_annot$BROAD_ID)]))
scaled_depFC<-scaled_depFC[-toremove,]
rownames(scaled_depFC)<-CMP_annot$model_id[match(rownames(scaled_depFC),CMP_annot$BROAD_ID)]

scaled_depFC<-t(scaled_depFC)

#remove genes with missing values
scaled_depFC<-scaled_depFC[-which(rowSums(is.na(scaled_depFC))>0),]
#create a binarized matrix (essential vs non-essential)
bdep<-scaled_depFC
bdep[scaled_depFC<=(-0.5)]<-1
bdep[scaled_depFC>(-0.5)]<-0

load(paste(pathdata,'/Robj/ADaM.RData', sep=""))
load(paste(pathdata,'/Robj/FiPer_outputs.RData', sep=""))
### Rbjects precomputed as in Vinceti et al, BMC Genomics, 2021

cl_variants <- read_csv(paste(pathdata,'/raw/mutations_all_20241212.csv', sep=""))
### mutations_all_20230202 downloaded from  https://cog.sanger.ac.uk/cmp/download/mutations_all_20241212.zip on 20250221

cl_variants <- cbind(cl_variants,gene_annot$hgnc_symbol[match(cl_variants$gene_id,gene_annot$gene_id)])
colnames(cl_variants)[ncol(cl_variants)]<-'gene_symbol_2023'


#select only cell lines with data in both CRISPR screens and CMP annotation file
CMP_annot<-CMP_annot[which(is.element(CMP_annot$model_id,colnames(scaled_depFC))),]

#select tissues
tissues<-CMP_annot$cancer_type
st<-summary(as.factor(tissues))

tissues<-sort(setdiff(tissues,names(which(st<5))))
tissues<-setdiff(tissues,c('Other Solid Carcinomas','Other Solid Cancers','Other Sarcomas', "Other Blood Cancers", "Non-Cancerous"))

CMP_annot<-CMP_annot[which(is.element(CMP_annot$cancer_type,tissues)),]

tissues<-sort(tissues)


##driver genes
inTOgen_drivers<-read.table(paste(pathdata,"/raw/2024-06-18_IntOGen-Drivers/Compendium_Cancer_Genes.tsv", sep=""), sep='\t',stringsAsFactors = FALSE,header=TRUE)
driver_genes<-unique(inTOgen_drivers$SYMBOL)
  
cancer_match<-read.csv(paste(pathdata,'/raw/intOGen ctype mapping_AS_v2.csv',sep=''),header = TRUE,row.names = 1, sep=";")

tissues_res <- sub("_results\\.RData$", "", list.files(path = resultPath, pattern = "_results\\.RData$"))
tissues_res <- setdiff(tissues_res, "_CIVIC")

results<-list()
ind_iter<-0
for(ctiss in tissues_res){
  ind_iter<-ind_iter+1
  load(file.path(resultPath, paste0(ctiss, "_results.RData")))
  results[[ind_iter]] <- RESTOT
}
names(results)<-tissues_res

cancer_match_long_CMP<-c()
cancer_match_long_into<-c()
for(i in 1:nrow(cancer_match)){
  cancer_match_long_into<-c(cancer_match_long_into, unlist(strsplit(cancer_match[i,1], " \\| ")))
  cancer_match_long_CMP<-c(cancer_match_long_CMP, rep(rownames(cancer_match)[i],length(unlist(strsplit(cancer_match[i,1], " \\| ")))))
}
cancer_match_long<-cbind(cancer_match_long_CMP, cancer_match_long_into)

##################################
### count the number of gene-cell line to be tested
###################################

comb_tests<-c()
  for(ctiss in tissues_res){
    print(ctiss)
    #all genes known to be driver in the specific cancer type
    known<-unique(inTOgen_drivers$SYMBOL[ inTOgen_drivers$CANCER_TYPE %in% setdiff(unlist(strsplit( cancer_match[ctiss,1], " | ")), "|")])
    #all genes known to be driver in any cancer type that are found as DAM-bearing
    total_found<-intersect(results[[ctiss]]$GENE[results[[ctiss]]$rank_ratio<1.6 & results[[ctiss]]$medFitEff< -.5 & results[[ctiss]]$empP_FDR < 0.2], driver_genes)
    novel_all<-setdiff(total_found, known)
    
    for(novel in novel_all){
      print(novel)
      type<-na.omit(unique(cancer_match_long[which(cancer_match_long[,2] %in% inTOgen_drivers$CANCER_TYPE[inTOgen_drivers$SYMBOL==novel]), 1]))
      comb<-paste(ctiss, unlist(strsplit(results[[ctiss]]$ps_cl[results[[ctiss]]$GENE==novel], ", ")))
      
    ##cell lines with mutation in the novel genes found through our analysis
      comb_tests<-c(comb_tests, paste(rep(comb, each = length(type)), type, sep = "."))
      
    }
  }
print(paste("combinations of gene-cell line- alternate cancer type to be tested for misclassification:", length(comb_tests)))
print(paste("number of cell lines-alternate cancer type to be tested for misclassification:", length(unique(comb_tests))))

#################################################
###test whether cell lines of the same tissue are more similar to the selected cl than cell lines of other tissues 
################################################

cl_similarity<-function(omic, omic_name){
  inn<-0
  all_lines<-unique(CMP_annot$model_id[CMP_annot$cancer_type %in% tissues])
all_lines_sel<-intersect(all_lines, colnames(omic))
extracor<-cor(omic[,all_lines_sel], use = "pairwise.complete.obs")

set.seed(75973759)
misclass_result_all <-as.data.frame(matrix(nrow=1,ncol=length(tissues)*2+6))
colnames(misclass_result_all)<-c("line", "gene", "inexpr", "tumor", "other_type", "average_int_corr", tissues, paste(tissues, "pval"))

for(ctiss in tissues_res){
  print(ctiss)
  #all genes known to be driver in the specific cancer type
  known<-unique(inTOgen_drivers$SYMBOL[ inTOgen_drivers$CANCER_TYPE %in% setdiff(unlist(strsplit( cancer_match[ctiss,1], " | ")), "|")])
  #all genes known to be driver in any cancer type that are found as DAM-bearing
  total_found<-intersect(results[[ctiss]]$GENE[results[[ctiss]]$rank_ratio<1.71 & results[[ctiss]]$medFitEff< -.5 & results[[ctiss]]$empP_FDR < 0.2], driver_genes)
  novel_all<-setdiff(total_found, known)
  
  for(novel in novel_all){
  
  all_lines_ctiss<-unique(CMP_annot$model_id[CMP_annot$cancer_type==ctiss])
  ##cell lines with mutation in the novel genes found through our analysis
  lines_ctiss_sel<-unlist(strsplit(results[[ctiss]]$ps_cl[results[[ctiss]]$GENE==novel], ", "))
  
  all_lines_ctiss<-intersect(all_lines_ctiss, colnames(omic))
  lines_ctiss_sel<-intersect(lines_ctiss_sel, colnames(omic))
  
  type<-na.omit(unique(cancer_match_long[which(cancer_match_long[,2] %in% inTOgen_drivers$CANCER_TYPE[inTOgen_drivers$SYMBOL==novel]), 1]))
  
  if(!is.null(type) & length(type)>0 & length(lines_ctiss_sel)>0 & length(all_lines_ctiss)>1){
  
  for(othertype in type){
    inn<-inn+1
    print(inn)
    misclass_result <-as.data.frame(matrix(nrow=length(lines_ctiss_sel),ncol=length(tissues)+6))
    colnames(misclass_result)<-c("line", "gene", "inexpr", "tumor", "other_type", "average_int_corr", tissues)
    rownames(misclass_result)<-lines_ctiss_sel
    misclass_result$line<-lines_ctiss_sel 
    misclass_result$gene<-rep(novel, length(lines_ctiss_sel))
    
    misclass_result$inexpr<-ifelse(misclass_result$line %in% lines_ctiss_sel, "Yes", "No")
    misclass_result$other_type<-othertype
    misclass_result$tumor<-ctiss
    
    cor_int<-cor(omic[,all_lines_ctiss], use = "pairwise.complete.obs")
    
    if(length(lines_ctiss_sel)>1){
      for(line in lines_ctiss_sel){
        cor_int_line<-cor_int[line,-which(colnames(cor_int)==line)]
        
        misclass_result$average_int_corr[misclass_result$line==line]<-mean(cor_int_line)
        corrs<-c()
        for(other_tiss in tissues){
          all_lines_othertype<-unique(CMP_annot$model_id[CMP_annot$cancer_type==other_tiss])
          all_lines_othertype<-intersect(all_lines_othertype, colnames(omic))
          cor_ext_line<-extracor[line,all_lines_othertype]
          corrs<-c(corrs, mean(cor_ext_line, na.rm=T))
        }
        misclass_result[line,tissues]<-corrs
        }
      
      
    } else if(length(lines_ctiss_sel)==1){
      cor_int_line<-cor_int[lines_ctiss_sel,-which(colnames(cor_int)==lines_ctiss_sel)]
      misclass_result$average_int_corr<-mean(cor_int_line)
      
      corrs<-c()
      for(other_tiss in tissues){
        all_lines_othertype<-unique(CMP_annot$model_id[CMP_annot$cancer_type==other_tiss])
        all_lines_othertype<-intersect(all_lines_othertype, colnames(omic))
        cor_ext_line<-extracor[lines_ctiss_sel,all_lines_othertype]
        corrs<-c(corrs, mean(cor_ext_line, na.rm=T))
      }
      misclass_result[lines_ctiss_sel,tissues]<-corrs
    }
    
    misclass_result<-misclass_result[which(misclass_result$inexpr=="Yes"),]
    
    ####randomization
    
    misclass_rand<-list()
    
    for(iter in 1:1000){
      ind<-0
      #reshuffle labels of other tissues
      toreshuff<-setdiff(all_lines_sel, all_lines_ctiss)
      reshuffled<-toreshuff[sample(1:length(toreshuff), length(toreshuff), replace = F)]
      extracor_reshuff<-extracor
      colnames(extracor_reshuff)[match(toreshuff, colnames(extracor_reshuff))]<-reshuffled
      
      if(length(lines_ctiss_sel)>1){
        for(line in lines_ctiss_sel){
          
          ind<-ind+1
          
          if(iter==1){
            misclass_rand[[ind]]<-matrix(nrow=1000, ncol=length(tissues))
            colnames(misclass_rand[[ind]])<-tissues
          }
          
          corrs<-c()
          for(other_tiss in tissues){
            all_lines_othertype<-unique(CMP_annot$model_id[CMP_annot$cancer_type==other_tiss])
            all_lines_othertype<-intersect(all_lines_othertype, colnames(omic))
            cor_ext_line<-extracor_reshuff[line,all_lines_othertype]
            corrs<-c(corrs, mean(cor_ext_line, na.rm=T))
          }
          misclass_rand[[ind]][iter,tissues]<-corrs
        }
        
        
      } else if(length(lines_ctiss_sel)==1){
        
        ind<-ind+1
        
        if(iter==1){
          misclass_rand[[ind]]<-matrix(nrow=1000, ncol=length(tissues))
          colnames(misclass_rand[[ind]])<-tissues
        }
      
        corrs<-c()
        for(other_tiss in tissues){
          all_lines_othertype<-unique(CMP_annot$model_id[CMP_annot$cancer_type==other_tiss])
          all_lines_othertype<-intersect(all_lines_othertype, colnames(omic))
          cor_ext_line<-extracor_reshuff[lines_ctiss_sel,all_lines_othertype]
          corrs<-c(corrs, mean(cor_ext_line, na.rm=T))
        }
        misclass_rand[[ind]][iter,tissues]<-corrs
      }
    }
    if(nrow(misclass_result)!=length(misclass_rand)){
      print("Not matching")
      print(ctiss)
      print(novel)
    }
    
    
    misclass_result_p<-matrix(nrow=nrow(misclass_result), ncol=length(tissues))
    colnames(misclass_result_p)<-tissues
    for(ind in 1:nrow(misclass_result)){
    empirical_p<-colSums(t(t(misclass_rand[[ind]][,tissues])>=unlist(misclass_result[ind,tissues])))/1000
    misclass_result_p[ind,tissues]<-empirical_p
    }
    colnames(misclass_result_p)<-paste(colnames(misclass_result_p), "pval")
    misclass_result<-cbind.data.frame(misclass_result, misclass_result_p)
    
    misclass_result_all<-rbind(misclass_result_all, misclass_result)
  }
    
    
    
  }
  }
}

save(misclass_result_all, file = file.path(resultPath, paste0("misclass_", omic_name, "_rank.RData")))   
}

#######################
## run with different omics
######################

cl_similarity(omic=basal_exp, omic_name = "expr")
cl_similarity(omic=proteome_mat, omic_name = "prot")
cl_similarity(omic=drugs_lnIC50, omic_name = "drugs")
cl_similarity(omic=scaled_depFC, omic_name = "ess")


###################### PART 2

load(paste(resultPath, "misclass_expr_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
all_expr<-matrix(nrow=1,ncol=4)
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  cor_other<-misclass_result_all[i,othertype]
  p_other<-misclass_result_all[i,paste(othertype, "pval")]
  line<-misclass_result_all[i,"line"]
  all_expr<-rbind(all_expr, c(line, cor_tum, cor_other, p_other))
}
all_expr<-as.data.frame(all_expr)
colnames(all_expr)<-c("line", "cor_tum", "cor_other", "p_other")
all_expr$p_other[all_expr$p_other==0]<-0.01
all_expr$line[all_expr$line!="TYK-nu"]<-NA
p1<-ggplot(all_expr, aes(x=as.numeric(cor_tum), y=as.numeric(cor_other), label=line, colour=-log10(as.numeric(p_other))))+geom_point()+theme_classic()+
  geom_abline(slope = 1)+geom_label_repel(max.overlaps = 10)+xlab("Correlation with tumor of origin")+
  ylab("Correlation with alternate cancer type")+ guides(colour=guide_legend(title="-log10(p-value)"))

p1_hist<-ggplot(all_expr, aes(x=as.numeric(cor_other)-as.numeric(cor_tum), label=line, colour=-log10(as.numeric(p_other))))+
  geom_histogram()+theme_classic()+geom_vline(xintercept = 0, colour="red")+xlab("Correlation difference")

print(paste("Number of tested combinations", nrow(misclass_result_all)))
print(paste("Number of positive tests", sum((as.numeric(all_expr$cor_other)-as.numeric(all_expr$cor_tum))>0, na.rm=T)))

load(paste(resultPath, "misclass_ess_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
all_expr<-matrix(nrow=1,ncol=4)
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  cor_other<-misclass_result_all[i,othertype]
  p_other<-misclass_result_all[i,paste(othertype, "pval")]
  line<-misclass_result_all[i,"line"]
  all_expr<-rbind(all_expr, c(line, cor_tum, cor_other, p_other))
}
all_expr<-as.data.frame(all_expr)
colnames(all_expr)<-c("line", "cor_tum", "cor_other", "p_other")
all_expr$p_other[all_expr$p_other==0]<-0.01
#all_expr$line[all_expr$line!="TYK-nu"]<-NA
p2<-ggplot(all_expr, aes(x=as.numeric(cor_tum), y=as.numeric(cor_other), label=line, colour=-log10(as.numeric(p_other))))+geom_point()+theme_classic()+
  geom_abline(slope = 1)+geom_label_repel(max.overlaps = 10)+xlab("Correlation with tumor of origin")+
  ylab("Correlation with alternate cancer type")+ guides(colour=guide_legend(title="-log10(p-value)"))

p2_hist<-ggplot(all_expr, aes(x=as.numeric(cor_other)-as.numeric(cor_tum), label=line, colour=-log10(as.numeric(p_other))))+
  geom_histogram()+theme_classic()+geom_vline(xintercept = 0, colour="red")+xlab("Correlation difference")

print(paste("Number of tested combinations", nrow(misclass_result_all)))
print(paste("Number of positive tests", sum((as.numeric(all_expr$cor_other)-as.numeric(all_expr$cor_tum))>0, na.rm=T)))

load(paste(resultPath, "misclass_drugs_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
all_expr<-matrix(nrow=1,ncol=4)
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  cor_other<-misclass_result_all[i,othertype]
  p_other<-misclass_result_all[i,paste(othertype, "pval")]
  line<-misclass_result_all[i,"line"]
  all_expr<-rbind(all_expr, c(line, cor_tum, cor_other, p_other))
}
all_expr<-as.data.frame(all_expr)
colnames(all_expr)<-c("line", "cor_tum", "cor_other", "p_other")
all_expr$p_other[all_expr$p_other==0]<-0.01
all_expr$line[all_expr$line!="TYK-nu"]<-NA

p3<-ggplot(all_expr, aes(x=as.numeric(cor_tum), y=as.numeric(cor_other), label=line, colour=-log10(as.numeric(p_other))))+geom_point()+theme_classic()+
  geom_abline(slope = 1)+geom_label_repel(max.overlaps = 10)+xlab("Correlation with tumor of origin")+
  ylab("Correlation with alternate cancer type")+ guides(colour=guide_legend(title="-log10(p-value)"))

p3_hist<-ggplot(all_expr, aes(x=as.numeric(cor_other)-as.numeric(cor_tum), label=line, colour=-log10(as.numeric(p_other))))+
  geom_histogram()+theme_classic()+geom_vline(xintercept = 0, colour="red")+xlab("Correlation difference")

print(paste("Number of tested combinations", nrow(misclass_result_all)))
print(paste("Number of positive tests", sum((as.numeric(all_expr$cor_other)-as.numeric(all_expr$cor_tum))>0, na.rm=T)))

load(paste(resultPath, "misclass_prot_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
all_expr<-matrix(nrow=1,ncol=4)
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  cor_other<-misclass_result_all[i,othertype]
  p_other<-misclass_result_all[i,paste(othertype, "pval")]
  line<-misclass_result_all[i,"line"]
  all_expr<-rbind(all_expr, c(line, cor_tum, cor_other, p_other))
}
all_expr<-as.data.frame(all_expr)
colnames(all_expr)<-c("line", "cor_tum", "cor_other", "p_other")
all_expr$p_other[all_expr$p_other==0]<-0.01
#all_expr$line[all_expr$line!="TYK-nu"]<-NA
p4<-ggplot(all_expr, aes(x=as.numeric(cor_tum), y=as.numeric(cor_other), label=line, colour=-log10(as.numeric(p_other))))+geom_point()+theme_classic()+
  geom_abline(slope = 1)+geom_label_repel(max.overlaps = 10)+xlab("Correlation with tumor of origin")+
  ylab("Correlation with alternate cancer type")+ guides(colour=guide_legend(title="-log10(p-value)"))

p4_hist<-ggplot(all_expr, aes(x=as.numeric(cor_other)-as.numeric(cor_tum), label=line, colour=-log10(as.numeric(p_other))))+
  geom_histogram()+theme_classic()+geom_vline(xintercept = 0, colour="red")+xlab("Correlation difference")

print(paste("Number of tested combinations", nrow(misclass_result_all)))
print(paste("Number of positive tests", sum((as.numeric(all_expr$cor_other)-as.numeric(all_expr$cor_tum))>0, na.rm=T)))

pdf(file.path(figures_dir, "misclass_expr_scatter.pdf"), 5, 5)
print(p1)
dev.off()

pdf(file.path(figures_dir, "misclass_ess_scatter.pdf"), 5, 5)
print(p2)
dev.off()

pdf(file.path(figures_dir, "misclass_drugs_scatter.pdf"), 5, 5)
print(p3)
dev.off()

pdf(file.path(figures_dir, "misclass_prot_scatter.pdf"), 5, 5)
print(p4)
dev.off()

# Extended data figures 5e-5f-5g-5h

pdf(file.path(figures_dir, "misclass_expr_hist.pdf"), 5, 5)
print(p1_hist)
dev.off()

pdf(file.path(figures_dir, "misclass_ess_hist.pdf"), 5, 5)
print(p2_hist)
dev.off()

pdf(file.path(figures_dir, "misclass_drugs_hist.pdf"), 5, 5)
print(p3_hist)
dev.off()

pdf(file.path(figures_dir, "misclass_prot_hist.pdf"), 5, 5)
print(p4_hist)
dev.off()


################## PART 3

load(paste(resultPath, "misclass_expr_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  max_cor<-which.max(misclass_result_all[i,c(7:42)])
  if(colnames(misclass_result_all[i,c(7:42)])[max_cor]==othertype & misclass_result_all[i,-c(1:42)][max_cor]<0.05){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_expr_sel<-misclass_result_all[ind_sel,]

load(paste(resultPath, "misclass_ess_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  max_cor<-which.max(misclass_result_all[i,c(7:42)])
  if(colnames(misclass_result_all[i,c(7:42)])[max_cor]==othertype & misclass_result_all[i,-c(7:42)][max_cor]<0.05){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_ess_sel<-misclass_result_all[ind_sel,]

load(paste(resultPath, "misclass_drugs_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  max_cor<-which.max(misclass_result_all[i,c(7:42)])
  if(colnames(misclass_result_all[i,c(7:42)])[max_cor]==othertype & misclass_result_all[i,-c(1:42)][max_cor]<0.05){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_drugs_sel<-misclass_result_all[ind_sel,]

load(paste(resultPath, "misclass_prot_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  max_cor<-which.max(misclass_result_all[i,c(7:42)])
  if(colnames(misclass_result_all[i,c(7:42)])[max_cor]==othertype & misclass_result_all[i,-c(1:42)][max_cor]<0.05){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_prot_sel<-misclass_result_all[ind_sel,]



Reduce(intersect, list(misclass_expr_sel$line, misclass_drugs_sel$line, misclass_ess_sel$line, misclass_prot_sel$line))

table(c(unique(misclass_expr_sel$line), unique(misclass_drugs_sel$line), unique(misclass_ess_sel$line), unique(misclass_prot_sel$line)))

#SIDM00460 in 3

################################
#######plots
#################################

load(paste(resultPath, "misclass_expr_rank.RData", sep=""))
misclass_expr<-misclass_result_all


load(paste(resultPath, "misclass_ess_rank.RData", sep=""))
misclass_ess<-misclass_result_all


load(paste(resultPath, "misclass_drugs_rank.RData", sep=""))
misclass_drugs<-misclass_result_all

load(paste(resultPath, "misclass_prot_rank.RData", sep=""))
misclass_prot<-misclass_result_all


###########
## Look for cell lines consistently not at the top
##########

load(paste(resultPath, "misclass_expr_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  p_othertype<-misclass_result_all[i,paste(othertype, "pval")]
  cor_othertype<-misclass_result_all[i,othertype]
  if(!is.na(cor_othertype)){
    if(cor_othertype>cor_tum & !is.na(p_othertype) & p_othertype<0.25){
      ind_sel<-c(ind_sel, i)
    }
  }
}

misclass_expr_sel<-misclass_result_all[ind_sel,]

load(paste(resultPath, "misclass_ess_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  p_othertype<-misclass_result_all[i,paste(othertype, "pval")]
  cor_othertype<-misclass_result_all[i,othertype]
  if(cor_othertype>cor_tum & !is.na(p_othertype) & p_othertype<0.25){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_ess_sel<-misclass_result_all[ind_sel,]

load(paste(resultPath, "misclass_drugs_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  p_othertype<-misclass_result_all[i,paste(othertype, "pval")]
  cor_othertype<-misclass_result_all[i,othertype]
  if(cor_othertype>cor_tum & !is.na(p_othertype) & p_othertype<0.25){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_drugs_sel<-misclass_result_all[ind_sel,]

load(paste(resultPath, "misclass_prot_rank.RData", sep=""))

misclass_result_all<-misclass_result_all[-1,]
ind_sel<-c()
for(i in 1:nrow(misclass_result_all)){
  tum<-misclass_result_all$tumor[i]
  othertype<-misclass_result_all$other_type[i]
  cor_tum<-misclass_result_all[i,tum]
  p_othertype<-misclass_result_all[i,paste(othertype, "pval")]
  cor_othertype<-misclass_result_all[i,othertype]
  if(cor_othertype>cor_tum & !is.na(p_othertype) & p_othertype<0.25){
    ind_sel<-c(ind_sel, i)
  }
}

misclass_prot_sel<-misclass_result_all[ind_sel,]



misclass_check_all<-matrix(nrow=length(unique(c(c(misclass_expr$line), c(misclass_drugs$line), 
                                                c(misclass_ess$line), c(misclass_prot$line)))), ncol=4)
rownames(misclass_check_all)<-unique(c(c(misclass_expr$line), c(misclass_drugs$line), 
                                       c(misclass_ess$line), c(misclass_prot$line)))
all_lines<-unique(c(c(misclass_expr$line), c(misclass_drugs$line), 
                    c(misclass_ess$line), c(misclass_prot$line)))
misclass_check_all<-list()
misclass_check_all[[1]]<-NA
misclass_check_all[[2]]<-NA
misclass_check_all[[3]]<-NA
misclass_check_all[[4]]<-NA

for(line in all_lines){
  if(!is.na(match(line, misclass_expr_sel$line))){
    misclass_check_all[[1]]<-c(misclass_check_all[[1]], paste(line, misclass_expr_sel$other_type[which(misclass_expr_sel$line==line)]))
  }
  if(!is.na(match(line, misclass_drugs_sel$line))){
    misclass_check_all[[2]]<-c(misclass_check_all[[2]], paste(line, misclass_drugs_sel$other_type[which(misclass_drugs_sel$line==line)]))
  }
  if(!is.na(match(line, misclass_ess_sel$line))){
    misclass_check_all[[3]]<-c(misclass_check_all[[3]], paste(line, misclass_ess_sel$other_type[which(misclass_ess_sel$line==line)]))
  }
  if(!is.na(match(line, misclass_prot_sel$line))){
    misclass_check_all[[4]]<-c(misclass_check_all[[4]], paste(line, misclass_prot_sel$other_type[which(misclass_prot_sel$line==line)]))
  }
}

which(table(c(unique(misclass_check_all[[1]]), unique(misclass_check_all[[2]]), unique(misclass_check_all[[3]]), unique(misclass_check_all[[4]])))>3)
#SIDM00763 removed as HRAS is a driver in NSCLC

corrs_SIDM00227<-rbind(misclass_expr[which(misclass_expr$line=="SIDM00227" & misclass_expr$other_type=="Pancreatic Carcinoma") ,c(7:42)],
                       misclass_drugs[which(misclass_drugs$line=="SIDM00227" & misclass_drugs$other_type=="Pancreatic Carcinoma"),c(7:42)],
                       misclass_ess[which(misclass_ess$line=="SIDM00227" & misclass_ess$other_type=="Pancreatic Carcinoma") ,c(7:42)],
                       misclass_prot[which(misclass_prot$line=="SIDM00227" & misclass_prot$other_type=="Pancreatic Carcinoma") ,c(7:42)])

rownames(corrs_SIDM00227)<-c("Transcriptome", "Drug screens", "Essentiality", "Proteome")
order_SIDM00227<-order(rowMeans(apply(-corrs_SIDM00227,1, rank)))

# Extendend data figure 5c
pdf(file.path(figures_dir, "SIDM00227_misclass.pdf"), 10, 5)
pheatmap(cellwidth = 15, cellheight = 15, corrs_SIDM00227[,order_SIDM00227],  cluster_rows = F, cluster_cols=F, scale="row")
dev.off()

cl<-"SIDM00460"
tum<-"B-Lymphoblastic Leukemia"
corrs_SIDM00460<-rbind(misclass_expr[which(misclass_expr$line==cl & misclass_expr$other_type==tum) ,c(7:42)],
                       misclass_drugs[which(misclass_drugs$line==cl & misclass_drugs$other_type==tum),c(7:42)],
                       misclass_ess[which(misclass_ess$line==cl & misclass_ess$other_type==tum) ,c(7:42)],
                       misclass_prot[which(misclass_prot$line==cl & misclass_prot$other_type==tum) ,c(7:42)])

rownames(corrs_SIDM00460)<-c("Transcriptome", "Drug screens", "Essentiality", "Proteome")
order_SIDM00460<-order(rowMeans(apply(-corrs_SIDM00460,1, rank)))

# Extendend data figure 5d
pdf(file.path(figures_dir, "SIDM00460_misclass.pdf"), 10, 5)
pheatmap(cellwidth = 15, cellheight = 15, corrs_SIDM00460[,order_SIDM00460],  cluster_rows = F, cluster_cols=F, scale="row")
dev.off()










