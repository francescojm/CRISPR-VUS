# Set working directory to root folder 

library(dplyr)
library(tidyverse)
library(effsize)

results_dir <- 'results/'
data_dir <- 'data'
figures_dir <- file.path(results_dir, "_figures_source")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

load(paste(results_dir,'_totalTestedVariants.RData',sep=''))
cl_variants <- read_csv(file.path(data_dir, "raw/mutations_all_20241212.csv"))

interval<-1:nrow(totalTestedVariants)

# mlist<-read.csv(file.path(data_dir, 'model_list_20210611.csv')) 
mlist<-read.csv(file.path(data_dir, 'raw/model_list_20241120.csv'))

load(file.path(data_dir, "Robj/basa_exp_FPKM.RData"))

basal_EXP_percentile<-100*apply(basal_exp, 2, percent_rank)
dimnames(basal_EXP_percentile)<-dimnames(basal_exp)

load(file.path(data_dir, 'Robj/geneCNV.RData'))
load(file.path(data_dir, 'Robj/loh.RData'))
CMP_annot <- read_csv(file.path(data_dir, "raw/model_list_20241120.csv"))


# to build the set of all the tested variants instances
all_tested_variant_instances<-do.call(rbind,lapply(interval,function(x){
  print(x)

  ps_cls<-totalTestedVariants[x,]$positiveCls

  #ps_cls<-totalTestedVariants[x,]$model_name

  #ps_cls<-unlist(strsplit(ps_cls,', '))

  ps_cls<-unique(unlist(strsplit(ps_cls,', ')))

  ps_cls_names<-mlist[match(ps_cls,mlist$model_id),'model_name']

  ncls<-length(ps_cls)

  gene<-totalTestedVariants[x,]$gene_symbol

  if(is.element(gene,rownames(basal_exp))){

    EXP<-unlist(lapply(1:ncls,function(y){
      if(is.element(ps_cls_names[y],colnames(basal_exp))){
        return(basal_exp[gene,ps_cls_names[y]])
      }else{
        return(NA)
      }
      }))

    EXP_PERC<-unlist(lapply(1:ncls,function(y){
      if(is.element(ps_cls_names[y],colnames(basal_exp))){
        return(basal_EXP_percentile[gene,ps_cls_names[y]])
      }else{
        return(NA)
      }
    }))

    } else{
     EXP<-rep(NA,ncls)
     EXP_PERC<-rep(NA,ncls)
    }

  if(is.element(gene,rownames(geneCNV))){
    gCNV<-unlist(lapply(1:ncls,function(y){
      if(is.element(gene,rownames(geneCNV))){
        bdi<-CMP_annot$BROAD_ID[match(ps_cls_names[y],CMP_annot$model_name)]
        if(!is.na(bdi) & is.element(bdi,colnames(geneCNV))){return(geneCNV[gene,bdi])}else{return(NA)}
      }else{
        return(NA)
      }
    }))
  } else{
    gCNV<-rep(NA,ncls)
  }


  if(is.element(gene,rownames(loh))){
    gLOH<-unlist(lapply(1:ncls,function(y){
      if(is.element(gene,rownames(loh))){
        bdi<-CMP_annot$BROAD_ID[match(ps_cls_names[y],CMP_annot$model_name)]
        if(!is.na(bdi) & is.element(bdi,colnames(loh))){return(loh[gene,bdi])}else{return(NA)}
      }else{
        return(NA)
      }
    }))
  } else{
    gLOH<-rep(NA,ncls)
  }


  ctype<-rep(totalTestedVariants[x,]$cty,ncls)
  gene<-rep(gene,ncls)
  var<-rep(totalTestedVariants[x,]$protein_mutation,ncls)
  return(data.frame(ctype,ps_cls,ps_cls_names,gene,var,EXP,EXP_PERC,gCNV,gLOH))
}))

atvi_sig<-paste(all_tested_variant_instances$ps_cls,all_tested_variant_instances$gene,all_tested_variant_instances$var)
clvi_sig<-paste(cl_variants$model_id,cl_variants$gene_symbol,cl_variants$protein_mutation)

atvi_idx<-match(atvi_sig,clvi_sig)

all_tested_variant_instances<-cbind(all_tested_variant_instances,
                                    cl_variants$effect[atvi_idx],cl_variants$vaf[atvi_idx])
colnames(all_tested_variant_instances)[ncol(all_tested_variant_instances)-1]<-'vtype'
colnames(all_tested_variant_instances)[ncol(all_tested_variant_instances)]<-'vaf'

save(all_tested_variant_instances,
     file=paste(results_dir,'_totalTestedVariantIntances.Rdata',sep=''))

write.table(all_tested_variant_instances,sep='\t',
          file=paste(results_dir,'_totalTestedVariantIntances.tsv',sep=''),quote = FALSE,row.names = FALSE)

load(file=paste(results_dir,'_totalTestedVariantIntances.Rdata',sep=''))

non_expressed_tested_variant_instances<-sum(all_tested_variant_instances$EXP<1,na.rm=TRUE)

fns<-dir(results_dir)

fns<-grep('_results.RData',fns,value = TRUE)

fns<-setdiff(fns,'_CIVIC_results.RData')

allResults<-do.call('rbind',lapply(fns,function(x){
  load(paste(results_dir,x,sep=''))
  RESTOT<-RESTOT[which(RESTOT$medFitEff< -0.5),]
  return(RESTOT)
}))

RR_spectrum<-sort(unique(allResults$rank_ratio))

totalTestedVariants_instances<-nrow(all_tested_variant_instances)

GLOBAL_FDR_RR_only<-do.call(rbind,lapply(1:20,function(x){
  print(x)
  tmpRes<-allResults[which(allResults$rank_ratio<=RR_spectrum[x]),]
  nhits<-nrow(tmpRes)
  NH<-nhits
  allHits<-do.call('rbind',lapply(1:nhits,function(x){
    ps_cls<-allResults$ps_cl[x]
    ps_cls<-unlist(strsplit(ps_cls,', '))
    ncls<-length(ps_cls)
    ps_cls_names<-mlist[match(ps_cls,mlist$model_id),'model_name']
    
    gene<-allResults$GENE[x]
    
    if(is.element(gene,rownames(basal_exp))){
      
      EXP<-unlist(lapply(1:ncls,function(y){
        if(is.element(ps_cls_names[y],colnames(basal_exp))){
          return(basal_exp[gene,ps_cls_names[y]])  
        }else{
          return(NA)
        }
      }))
      
    } else{
      EXP<-rep(NA,ncls) 
    }
    gene<-rep(gene,ncls)
    data.frame(cbind(gene,ps_cls,ps_cls_names,EXP))
    
  }))
  
  falsePositives<-sum(allHits<1,na.rm = TRUE)
  
  P_null<-falsePositives/non_expressed_tested_variant_instances
  RR_th<-RR_spectrum[x]
  FP<-P_null*totalTestedVariants_instances
  nhits<-nrow(allHits)
  FDR<-FP/nhits
  
  return(data.frame(RR_th,NH,
                    nhits,
                    falsePositives,
                    totalTestedVariants_instances,
                    non_expressed_tested_variant_instances,
                    P_null,
                    FP,
                    FDR))
}))

GLOBAL_FDR<-do.call(rbind,lapply(1:20,function(x){
  print(x)
  tmpRes<-allResults[which(allResults$rank_ratio<=RR_spectrum[x] & 
                             allResults$empPval < 0.2 &
                             allResults$hypTest_p < 0.2),]
  nhits<-nrow(tmpRes)
  NH<-nhits
  allHits<-do.call('rbind',lapply(1:nhits,function(x){
    ps_cls<-allResults$ps_cl[x]
    ps_cls<-unlist(strsplit(ps_cls,', '))
    ncls<-length(ps_cls)
    ps_cls_names<-mlist[match(ps_cls,mlist$model_id),'model_name']
    
    gene<-allResults$GENE[x]
    
    if(is.element(gene,rownames(basal_exp))){
      
      EXP<-unlist(lapply(1:ncls,function(y){
        if(is.element(ps_cls_names[y],colnames(basal_exp))){
          return(basal_exp[gene,ps_cls_names[y]])  
        }else{
          return(NA)
        }
      }))
      
    } else{
      EXP<-rep(NA,ncls) 
    }
    gene<-rep(gene,ncls)
    data.frame(cbind(gene,ps_cls,ps_cls_names,EXP))
    
  }))
  falsePositives<-sum(allHits<1,na.rm = TRUE)
  P_null<-falsePositives/non_expressed_tested_variant_instances
  RR_th<-RR_spectrum[x]
  FP<-P_null*totalTestedVariants_instances
  nhits<-nrow(allHits)
  FDR<-FP/nhits
  return(data.frame(RR_th,NH,
                    nhits,
                    falsePositives,
                    totalTestedVariants_instances,
                    non_expressed_tested_variant_instances,
                    P_null,
                    FP,
                    FDR))
}))

# Extended data figure 2a-2b-2c
pdf(file.path(figures_dir, "FDR_RR_threshold.pdf"), width = 15, height = 5)

par(mfrow=c(1,3))

plot(GLOBAL_FDR_RR_only$RR_th,GLOBAL_FDR_RR_only$FDR,log='x',type = 'l',lwd=2,
    col='red',
     main='Empirical decoy-based global FDR',
     xlab='RankRatio Threshold (tau)',ylim=c(0.22,0.24),frame.plot = FALSE,ylab='',las=1)
abline(v=1.709402)

lines(GLOBAL_FDR$RR_th,GLOBAL_FDR$FDR,type = 'l',col='blue',lwd=2)
abline(v=1.709402)

legend('bottomleft',title='Selection criteria',
       legend=c('RankRatio (RR) + median fitness (MF)','RR + MF + empirical and hypergeometric p-values'),
       lwd=2,col=c('red','blue'))
text(1.57,0.24,'operational RR threshold',col='gray',font=3)

plot(GLOBAL_FDR_RR_only$RR_th,GLOBAL_FDR_RR_only$nhits,log='xy',type = 'l',
     col='red',lwd=2,las=1,
     main='Number of DAM-instances',
     ylim=c(2100,2600),xlab='RankRatio Threshold (tau)',frame.plot = FALSE,ylab='')
abline(v=1.709402)
lines(GLOBAL_FDR$RR_th,GLOBAL_FDR$nhits,type = 'l',col='blue',lwd=2)

plot(GLOBAL_FDR_RR_only$RR_th,main='Number of decoy DAM-instances (False Positives)',
     xlab='RankRatio Threshold (tau)',las=1,
     GLOBAL_FDR_RR_only$falsePositives,type = 'l',col='red',lwd=2,frame.plot = FALSE,ylim=c(220,280),ylab='')

lines(GLOBAL_FDR$RR_th,GLOBAL_FDR$falsePositives,type = 'l',col='blue',lwd=2)
abline(v=1.709402)
dev.off()


print(paste('FDR at operational RR threshold = ', GLOBAL_FDR$FDR[nrow(GLOBAL_FDR)]))
print(paste('FDR at operational RR threshold (no pval filtering) = ',
            GLOBAL_FDR_RR_only$FDR[nrow(GLOBAL_FDR)]))

print(paste('Reduction of DAM instances due to p-val filters = ',
100*(1-GLOBAL_FDR$nhits[nrow(GLOBAL_FDR)]/GLOBAL_FDR_RR_only$nhits[nrow(GLOBAL_FDR)])))

print(paste('Reduction of decoy DAM instances due to p-val filters = ',
            100*(1-GLOBAL_FDR$falsePositives[nrow(GLOBAL_FDR)]/GLOBAL_FDR_RR_only$falsePositives[nrow(GLOBAL_FDR)])))

# to build all_DAM_instances and all_DAM_instances_decoupled
tmpRes<-allResults[which(allResults$rank_ratio<=RR_spectrum[20] &
                             allResults$empPval < 0.2 &
                             allResults$hypTest_p < 0.2),]
nhits<-nrow(tmpRes)
NH<-nhits
allHits<-do.call('rbind',lapply(1:nhits,function(x){
    ps_cls<-tmpRes$ps_cl[x]
    ps_cls<-unlist(strsplit(ps_cls,', '))
    ncls<-length(ps_cls)
    ps_cls_names<-mlist[match(ps_cls,mlist$model_id),'model_name']

    gene<-tmpRes$GENE[x]
    var<-tmpRes$var[x]
    ctype<-tmpRes$ctype[x]

    gene<-rep(gene,ncls)
    var_set<-rep(var,ncls)
    ctype<-rep(ctype,ncls)
    data.frame(cbind(ctype,gene,var_set,ps_cls,ps_cls_names))
  }))

nh<-nrow(allHits)

var_set<-lapply(1:nh,function(x){
    print(x)
    vsInstances<-setdiff(unlist(strsplit(allHits$var_set[x],' | ')),"|")

    ii<-which(all_tested_variant_instances$ctype==allHits$ctype[x] &
                all_tested_variant_instances$ps_cls_names==allHits$ps_cls_names[x] &
                all_tested_variant_instances$gene==allHits$gene[x])

    return(paste(intersect(all_tested_variant_instances$var[ii],vsInstances),collapse= ' | '))
})

allHits$var_set<-unlist(var_set)

all_DAM_instances<-allHits

adiSig<-paste(all_DAM_instances$ps_cls,all_DAM_instances$gene)
atviSig<-paste(all_tested_variant_instances$ps_cls,all_tested_variant_instances$gene)

ii<-match(adiSig,atviSig)

all_DAM_instances$EXP<-all_tested_variant_instances$EXP[ii]
all_DAM_instances$EXP_PERC<-all_tested_variant_instances$EXP_PERC[ii]

save(all_DAM_instances,
      file=paste(results_dir,'_all_DAM_instances.Rdata',sep=''))

write.table(all_DAM_instances,sep='\t',
           file=paste(results_dir,'_all_DAM_instances.tsv',sep=''),quote = FALSE,row.names = FALSE)

multipleVar_sameGene_sameCL_idx<-grep(' | ',allHits$var_set)

tmpHits<-allHits
tmpHits<-tmpHits[- multipleVar_sameGene_sameCL_idx,]

toADD<-do.call(rbind,lapply(multipleVar_sameGene_sameCL_idx,function(x){
  currentVarSet<-setdiff(unlist(str_split(allHits$var_set[x],' | ')),"|")
  nv<-length(currentVarSet)

  ss<-NULL
  for (j in 1:nv){
    ss<-rbind(ss,allHits[x,])
  }

  ss$var_set<-currentVarSet
  return(ss)
}))

all_DAM_instances_mmut_decoupled<-rbind(tmpHits,toADD)
all_DAM_instances_mmut_decoupled<-all_DAM_instances_mmut_decoupled[order(all_DAM_instances_mmut_decoupled$ctype,
                                                                         all_DAM_instances_mmut_decoupled$gene,
                                                                         all_DAM_instances_mmut_decoupled$ps_cls),]

adimd_sig<-paste(all_DAM_instances_mmut_decoupled$ps_cls,
                 all_DAM_instances_mmut_decoupled$gene,
                 all_DAM_instances_mmut_decoupled$var_set)

atvi_sig<-paste(all_tested_variant_instances$ps_cls,all_tested_variant_instances$gene,all_tested_variant_instances$var)

atvi_idx<-match(adimd_sig,atvi_sig)

all_DAM_instances_mmut_decoupled<-cbind(all_DAM_instances_mmut_decoupled,
                                     all_tested_variant_instances$EXP[atvi_idx],
                                     all_tested_variant_instances$EXP_PERC[atvi_idx],
                                     all_tested_variant_instances$vtype[atvi_idx],
                                     all_tested_variant_instances$vaf[atvi_idx])

colnames(all_DAM_instances_mmut_decoupled)[6:9]<-c('EXP','EXP_PERC','effect','vaf')

save(all_DAM_instances_mmut_decoupled,
     file=paste(results_dir,'_all_DAM_instances_decoupled.Rdata',sep=''))

write.table(all_DAM_instances_mmut_decoupled,sep='\t',
            file=paste(results_dir,'_all_DAM_instances_decoupled.tsv',sep=''),quote = FALSE,row.names = FALSE)


# to rebuild _allDAMs_COMPLETED_plus_effect
load(file=paste(results_dir,'_allDAMs_COMPLETE.RData',sep=''))
allDAMs <- allDAMs_COMPLETE

adcSig<-paste(allDAMs$GENE,allDAMs$var)
clSig<-paste(cl_variants$gene_symbol,cl_variants$protein_mutation)

ids<-match(adcSig,clSig)
effect<-cl_variants$effect[ids]

allDAMs<-cbind(allDAMs,effect)

save(allDAMs,file=paste(results_dir,'_allDAMs_COMPLETE_plus_effect.RData',sep=''))
write.table(allDAMs,sep='\t', file=paste(results_dir,'_allDAMs_COMPLETE_plus_effect.tsv',sep=''),quote = FALSE,row.names = FALSE)
 

load(file=paste(results_dir,'_allDAMs_COMPLETE_plus_effect.RData',sep=''))

load(paste(results_dir,'_all_DAM_instances_decoupled.Rdata',sep=''))
load(file=paste(results_dir,'_totalTestedVariantIntances.Rdata',sep=''))

atvi_sig<-paste(all_tested_variant_instances$ps_cls,all_tested_variant_instances$gene,all_tested_variant_instances$var)
adimd_sig<-paste(all_DAM_instances_mmut_decoupled$ps_cls,
                  all_DAM_instances_mmut_decoupled$gene,
                  all_DAM_instances_mmut_decoupled$var_set)

is_a_dam<-is.element(atvi_sig,adimd_sig)

# Figure 2b
pdf(file.path(figures_dir, "DAM_expression_pie.pdf"), width = 5, height = 5)
par(mfrow=c(1,1))

n_expressed_DAMs<-sum(all_tested_variant_instances$EXP[is_a_dam==1]>=1,na.rm=TRUE)
n_nonexpressed_DAMs<-sum(all_tested_variant_instances$EXP[is_a_dam==1]<1,na.rm=TRUE)

pie(c(n_expressed_DAMs,n_nonexpressed_DAMs),col=c('#028c8c','#85ccca'),border=FALSE,labels = c('Expressed','Non expressed'))
dev.off()

print(paste(100*n_expressed_DAMs/sum(n_expressed_DAMs,n_nonexpressed_DAMs),'% of DAM instances are expressed (FPKM >= 1)'))

# Figure 2b
pdf(file.path(figures_dir, "DAM_expression_histogram.pdf"), width = 6, height = 5)

hist(all_tested_variant_instances$EXP_PERC[is_a_dam==1],xlab='DAM expression percentile',main='',border='white',col='#028c8c',20)

dev.off()

print(paste(100*sum(all_tested_variant_instances$EXP_PERC[is_a_dam==1]>50,na.rm=TRUE)/sum(!is.na(all_tested_variant_instances$EXP_PERC[is_a_dam==1])),
      '% of DAM isntances over the 50th percentile of basal expression'))

print(paste(100*sum(all_tested_variant_instances$EXP_PERC[is_a_dam==1]>80,na.rm=TRUE)/sum(!is.na(all_tested_variant_instances$EXP_PERC[is_a_dam==1])),
            '% of DAM isntances over the 80th percentile of basal expression'))

print(paste(100*sum(all_tested_variant_instances$EXP_PERC[is_a_dam==1]>=95,na.rm=TRUE)/sum(!is.na(all_tested_variant_instances$EXP_PERC[is_a_dam==1])),
            '% of DAM isntances over the highest percentile of basal expression'))

# Figure 2c
pdf(file.path(figures_dir, "DAM_expression_boxplots.pdf"), width = 10, height = 5)
par(mfrow=c(1,2))
boxplot(log2(all_tested_variant_instances$EXP+1)~(!is_a_dam),xlab='Tested Variant Instances',names=c('DAMs','others'),ylab='log2 (FPRK + 1)',
        col=c('#028c8c','gray'),frame.plot=FALSE,pch=16)
wilcox.test(log2(all_tested_variant_instances$EXP+1)~(!is_a_dam))
cliff.delta(log2(all_tested_variant_instances$EXP+1)~(!is_a_dam))

boxplot(all_tested_variant_instances$EXP_PERC~(!is_a_dam),xlab='Tested Variant Instances',names=c('DAMs','others'),ylab='Basal Exp Percentile',
        col=c('#028c8c','gray'),frame.plot=FALSE,pch=16)
dev.off()
wilcox.test(all_tested_variant_instances$EXP_PERC~(!is_a_dam))
cliff.delta(all_tested_variant_instances$EXP_PERC~(!is_a_dam))



################
library(ggplot2)
library(grid)

stopifnot(
  length(is_a_dam) == nrow(all_tested_variant_instances)
)

group <- factor(
  ifelse(is_a_dam, "DAMs", "Others"),
  levels = c("DAMs", "Others")
)

make_panel <- function(value, ylab, bounds) {
  
  dat <- data.frame(group = group, value = value)
  
  # Use every observation with an available, finite measurement.
  dat <- dat[!is.na(dat$group) & is.finite(dat$value), ]
  
  stopifnot(
    all(dat$value >= bounds[1] & dat$value <= bounds[2]),
    all(table(dat$group) >= 2)
  )
  
  counts <- table(dat$group)
  group_labels <- setNames(
    paste0(
      names(counts), "\n(n = ",
      format(as.integer(counts), big.mark = ",", trim = TRUE),
      ")"
    ),
    names(counts)
  )
  
  # Same smoothing bandwidth for both groups within each panel.
  bandwidth <- bw.nrd0(dat$value)
  
  ggplot(dat, aes(x = group, y = value, fill = group)) +
    geom_violin(
      bw = bandwidth,
      bounds = bounds,
      trim = TRUE,
      scale = "width",
      colour = "black",
      linewidth = 0.35
    ) +
    geom_boxplot(
      width = 0.13,
      coef = 1.5,
      outlier.shape = NA,
      fill = "white",
      colour = "black",
      linewidth = 0.35
    ) +
    scale_fill_manual(
      values = c("DAMs" = "#028c8c", "Others" = "grey")
    ) +
    scale_x_discrete(labels = group_labels) +
    labs(x = "Tested variant instances", y = ylab) +
    theme_classic(base_size = 10, base_family = "Helvetica") +
    theme(
      legend.position = "none",
      axis.text = element_text(colour = "black"),
      plot.margin = margin(8, 12, 8, 8)
    )
}

p1 <- make_panel(
  log2(all_tested_variant_instances$EXP + 1),
  expression(log[2](FPKM + 1)),
  bounds = c(0, Inf)
)

p2 <- make_panel(
  all_tested_variant_instances$EXP_PERC,
  "Within-CCL expression percentile",
  bounds = c(0, 100)
)

# Export both panels on one page, retaining vector graphics.
pdf(
  file.path(figures_dir, "Fig2c_violin.pdf"),
  width = 6.5,
  height = 3.8,
  family = "Helvetica",
  useDingbats = FALSE,
  bg = "white"
)

grid.newpage()
pushViewport(viewport(layout = grid.layout(1, 2)))

print(p1, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p2, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))

dev.off()


expr10 <- all_tested_variant_instances$EXP_PERC / 10

fit<-
  glm(is_a_dam ~ expr10,family = binomial)

# Prediction grid

pred <- data.frame(
  expr_percentile = seq(0, 100, by = 1)
)

pred$expr10 <- pred$expr_percentile / 10

pr <- predict(
  fit,
  newdata = pred,
  type = "link",
  se.fit = TRUE
)

pred$probability <- plogis(pr$fit)

pred$lower <- plogis(pr$fit - 1.96 * pr$se.fit)

pred$upper <- plogis(pr$fit + 1.96 * pr$se.fit)

# Extended data figure 2g
pdf(file.path(figures_dir, "DAM_expression_logistic_regression.pdf"), width = 7, height = 5)
plot(
  pred$expr_percentile,
  pred$probability,
  type = "n",
  xlab = "Basal gene-expression percentile within each CCL",
  ylab = "Predicted probability of DAM classification",
  las = 1,
  bty = "l"
)

# Confidence band

polygon(
   c(pred$expr_percentile, rev(pred$expr_percentile)),
  c(pred$lower, rev(pred$upper)),
  border = NA,
  col = adjustcolor("#85ccca", alpha.f = 0.5)
)

# Fitted curve

lines(
  pred$expr_percentile,
  pred$probability,
  lwd = 2,
  col = "#028c8c"
)

# Annotation
beta <- coef(fit)[2]
OR <- exp(beta)
CI <- exp(confint(fit)[2, ])
P <- summary(fit)$coefficients[2,4]

text(
  x = 5,
  y = max(pred$upper) * 0.9,
  labels = paste("OR =",round(OR,3),'per 10 percentiles\n95% CI:',round(CI[1],3),'-',round(CI[2],3)),
  adj = c(0, 1),
  font = 2
)
dev.off()


##################################################################################################################################################

occEffect<-matrix(c(c(length(which(allDAMs$effect=='missense' & allDAMs$in_a_known_driver)),length(which(allDAMs$effect=='missense' & !allDAMs$in_a_known_driver))),
                    c(length(which(allDAMs$effect=='frameshift' & allDAMs$in_a_known_driver)),length(which(allDAMs$effect=='frameshift' & !allDAMs$in_a_known_driver))),
                    c(length(which(allDAMs$effect=='inframe' & allDAMs$in_a_known_driver)),length(which(allDAMs$effect=='inframe' & !allDAMs$in_a_known_driver)))),2,3)

totals<-colSums(occEffect)

# Extended data figure 2d-2e-2f
pdf(file.path(figures_dir, "DAM_variant_types_VAF_LOH.pdf"), width = 15, height = 5)
par(mfrow=c(1,3))

par(mar=c(4,6,2,2))
tt<-barplot(occEffect[,3:1],horiz = TRUE,log='x',border=FALSE,
            names=paste(c('inframe','frameshift','missense'),rev(totals),sep='\n'),las=2,xlab='n. of DAMs')

red_all_tested_variant_instances<-all_tested_variant_instances[which(is.element(all_tested_variant_instances$vtype,
                                                                                c('frameshift','inframe','missense'))),]
red_is_a_dam<-is_a_dam[which(is.element(all_tested_variant_instances$vtype,
                                        c('frameshift','inframe','missense')))]

boxplot(red_all_tested_variant_instances$vaf[red_is_a_dam]~red_all_tested_variant_instances$vtype[red_is_a_dam],
        xlab='DAMs',ylab='variant allele frequency',frame.plot=FALSE)
wilcox.test(red_all_tested_variant_instances$vaf[red_is_a_dam]~(red_all_tested_variant_instances$vtype[red_is_a_dam]=='frameshift'))
cliff.delta(red_all_tested_variant_instances$vaf[red_is_a_dam]~(red_all_tested_variant_instances$vtype[red_is_a_dam]=='frameshift'))

###########

library(ggplot2)

dat <- data.frame(
  vaf   = red_all_tested_variant_instances$vaf[red_is_a_dam],
  vtype = red_all_tested_variant_instances$vtype[red_is_a_dam]
)

# Retain observations with available VAF and variant type
dat <- dat[is.finite(dat$vaf) & !is.na(dat$vtype), ]
dat$vtype <- droplevels(factor(dat$vtype))

counts <- table(dat$vtype)

stopifnot(
  nrow(dat) > 0,
  all(dat$vaf >= 0 & dat$vaf <= 1),
  all(counts >= 2)
)

group_labels <- setNames(
  paste0(
    names(counts), "\n(n = ",
    format(as.integer(counts), big.mark = ",", trim = TRUE), ")"
  ),
  names(counts)
)

# Use the same smoothing bandwidth for every variant type
bandwidth <- bw.nrd0(dat$vaf)

p <- ggplot(dat, aes(x = vtype, y = vaf)) +
  geom_violin(
    bw = bandwidth,
    bounds = c(0, 1),
    trim = TRUE,
    scale = "width",
    fill = "#028c8c",
    colour = "black",
    linewidth = 0.35
  ) +
  geom_boxplot(
    width = 0.13,
    coef = 1.5,
    outlier.shape = NA,
    fill = "white",
    colour = "black",
    linewidth = 0.35
  ) +
  scale_x_discrete(labels = group_labels) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "DAM variant type", y = "Variant allele frequency") +
  theme_classic(base_size = 10, base_family = "Helvetica") +
  theme(
    axis.text = element_text(colour = "black"),
    plot.margin = margin(8, 12, 8, 8)
  )

pdf(
  file.path(figures_dir, "DAM_VAF_violin.pdf"),
  width = 5, height = 4,
  family = "Helvetica",
  useDingbats = FALSE,
  bg = "white"
)
print(p)
dev.off()
###########


LOHvariations<-
  rbind(c(sum(red_all_tested_variant_instances$gLOH[red_is_a_dam & red_all_tested_variant_instances$vtype=='frameshift'],na.rm=TRUE)/
            sum(!is.na(red_all_tested_variant_instances$gLOH[red_is_a_dam & red_all_tested_variant_instances$vtype=='frameshift'])),
          sum(red_all_tested_variant_instances$gLOH[!red_is_a_dam & red_all_tested_variant_instances$vtype=='frameshift'],na.rm=TRUE)/
            sum(!is.na(red_all_tested_variant_instances$gLOH[!red_is_a_dam & red_all_tested_variant_instances$vtype=='frameshift']))),
        c(sum(red_all_tested_variant_instances$gLOH[red_is_a_dam & red_all_tested_variant_instances$vtype!='frameshift'],na.rm=TRUE)/
            sum(!is.na(red_all_tested_variant_instances$gLOH[red_is_a_dam & red_all_tested_variant_instances$vtype!='frameshift'])),
          sum(red_all_tested_variant_instances$gLOH[!red_is_a_dam & red_all_tested_variant_instances$vtype!='frameshift'],na.rm=TRUE)/
            sum(!is.na(red_all_tested_variant_instances$gLOH[!red_is_a_dam & red_all_tested_variant_instances$vtype!='frameshift']))))


model<-glm(
  red_is_a_dam ~ red_all_tested_variant_instances$vtype + red_all_tested_variant_instances$gLOH + red_all_tested_variant_instances$vtype:red_all_tested_variant_instances$gLOH,
  family=binomial
)


barplot(t(LOHvariations[,2:1]),beside=TRUE,col=c('lightgray','black'))
dev.off()

summary(model)


d <- data.frame(
  DAM = red_is_a_dam,
  vtype = red_all_tested_variant_instances$vtype,
  LOH = red_all_tested_variant_instances$gLOH
)

d <- d[complete.cases(d), ]

# Compare models with and without the interaction
model0 <- glm(DAM ~ vtype + LOH,
              family = binomial, data = d)

model1 <- glm(DAM ~ vtype * LOH,
              family = binomial, data = d)

anova(model0, model1, test = "Chisq")

