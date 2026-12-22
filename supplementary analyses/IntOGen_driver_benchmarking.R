# Set working directory to root folder 

library(VennDiagram)
library(ggplot2)
library(ggVennDiagram)

my.hypTest<-function(x,k,n,N){
  
  PVALS<-phyper(x-1,n,N-n,k,lower.tail=FALSE)
  
  return(PVALS)
}

####setting paths
pathdata <- "data"
results_dir <- 'results/'
figures_dir <- file.path(results_dir, "_figures_source")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

inTOgen_drivers<-read.table(paste(pathdata,"/raw/2024-06-18_IntOGen-Drivers/Compendium_Cancer_Genes.tsv", sep=""), sep='\t',stringsAsFactors = FALSE,header=TRUE)

ug<-sort(unique(inTOgen_drivers$SYMBOL))

roles<-do.call('rbind',lapply(ug,function(x){
  ids<-which(inTOgen_drivers$SYMBOL==x)
  inTOgen_Role_Perc<-c(0,0,0)
  names(inTOgen_Role_Perc)<-c('Act','LoF','ambiguous')
  rolSums<-summary(as.factor(inTOgen_drivers$ROLE[ids]))
  inTOgen_Role_Perc[names(rolSums)]<-round(100*rolSums/sum(rolSums),2)
  return(inTOgen_Role_Perc)
}))

rownames(roles)<-ug
putRole<-rep(NA,length(ug))
for (i in 1:nrow(roles)){
  putRole[i]<-colnames(roles)[order(roles[i,],decreasing=TRUE)[1]]  
}
names(putRole)<-ug


oncogenes<-names(which(roles[,'Act']==100))
tsg<-names(which(roles[,'LoF']==100))
ambig<-setdiff(rownames(roles),c(oncogenes,tsg))

inTOgen_drivers<-unique(sort(inTOgen_drivers$SYMBOL))

load(file=paste(results_dir,'_totalTestedVariants.RData',sep=''))
load(file=paste(results_dir,'_allDAM_bearing_genes.RData',sep=''))

load(paste(pathdata,'/Robj/ADaM.RData', sep=""))
load(paste(pathdata,'/Robj/FiPer_outputs.RData', sep=""))

scaled_depFC<-read.csv(paste(pathdata,'/raw/CRISPRGeneEffect.csv', sep=""), row.names = 1)
colnames(scaled_depFC)<-gsub("\\..*","",colnames(scaled_depFC))

scaled_depFC<-t(scaled_depFC)

allTestedGenes<-unique(totalTestedVariants$gene_symbol)

#### drivers not tested because no variants are observed
notTestedDrivers_novariants<-setdiff(setdiff(inTOgen_drivers,allTestedGenes),allDAM_bearing_genes$allDAM_bearing_genes)

#### drivers not tested because no dependency data was available
notTestedDrivers_no_dependency_data<-setdiff(unique(setdiff(inTOgen_drivers,rownames(scaled_depFC))),allDAM_bearing_genes$allDAM_bearing_genes)

#### drivers not tested because their dependency is never < -0.5
notTestedDrivers_no_essential<-
  setdiff(names(which(rowSums(scaled_depFC[intersect(rownames(scaled_depFC),inTOgen_drivers),]< -0.5)==0)),allDAM_bearing_genes$allDAM_bearing_genes)

#### drivers not tested because common essential
notTestedDrivers_common_essential<-setdiff(unique(intersect(inTOgen_drivers,c(ADaM,Perc_AUC))),allDAM_bearing_genes$allDAM_bearing_genes)

notTestedDrivers<-
  unique(c(notTestedDrivers_novariants,
                  notTestedDrivers_no_dependency_data,
                  notTestedDrivers_no_essential,
                  notTestedDrivers_common_essential))

driver_sets <- list(
  "No variants" = notTestedDrivers_novariants,
  "No dependency data" = notTestedDrivers_no_dependency_data,
  "Never essential" = notTestedDrivers_no_essential,
  "Common essential" = notTestedDrivers_common_essential
)

# Extended Data Fig. 4c
p4c <- ggVennDiagram(driver_sets, label_alpha = 0, label = "count") +
  scale_fill_gradient(low = "white", high = "steelblue") +
  ggtitle(paste(length(notTestedDrivers), "non-testable IntOGen drivers")) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))

ggsave(filename = file.path(figures_dir, "IntOGen_non_testable_drivers.pdf"),
  plot = p4c, width = 7, height = 6)


N<-length(allTestedGenes)
n<-length(inTOgen_drivers)
k<-length(unique(allDAM_bearing_genes$allDAM_bearing_genes))
x<-length(intersect(inTOgen_drivers,allDAM_bearing_genes$allDAM_bearing_genes))

#### results previously in the paper:
print(paste('of the',k,'DAM bearing genes,',x,'have been previously reported as cancer drivers (inTOgen) (',100*x/k,'%)'))
print('hypergeometric test p-value:')
my.hypTest(x,k,n,N)

# Extended Data Fig. 4b
pdf(file.path(figures_dir, "DAMbgs_overlap_all_IntOGen_drivers.pdf"), width = 4.5, height = 5)

par(mar = c(0, 0, 0, 0))

plot.new()
plot.window(xlim = c(0, 5), ylim = c(0, 5), asp = 1)

# Draw overlapping circles
symbols(x = 1.4, y = 2.5, circles = 0.9, inches = FALSE, bg = adjustcolor("#5969AD", alpha.f = 0.65), fg = NA, add = TRUE)
symbols(x = 2.9, y = 2.6, circles = 1.55, inches = FALSE, bg = adjustcolor("#FFB74D", alpha.f = 0.65), fg = NA, add = TRUE)

# Counts inside the circles
text(0.9, 2.5, n - x, cex = 1.1)
text(1.85, 2.5, paste0(x, "\n(", round(100 * x / k, 1), "%)"), cex = 1.1)
text(3.2, 2.5, paste0(format(k - x, big.mark = ","), "\nunreported\nDAMbgs"), cex = 1.1)

# External labels
text(2.2, 4.85, paste(format(k, big.mark = ","), "DAMbgs"), font = 2, cex = 1.1)
text(0.95, 4.2, paste0("known\nDAMbgs\n(p = ", format(my.hypTest(x, k, n, N), scientific = TRUE, digits = 2), ")"), cex = 1)

segments(1.4, 3.8, 1.65, 3.3)

text(1.3, 0.75, paste0(n, "\nIntOGen\ncancer\ndriver\ngenes"), font = 2, cex = 1.1)

dev.off()


print(paste('of the',n,'known drivers',length(notTestedDrivers),'cannot be tested'))

N<-length(allTestedGenes)
n<-length(setdiff(inTOgen_drivers,notTestedDrivers))
k<-length(unique(allDAM_bearing_genes$allDAM_bearing_genes))
x<-length(intersect(inTOgen_drivers,allDAM_bearing_genes$allDAM_bearing_genes))

#### results to be included in the revised figure:
print(paste('of the',k,'DAM bearing genes,',x,'have been previously reported as cancer drivers (inTOgen) (',100*x/k,'%)'))
print('hypergeometric test p-value (considering only testable drivers):')
my.hypTest(x,k,n,N)

print(paste('the driver that have been tested but not found as DAM bearing genes are,',
            length(setdiff(setdiff(inTOgen_drivers,notTestedDrivers),allDAM_bearing_genes$allDAM_bearing_genes))))

notCoveredTestedDriveres<-setdiff(setdiff(inTOgen_drivers,notTestedDrivers),allDAM_bearing_genes$allDAM_bearing_genes)

vals<-unlist(lapply(list(intersect(oncogenes,notCoveredTestedDriveres),intersect(ambig,notCoveredTestedDriveres),intersect(tsg,notCoveredTestedDriveres)),'length'))

# Extended Data Fig. 4d
pdf(file.path(figures_dir, "IntOGen_undetected_tested_drivers_roles.pdf"), width = 5, height = 5)

par(mar = c(1, 1, 3, 1))

pie(vals, labels = c(paste0("oncogenes\n", vals[1]), paste0("ambiguous\nrole\n", vals[2]), paste0("tumour\nsuppressors\n", vals[3])),
  col = c("#FF0000", "#D1A8F0", "#0047DB"), border = NA, clockwise = FALSE, init.angle = 0,
  radius = 0.75, cex = 1.1, main = paste0(length(notCoveredTestedDriveres)," tested IntOGen drivers\n", "not detected as DAMbgs by role"))

dev.off()

length(intersect(oncogenes,notCoveredTestedDriveres))/length(intersect(oncogenes,setdiff(inTOgen_drivers,notTestedDrivers)))



