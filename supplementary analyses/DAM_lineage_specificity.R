# Set working directory to root folder 

results_dir <- 'results/'

load(file=paste(results_dir,'_allDAMs.RData',sep=''))
load(file=paste(results_dir,'_allHits.RData',sep=''))
load(file=paste(results_dir,'_totalTestedVariants.RData',sep=''))

DAMsig<-paste(allDAMs$GENE,allDAMs$var)

DAMmultiplicity<-summary(as.factor(DAMsig),maxsum = 10000)

singleCT_DAMs<-names(which(DAMmultiplicity==1))

print(paste('n. of DAMs detected in one cancer type only:',length(which(DAMmultiplicity<2))))

testedDAMmultiplicity<-summary(as.factor(totalTestedVariants$x),maxsum = 1000000)

n.of_ctype_tested<-summary(as.factor(testedDAMmultiplicity[singleCT_DAMs]))

print(paste('of these',n.of_ctype_tested['1'],'have been tested in one cancer type only (',
            round(100*n.of_ctype_tested['1']/length(singleCT_DAMs)),'%)'))


fns<-dir(results_dir)
fns<-grep('_results.RData',fns,value = TRUE)
fns<-setdiff(fns,'_CIVIC_results.RData')
allResults<-do.call('rbind',lapply(fns,function(x){
  load(paste(results_dir,x,sep=''))
  return(RESTOT)
}))

singleCT_DAMs_multiple_tested<-names(which(testedDAMmultiplicity[singleCT_DAMs]>1))
length(singleCT_DAMs_multiple_tested)

