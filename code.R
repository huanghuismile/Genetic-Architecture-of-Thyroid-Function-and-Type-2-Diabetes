###################genetic correlation######################################
list <- c("ukb-b-20289", "ukb-b-19732","prot-c-2706_69_2","prot-a-2974","prot-a-530","prot-a-2432","prot-a-3102",
          "ebi-a-GCST006867","ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
# ukb-b-20289	Non-cancer illness code, self-reported: hyperthyroidism/thyrotoxicosis
# ukb-b-19732	Non-cancer illness code, self-reported: hypothyroidism/myxoedema
# prot-c-2706_69_2	Thyroxine-Binding Globulin
# prot-a-2974	thyroid hormone receptor alpha
# prot-a-530	thyroid-stimulating hormone
# prot-a-2432	parathyroid horm-related protein
# prot-a-3102	Thyrotropin-releasing hormone

# ebi-a-GCST006867 T2D
# Adiponectin	ieu-a-1
# BMI	ebi-a-GCST006368
# Fasting blood glucose	ebi-a-GCST005186
# Fasting insulin	ieu-b-116
# HbA1c	ieu-b-4841
# Proinsulin levels	ebi-a-GCST001212	
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_lnFT3_FT4_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_lnTT3_FT4_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_invnormTSH_overall_150611_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_invnormFT4_overall_150611_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_decTSH_overall_150602_invvar1.txt-QCfiltered_GC.txt.gz
axel -n 20 -o /data/huanghui/mr/reproductive/ https://transfer.sysepi.medizin.uni-greifswald.de/gwasresults/formatted_incTSH_overall_150602_invvar1.txt-QCfiltered_GC.txt.gz

list <- list.files("/data/huanghui/mr/reproductive",pattern = ".txt.gz")[c(1,3,5,6,8,10,11)]
for(i in 1:length(list))try({
  library(data.table)
  library(R.utils)
  bim_vcf <- read.table(gzfile(list[i]), header = T,sep=" ",fill = T)
  bim_vcf$Allele1 <- toupper(bim_vcf$Allele1)
  bim_vcf$Allele2 <- toupper(bim_vcf$Allele2)
  a <- bim_vcf %>% 
    dplyr::rename(SNP=rsid,A1=Allele1,A2=Allele2,freq=Freq1,b=Effect,se=StdErr,p=P.value,n=N) %>% 
    dplyr::select(SNP,A1,A2,freq,b,se,p,n) %>% 
    dplyr::filter((SNP != "") & (!duplicated(SNP)) & (SNP != "."))
  library(rio)
  export(a,paste(substring(list[i], 1, nchar(list[i])-7),".txt",sep=""),format = "\t")   #输出为txt文件
})

result <- NULL
for (i in 1:length(list)) {
  a <- paste0("/home/glyyadmin/ldsc/munge_sumstats.py --sumstats /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),".txt --N 141549 --merge-alleles /data/huanghui/gwas_py/coloc_code/LDSC/eur_w_ld_chr/w_hm3.snplist --out /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7))
  result <- rbind(result,a)
  write.table(result,"/data/huanghui/mr/reproductive/linuxcode_munge.txt",sep=" ",row.names = F, quote = F)
}

cd /data/huanghui/mr/reproductive/
source activate ldsc
list <- c("formatted_decreasedTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",
          "formatted_increasedTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",
          "formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_lnFT3_FT4_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",   
          "ukb-b-20289.vcf.gz", "ukb-b-19732.vcf.gz","prot-c-2706_69_2.vcf.gz","prot-a-2974.vcf.gz","ieu-a-1.vcf.gz",
          "prot-a-530.vcf.gz","prot-a-2432.vcf.gz","prot-a-3102.vcf.gz","ebi-a-GCST006867.vcf.gz","ebi-a-GCST006368.vcf.gz",
          "ebi-a-GCST005186.vcf.gz","ieu-b-4841.vcf.gz","ebi-a-GCST001212.vcf.gz","ebi-a-GCST005179.vcf.gz", 
          "ebi-a-GCST005217.vcf.gz", "ebi-a-GCST005185.vcf.gz")
result <- NULL
for (i in 1:length(list)) {
  for (j in 1:length(list)) {
    linuxcode_munge <- paste0("/home/glyyadmin/ldsc/ldsc.py --rg /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),".sumstats.gz,/data/huanghui/mr/reproductive/",substring(list[j], 1, nchar(list[j])-7),".sumstats.gz --ref-ld-chr /data/huanghui/gwas_py/coloc_code/LDSC/eur_w_ld_chr/ --w-ld-chr /data/huanghui/gwas_py/coloc_code/LDSC/eur_w_ld_chr/ --out /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),"_",substring(list[j], 1, nchar(list[j])-7))
    result <- rbind(result,linuxcode_munge)
    write.table(result,"/data/huanghui/mr/reproductive/linuxcode_rg.txt",sep=" ",row.names = F, quote = F)
  }
}  

result <- NULL
for(i in 1:length(list))try({
  linuxcode <- paste0("axel -n 20 -o /data/huanghui/mr/reproductive/ https://gwas.mrcieu.ac.uk/files/",list[i],"/",list[i],".vcf.gz",sep="")
  result <- rbind(result,linuxcode)
  write.table(result,"/data/huanghui/mr/reproductive/download.txt",sep=" ",row.names = F, col.names = F, quote = F)
})  

setwd("/data/huanghui/mr/reproductive/")
library(gwasvcf)
library(VariantAnnotation)
library(gwasglue)
library(tidyverse)
library(Seurat)
library(sctransform)
library(Rfast)
library(magrittr)
library(dplyr)
list <- c("ukb-b-20289.vcf.gz", "ukb-b-19732.vcf.gz","prot-c-2706_69_2.vcf.gz","prot-a-2974.vcf.gz","ieu-a-1.vcf.gz",
          "prot-a-530.vcf.gz","prot-a-2432.vcf.gz","prot-a-3102.vcf.gz","ebi-a-GCST006867.vcf.gz","ebi-a-GCST006368.vcf.gz",
          "ebi-a-GCST005186.vcf.gz","ieu-b-4841.vcf.gz","ebi-a-GCST001212.vcf.gz","ebi-a-GCST005179.vcf.gz", 
          "ebi-a-GCST005217.vcf.gz", "ebi-a-GCST005185.vcf.gz")
for(i in 1:length(list))try({
  bim_vcf <- readVcf(paste("/home/glyyadmin/huanghui/LDSC/vcf_file/",list[i],sep=""))
  a <- gwasvcf_to_TwoSampleMR(vcf=bim_vcf,type="exposure")
  a <- a %>% 
    rename(A1=effect_allele.exposure,A2=other_allele.exposure,freq=eaf.exposure,b=beta.exposure,se=se.exposure,p=pval.exposure,n=samplesize.exposure) %>% 
    select(SNP,A1,A2,freq,b,se,p,n) %>% 
    filter((SNP != "") & (!duplicated(SNP)) & (SNP != "."))
  library(rio)
  export(a,paste(substring(list[i], 1, nchar(list[i])-7),".txt",sep=""),format = "\t")   #输出为txt文件
})

list <- c("prot-c-2706_69_2.vcf.gz","ieu-b-4841.vcf.gz")
get_eaf_from_1000G<-function(dat,path,type="exposure"){
  
  corrected_eaf_expo<-function(data_MAF){
    effect=data_MAF$effect_allele.exposure
    other=data_MAF$other_allele.exposure
    A1=data_MAF$A1
    A2=data_MAF$A2
    MAF_num=data_MAF$MAF
    EAF_num=1-MAF_num
    
    harna<-is.na(data_MAF$A1)
    harna<-data_MAF$SNP[which(harna==T)]
    
    cor1<-which(data_MAF$effect_allele.exposure !=data_MAF$A1)
    
    
    data_MAF$eaf.exposure=data_MAF$MAF
    data_MAF$type="raw"
    data_MAF$eaf.exposure[cor1]=EAF_num[cor1]
    data_MAF$type[cor1]="corrected"
    cor2<-which(data_MAF$other_allele.exposure ==data_MAF$A1)
    cor21<-setdiff(cor2,cor1)
    cor12<-setdiff(cor1,cor2)
    error<-c(cor12,cor21)
    data_MAF$eaf.exposure[error]=NA
    data_MAF$type[error]="error"
    
    data_MAF<-list(data_MAF=data_MAF,cor1=cor1,harna=harna,error=error)
    
    return(data_MAF)
    
  }
  
  corrected_eaf_out<-function(data_MAF){
    effect=data_MAF$effect_allele.outcome
    other=data_MAF$other_allele.outcome
    A1=data_MAF$A1
    A2=data_MAF$A2
    MAF_num=data_MAF$MAF
    EAF_num=1-MAF_num
    
    harna<-is.na(data_MAF$A1)
    harna<-data_MAF$SNP[which(harna==T)]
    
    cor1<-which(data_MAF$effect_allele.outcome !=data_MAF$A1)
    
    
    data_MAF$eaf.outcome=data_MAF$MAF
    data_MAF$type="raw"
    data_MAF$eaf.outcome[cor1]=EAF_num[cor1]
    data_MAF$type[cor1]="corrected"
    cor2<-which(data_MAF$other_allele.outcome ==data_MAF$A1)
    cor21<-setdiff(cor2,cor1)
    cor12<-setdiff(cor1,cor2)
    error<-c(cor12,cor21)
    data_MAF$eaf.outcome[error]=NA
    data_MAF$type[error]="error"
    
    data_MAF<-list(data_MAF=data_MAF,cor1=cor1,harna=harna,error=error)
    
    return(data_MAF)
    
  }
  
  if(type=="exposure" && (is.na(dat$eaf.exposure[1])==T || is.null(dat$eaf.exposure)==T)){
    r<-nrow(dat)
    
    setwd(path)
    MAF<-fread("fileFrequency.frq",header = T)
    
    dat<-merge(dat,MAF,by.x = "SNP",by.y = "SNP",all.x = T)
    
    dat<-corrected_eaf_expo(dat)
    
    cor1<-dat$cor1
    
    harna<-dat$harna
    
    error<-dat$error
    
    dat<-dat$data_MAF
    
    print(paste0("一共有",(r-length(harna)-length(error)),"个SNP成功匹配EAF,占比",(r-length(harna)-length(error))/r*100,"%"))
    
    print(paste0("一共有",length(cor1),"个SNP是major allele，EAF被计算为1-MAF,在成功匹配数目中占比",length(cor1)/(r-length(harna)-length(error))*100,"%"))
    
    print(paste0("一共有",length(harna),"个SNP在1000G中找不到，占比",length(harna)/r*100,"%"))
    
    print(paste0("一共有",length(error),"个SNP在输入数据与1000G中效应列与参照列，将剔除eaf，占比",length(error)/r*100,"%"))
    
    print("输出数据中的type列说明：")
    print("raw：EAF直接等于1000G里的MAF数值，因为效应列是minor allele")
    print('corrected：EAF等于1000G中1-MAF，因为效应列是major allele')
    print("error：输入数据与1000G里面提供的数据完全不一致，比如这个SNP输入的效应列是C，参照列是G，但是1000G提供的是A-T，这种情况下，EAF会被清空（NA），当成匹配失败")
    
    return(dat)
  }
  
  if(type=="outcome" && (is.na(dat$eaf.outcome[1])==T || is.null(dat$eaf.outcome)==T)){
    r<-nrow(dat)
    
    setwd(path)
    MAF<-fread("fileFrequency.frq",header = T)
    
    dat<-merge(dat,MAF,by.x = "SNP",by.y = "SNP",all.x = T)
    
    dat<-corrected_eaf_out(dat)
    
    cor1<-dat$cor1
    
    harna<-dat$harna
    
    error<-dat$error
    
    dat<-dat$data_MAF
    
    print(paste0("一共有",(r-length(harna)-length(error)),"个SNP成功匹配EAF,占比",(r-length(harna)-length(error))/r*100,"%"))
    
    print(paste0("一共有",length(cor1),"个SNP是major allele，EAF被计算为1-MAF,在成功匹配数目中占比",length(cor1)/(r-length(harna)-length(error))*100,"%"))
    
    print(paste0("一共有",length(harna),"个SNP在1000G找不到，占比",length(harna)/r*100,"%"))
    
    print(paste0("一共有",length(error),"个SNP在输入数据与1000G中效应列与参照列，将剔除eaf，占比",length(error)/r*100,"%"))
    
    print("输出数据中的type列说明：")
    print("raw：EAF直接等于1000G里的MAF数值，因为效应列是minor allele")
    print('corrected：EAF等于1000G中1-MAF，因为效应列是major allele')
    print("error：输入数据与1000G里面提供的数据完全不一致，比如这个SNP输入的效应列是C，参照列是G，但是1000G提供的是A-T，这种情况下，EAF会被清空（NA），当成匹配失败")
    
    return(dat)
  }
  else{return(dat)}
}
for(i in 1:length(list))try({
  setwd("/data/huanghui/mr/reproductive/")
  bim_vcf <- readVcf(paste(list[i],sep=""))
  a <- gwasvcf_to_TwoSampleMR(vcf=bim_vcf,type="exposure")
  b <- get_eaf_from_1000G(a,path="/data/huanghui/mr/eQTL/",type="exposure")
  a <- b[,c(-18,-19)] %>% 
    dplyr::rename(A1=effect_allele.exposure,A2=other_allele.exposure,freq=MAF,b=beta.exposure,se=se.exposure,p=pval.exposure,n=samplesize.exposure) %>% 
    dplyr::select(SNP,A1,A2,freq,b,se,p,n) %>% 
    dplyr::filter((SNP != "") & (!duplicated(SNP)) & (SNP != "."))
  library(rio)
  export(a,paste(substring(list[i], 1, nchar(list[i])-7),".txt",sep=""),format = "\t")   #输出为txt文件
})

result <- NULL
for (i in 1:length(list)) {
  samplesize=ifelse(list[i]=="prot-c-2706_69_2.vcf.gz",1000,ao[ao$id==substring(list[i], 1, nchar(list[i])-7),"sample_size"])
  a <- paste0("/home/glyyadmin/ldsc/munge_sumstats.py --sumstats /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),".txt --N ",samplesize," --merge-alleles /data/huanghui/gwas_py/coloc_code/LDSC/eur_w_ld_chr/w_hm3.snplist --out /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7))
  result <- rbind(result,a)
  write.table(result,"/data/huanghui/mr/reproductive/linuxcode_munge.txt",sep=" ",row.names = F, quote = F)
}

cd /data/huanghui/mr/reproductive/
source activate ldsc
list <- c("ukb-b-20289.vcf.gz", "ukb-b-19732.vcf.gz","prot-c-2706_69_2.vcf.gz","prot-a-2974.vcf.gz","ieu-a-1.vcf.gz",
          "prot-a-530.vcf.gz","prot-a-2432.vcf.gz","prot-a-3102.vcf.gz","ebi-a-GCST006867.vcf.gz","ebi-a-GCST006368.vcf.gz",
          "ebi-a-GCST005186.vcf.gz","ieu-b-4841.vcf.gz","ebi-a-GCST001212.vcf.gz","ebi-a-GCST005179.vcf.gz", 
          "ebi-a-GCST005217.vcf.gz", "ebi-a-GCST005185.vcf.gz")
result <- NULL
for (i in 1:length(list)) {
  for (j in 1:length(list)) {
    linuxcode_munge <- paste0("/home/glyyadmin/ldsc/ldsc.py --rg /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),".sumstats.gz,/data/huanghui/mr/reproductive/",substring(list[j], 1, nchar(list[j])-7),".sumstats.gz --ref-ld-chr /data/huanghui/gwas_py/coloc_code/LDSC/eur_w_ld_chr/ --w-ld-chr /data/huanghui/gwas_py/coloc_code/LDSC/eur_w_ld_chr/ --out /data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),"_",substring(list[j], 1, nchar(list[j])-7))
    result <- rbind(result,linuxcode_munge)
    write.table(result,"/data/huanghui/mr/reproductive/linuxcode_rg.txt",sep=" ",row.names = F, quote = F)
  }
}  

result <- NULL
for (i in 1:length(list)) try({
  for (j in 1:length(list)) try({
    x<-read_log(paste0("/data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),"_",substring(list[j], 1, nchar(list[j])-7),".log"),skip = 60,trim_ws = TRUE)
    colnames(x) <- x[1,]
    x <- x[2,]
    x$p1 <- ifelse(substring(list[i], 1, nchar(list[i])-7) %in% ao$id,ao[ao$id==substring(list[i], 1, nchar(list[i])-7),"trait"],substring(list[i], 1, nchar(list[i])-7))
    x$p2 <- ifelse(substring(list[j], 1, nchar(list[j])-7) %in% ao$id,ao[ao$id==substring(list[j], 1, nchar(list[j])-7),"trait"],substring(list[j], 1, nchar(list[j])-7))
    result <- rbind(result,x)
    write.table(result,"/data/huanghui/mr/reproductive/ldsc_result.csv",sep=",",row.names = F, quote = F)
  })
}) 

################################################################################
# load data
library(corrplot)
#读取数据
ldsc = result
ldsc = as.data.frame(ldsc)
ldsc$p1 = ifelse(ldsc$p1=="formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC","FT3",ldsc$p1)
ldsc$p1 = ifelse(ldsc$p1=="formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC","FT4",ldsc$p1)
ldsc$p1 = ifelse(ldsc$p1=="formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC","TSH",ldsc$p1)
ldsc$p1 = ifelse(ldsc$p1=="formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC","TT3",ldsc$p1)
ldsc$p1 = ifelse(ldsc$p1=="Non-cancer illness code, self-reported: hyperthyroidism/thyrotoxicosis","Hyperthyroidism",ldsc$p1)
ldsc$p1 = ifelse(ldsc$p1=="Non-cancer illness code, self-reported: hypothyroidism/myxoedema","Hypothyroidism",ldsc$p1)
ldsc$p2 = ifelse(ldsc$p2=="formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC","FT3",ldsc$p2)
ldsc$p2 = ifelse(ldsc$p2=="formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC","FT4",ldsc$p2)
ldsc$p2 = ifelse(ldsc$p2=="formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC","TSH",ldsc$p2)
ldsc$p2 = ifelse(ldsc$p2=="formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC","TT3",ldsc$p2)
ldsc$p2 = ifelse(ldsc$p2=="Non-cancer illness code, self-reported: hyperthyroidism/thyrotoxicosis","Hyperthyroidism",ldsc$p2)
ldsc$p2 = ifelse(ldsc$p2=="Non-cancer illness code, self-reported: hypothyroidism/myxoedema","Hypothyroidism",ldsc$p2)

#提取需要画的表型
to_plot_col <- c("Hypothyroidism",
                 "Hyperthyroidism",
                 "TSH",
                 "FT3", 
                 "FT4",
                 "TT3",
                 "Type 2 diabetes",
                 "Homeostasis model assessment of insulin resistance",             
                 "Insulin levels adjusted for BMI",                                
                 "Fasting blood insulin",
                 "Proinsulin levels",                                                     
                 "Body mass index",                                                       
                 "Fasting blood glucose",                                                 
                 "Adiponectin",
                 "HbA1c")
#构建一个rg矩阵，和一个p值矩阵,并命名row和col
gcm_rg<-matrix(1, nrow = length(to_plot_col), ncol = length(to_plot_col))
gcm_p<-matrix(1, nrow = length(to_plot_col), ncol = length(to_plot_col))
rownames(gcm_rg) <- to_plot_col
colnames(gcm_rg) <- to_plot_col
rownames(gcm_p) <-to_plot_col
colnames(gcm_p) <- to_plot_col
ldsc$Trait1 <- ldsc$p1
ldsc$Trait2 <- ldsc$p2
#将数据填进矩阵
for (row in 1:nrow(ldsc)) {
  if(ldsc[row, "Trait1"]%in%to_plot_col && ldsc[row, "Trait2"]%in%to_plot_col){
    Trait1 <- ldsc[row, "Trait1"]
    Trait2  <- ldsc[row, "Trait2"]
    gcm_rg[Trait1,Trait2]<-ldsc[row, "rg"]
    gcm_p[Trait1,Trait2]<-p<-ldsc[row, "p"]
    gcm_rg[Trait2,Trait1]<-ldsc[row, "rg"]
    gcm_p[Trait2,Trait1]<-p<-ldsc[row, "p"]
  }
}

#使用corrplot绘图：（方法选择square）
#sig.level = 0.05/300 为显著水平（这里是多重检验调整的）
#gcm_rg为相关系数矩阵
#gcm_p为p值矩阵
#order="hclust" 为通过分层聚类对矩阵进行排序
#其他选项均为细节调整 可以参考 https://cran.r-project.org/web/packages/corrplot/vignettes/corrplot-intro.html 
library(corrplot)

gcm_p=apply(gcm_p,2,as.numeric)
gcm_rg=apply(gcm_rg,2,as.numeric)
rownames(gcm_rg) <- to_plot_col
colnames(gcm_rg) <- to_plot_col
rownames(gcm_p) <-to_plot_col
colnames(gcm_p) <- to_plot_col
# tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure1.tif", width=2000, height=2000, res=300)
# corrplot::corrplot(gcm_rg, p.mat=gcm_p, method="circle",sig.level = 0.05,is.corr=F,
#          pch="*",pch.cex=1.5,tl.offset=0.2,cl.offset = 1,tl.cex = 1,
#          tl.col="black",tl.srt=45,addgrid.col="grey90")
# corrplot(gcm_rg, p.mat=gcm_p, method="square",order="hclust",sig = "pch",sig.level = 0.05/300 ,pch="*",pch.cex=2,
#          tl.col="black",tl.srt=45,addgrid.col="grey90",is.corr=F)
# dev.off()
pdf("/data/huanghui/mr/reproductive/thyroid-T2D/figure1.pdf", width=10, height=10)
corrplot::corrplot(gcm_rg, method = "square", 
                   pch.col = "black",
                   p.mat = gcm_p, sig.level = 0.05, sig = "pch",is.corr=F,tl.cex = 0.8, tl.srt=45,
                   pch.cex = 1.5, full_col=T,pch="*",
                   na.label = "square", na.label.col = "grey30")
dev.off()
#################supergnova-plot###########################
conda activate py39
python3 /data/huanghui/gwas_py/coloc_code/SUPERGNOVA/supergnova.py /data/huanghui/mr/reproductive/ukb-b-4226.sumstats.gz /data/huanghui/mr/reproductive/ebi-a-GCST006867.sumstats.gz --N1 463010 --N2 655666 --bfile /data/huanghui/gwas_py/coloc_code/SUPERGNOVA/eur_chr@_SNPmaf5 --partition /data/huanghui/gwas_py/coloc_code/GNOVA/partition/eur_chr@.bed --out /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-4226_ebi-a-GCST006867.txt
python3 /data/huanghui/gwas_py/coloc_code/SUPERGNOVA/supergnova.py /data/huanghui/mr/reproductive/ukb-b-19732.sumstats.gz /data/huanghui/mr/reproductive/ebi-a-GCST006867.sumstats.gz --N1 462933 --N2 655666 --bfile /data/huanghui/gwas_py/coloc_code/SUPERGNOVA/eur_chr@_SNPmaf5 --partition /data/huanghui/gwas_py/coloc_code/GNOVA/partition/eur_chr@.bed --out /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_ebi-a-GCST006867.txt

result <- NULL
list <- c("ukb-b-19732","ebi-a-GCST006867")
for (i in 1:length(list)) try({
  for (j in 1:length(list)) try({
    x<-read.table(paste0("/data/huanghui/mr/reproductive/thyroid-T2D/",list[i],"_",list[j],".txt"),header=T)
    heritability1 <- x[,c("chr","start","end","h2_1","p","m")]
    colnames(heritability1) <- c("chr","start","end","local_h2g","p","num_snp")
    heritability2 <- x[,c("chr","start","end","h2_2","p","m")]
    colnames(heritability2) <- c("chr","start","end","local_h2g","p","num_snp")
    covariance <- x[,c("chr","start","end","rho","var","p","m")]
    colnames(covariance) <- c("chr","start","end","local_rhog","var","p","num_snp")
    write.table(heritability1,paste0("/data/huanghui/mr/reproductive/thyroid-T2D/heritability1_",list[i],"_",list[j],".txt"),sep=" ",row.names = F, quote = F)
    write.table(heritability2,paste0("/data/huanghui/mr/reproductive/thyroid-T2D/heritability2_",list[i],"_",list[j],".txt"),sep=" ",row.names = F, quote = F)
    write.table(covariance,paste0("/data/huanghui/mr/reproductive/thyroid-T2D/covariance_",list[i],"_",list[j],".txt"),sep=" ",row.names = F, quote = F)
    linuxcode_munge <- paste0("python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/misc/local_rhog_manhattan_new.py --local-rhog-est /data/huanghui/mr/reproductive/thyroid-T2D/covariance_",list[i],"_",list[j],".txt --local-hsqg-est /data/huanghui/mr/reproductive/thyroid-T2D/heritability1_",list[i],"_",list[j],".txt /data/huanghui/mr/reproductive/thyroid-T2D/heritability2_",list[i],"_",list[j],".txt --out /data/huanghui/mr/reproductive/thyroid-T2D/",list[i],"_",list[j],"_local_rhog.pdf --trait-names ",list[i]," ",list[j])
    result <- rbind(result,linuxcode_munge)
    write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/plot.txt",sep=" ",row.names = F, quote = F)
  })
}) 
library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_ebi-a-GCST006867.txt',header = T)
df1$fdr_p = p.adjust(df1$p,method = "fdr")
df1 = df1[df1$fdr_p<=0.05,]
write.table(df1,file = '/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_ebi-a-GCST006867_supergnova.txt',row.names = F,quote = F,sep = ',')

library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_ebi-a-GCST006867.txt',header = T)
df2 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/heritability1_ukb-b-19732_ebi-a-GCST006867.txt',header = T)
df3 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/heritability2_ukb-b-19732_ebi-a-GCST006867.txt',header = T)
library(dplyr)
df1 <- left_join(df1,df2,by=c("chr"="chr","start"="start","end"="end"))
df1 <- left_join(df1,df3,by=c("chr"="chr","start"="start","end"="end"))
df1$fdr_p = p.adjust(df1$p,method = "fdr")
df1$fdr_p1 = p.adjust(df1$p.x,method = "fdr")
df1$fdr_p2 = p.adjust(df1$p.y,method = "fdr")
df1$type <- "Null"
df1$type <- ifelse(df1$fdr_p<=0.05,"Both",df1$type)
df1$type <- ifelse(df1$fdr_p>0.05 & df1$fdr_p1<=0.05,"T1S",df1$type)
df1$type <- ifelse(df1$fdr_p>0.05 & df1$fdr_p2<=0.05,"T2S",df1$type)
############################################################################################
library(data.table)
df1 = fread('/data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls.bed',header = F)
colnames(df1) <- c("chr", "start", "stop")
write.table(df1,'/data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr.bed',row.names = F, col.names = T,sep=" ",quote = F)

library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_MTAG.txt',header = T)
colnames(df1) = c("SNP","CHR","BP","A1","A2","Freq","Z","P","N")
df1$CHR <- as.numeric(df1$CHR)
fwrite(df1,'/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt', row.names = F, quote = F, sep=" ")
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_MTAG.txt',header = T)
colnames(df1) = c("SNP","CHR","BP","A1","A2","Freq","Z","P","N")
df1$CHR <- as.numeric(df1$CHR)
fwrite(df1,'/data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt', row.names = F, quote = F, sep=" ")

python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py \
--local-hsqg /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt \
--chrom 1 \
--bfile /data/huanghui/gwas_py/coloc_code/GNOVA/bfiles/eur_chr1_SNPmaf5 \
--partition /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr.bed \
--out /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1

result <- NULL
for (i in 1:22) {
  a <- paste0("python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py --local-hsqg /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt --chrom ",i, " --bfile /data/huanghui/gwas_py/coloc_code/GNOVA/bfiles/eur_chr",i,"_SNPmaf5 --partition /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr.bed --out /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1",sep="")
  result <- rbind(result,a)
  write.table(result,"/data/huanghui/gwas_py/coloc_code/hess/linuxcode_munge.txt",sep=" ",row.names = F, quote = F)
}
result <- NULL
for (i in 1:22) {
  a <- paste0("python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py --local-hsqg /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt --chrom ",i, " --bfile /data/huanghui/gwas_py/coloc_code/GNOVA/bfiles/eur_chr",i,"_SNPmaf5 --partition /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr.bed --out /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1_out",sep="")
  result <- rbind(result,a)
  write.table(result,"/data/huanghui/gwas_py/coloc_code/hess/linuxcode_munge.txt",sep=" ",row.names = F, quote = F)
}
#bfile /data/huanghui/gwas_py/coloc_code/LDSC/1000g_phase3/chr1
# /data/huanghui/mr/hg19/1kg.v3/EUR/EUR
# /data/huanghui/gwas_py/coloc_code/GNOVA/bfiles/eur_chr1_SNPmaf5
# /data/huanghui/gwas_py/coloc_code/MAGMA/g1000_eur
#partition /data/huanghui/gwas_py/coloc_code/GNOVA/partition/eur_chr1.bed
# /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr.bed

library(data.table)
df <- NULL
for(i in 1:22)try({
  df1 = fread(paste0("/data/huanghui/gwas_py/coloc_code/hess/step1_file/step1_out_chr",i,".info.gz",sep=""))
  df <- rbind(df,df1)
})

bedfile = fread('/data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr.bed')
bedfile = bedfile[bedfile$start%in%df[df$V3==0,]$V1,]
bedfile = bedfile[bedfile$start%in%df[df$V3!=0,]$V1,]
write.table(bedfile,'/data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr_new.bed',row.names = F, col.names = T,sep=" ",quote = F)
python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py \
--local-hsqg /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt \
--chrom 19 \
--bfile /data/huanghui/gwas_py/coloc_code/GNOVA/bfiles/eur_chr19_SNPmaf5 \
--partition /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr_new.bed \
--out /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1_out


result <- NULL
for (i in 1:22) {
  a <- paste0("python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py --local-rhog /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt --chrom ",i, " --bfile /data/huanghui/gwas_py/coloc_code/GNOVA/bfiles/eur_chr",i,"_SNPmaf5 --partition /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls_chr_new.bed --out /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1",sep="")
  result <- rbind(result,a)
  write.table(result,"/data/huanghui/gwas_py/coloc_code/hess/linuxcode_munge.txt",sep=" ",row.names = F, quote = F)
}

python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py \
--prefix /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1_trait1 \
--out /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait1
python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py \
--prefix /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1_trait2 \
--out /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait2

python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/hess.py \
--prefix /data/huanghui/gwas_py/coloc_code/hess/step1_file/step1 \
--local-hsqg-est /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait1.txt /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait2.txt \
--num-shared 0 \
--pheno-cor 0.1283 \
--out /data/huanghui/gwas_py/coloc_code/hess/step3_file/step3

python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/misc/local_hsqg_manhattan.py \
--local-hsqg-est /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait1.txt \
--out /data/huanghui/mr/reproductive/thyroid-T2D/1_local_hsqg.pdf \
--trait-name Hypothyroidism
python2 /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/misc/local_hsqg_manhattan.py \
--local-hsqg-est /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait2.txt \
--out /data/huanghui/mr/reproductive/thyroid-T2D/2_local_hsqg.pdf \
--trait-name T2DM
python /data/huanghui/gwas_py/coloc_code/hess/hess-0.5.4-beta/hess-0.5.4-beta/misc/local_rhog_manhattan.py \
--local-rhog-est /data/huanghui/gwas_py/coloc_code/hess/step3_file/step3.txt \
--local-hsqg-est /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait1.txt /data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait2.txt \
--out /data/huanghui/mr/reproductive/thyroid-T2D/trait1_trait2_local_rhog.pdf \
--trait-names Hypothyroidism T2DM

step2_1 <- fread("/data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait1.txt",sep = " ")
step2_2 <- fread("/data/huanghui/gwas_py/coloc_code/hess/step2_file/step2_trait2.txt",sep = " ")
step3 <- fread("/data/huanghui/gwas_py/coloc_code/hess/step3_file/step3.txt")

#MTAG
library(data.table)
library(tidyfst)
hg19 <- fread("/data/huanghui/mr/hg19/hg19.txt",sep = " ")
head(hg19)
result <- NULL
for (i in 1:length(list)) try({
  x<-fread(paste0("/data/huanghui/mr/reproductive/",list[i],".txt"),header=T)
  x$z <- x$b/x$se
  x <- x %>% inner_join_dt(hg19, by = c("SNP"="V5"))
  x$chr <- tstrsplit(x$V2,'chr')[[2]]
  x$chr <- tstrsplit(x$chr,'_')[[1]]
  x <- x[,c("SNP","chr","V4","A1","A2","freq","z","p","n")]
  colnames(x) <- c("snpid","chr","bpos","a1","a2","freq","z","pval","n")
  fwrite(x,paste0("/data/huanghui/mr/reproductive/thyroid-T2D/",list[i],"_MTAG.txt"),sep=" ",row.names = F, quote = F)
}) 

python3 /data/huanghui/gwas_py/coloc_code/MTAG/mtag-master/mtag.py --sumstats /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_MTAG.txt,/data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_MTAG.txt --out /data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS --n_min 0.0 --stream_stdout

#GWAS-PW
#step 1:
library(data.table)
library(dplyr)
AD = fread('/data/huanghui/mr/reproductive/ukb-b-19732.txt',header = T)
AD$z <- AD$b/AD$se
AD <- AD %>% inner_join_dt(hg19, by = c("SNP"="V5"))
AD <- AD[-grep("_",AD$V2),]
AD = dplyr::select(AD,c('SNP','V2','V4','z','se'))
AD <- AD[!duplicated(AD$SNP),]
life = fread('/data/huanghui/mr/reproductive/ebi-a-GCST006867.txt',header = T)
life$z <- life$b/life$se
life <- life %>% inner_join_dt(hg19, by = c("SNP"="V5"))
life <- life[-grep("_",life$V2),]
life = dplyr::select(life,c('SNP','V2','V4','z','se'))
life <- life[!duplicated(life$SNP),]
AD_life = merge(AD,life,by='SNP',all = T)
AD_life = na.omit(AD_life)
AD_life = dplyr::select(AD_life,c('SNP','V2.x','V4.x','z.x','se.x','z.y','se.y'))
colnames(AD_life) = c('SNPID','CHR','POS','Z_AD','V_AD','Z_life','V_life')
AD_life<-AD_life[order(as.numeric(as.factor(AD_life$CHR)),as.numeric(AD_life$POS)),]
AD_life <- AD_life[!duplicated(AD_life$SNPID) & !duplicated(AD_life$POS),]
AD_life[AD_life$SNPID=="rs7534432","POS"] <- 3535556
AD_life <- AD_life[AD_life$POS!=19000422 & AD_life$POS!=62965185 & AD_life$POS!=19001326 & AD_life$POS!=20000638 & 
                   AD_life$POS!=20001075 & AD_life$POS!=20001079 & AD_life$POS!=20001087 & AD_life$POS!=20001090 & 
                   AD_life$POS!=19000217 & AD_life$POS!=19000218 & AD_life$POS!=19000368 & AD_life$POS!=19000498 &
                   AD_life$POS!=19000516 & AD_life$POS!=19000724 & AD_life$POS!=19001170 & AD_life$POS!=20000464 &
                   AD_life$POS!=20000248 & AD_life$POS!=20000385 & AD_life$POS!=20001056 & AD_life$CHR!="chrX" & 
                   AD_life$CHR!="chrY",]
fwrite(AD_life,file = '/data/huanghui/mr/reproductive/thyroid-T2D/PREG_DM_GEST_DIABETES_GWAS_PW.input',sep = '\t',row.names = F,quote=F)

#step 2:
# cd /home/glyyadmin/huanghui/GWAS-PW
# tar -xvf gwas-pw-0.21.tar.gz
# cd /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21
/data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/src/gwas-pw -i /data/huanghui/mr/reproductive/thyroid-T2D/PREG_DM_GEST_DIABETES_GWAS_PW.input -bed /data/huanghui/gwas_py/coloc_code/GWAS-PW/gwas-pw-0.21/example_data/all_fourier_ls.bed -phenos AD life -o PREG_DM_GEST_DIABETES_GWAS_PW

#CPASSOC
library(data.table)
library(dplyr)
library(tidyfst)
df1 = fread('/data/huanghui/mr/reproductive/ukb-b-19732.txt',header = T)
df2 = fread('/data/huanghui/mr/reproductive/ebi-a-GCST006867.txt',header = T)
DF = df1 %>% inner_join_dt(df2, by = c("SNP"="SNP"))
X = dplyr::select(DF,c('SNP','p.x','p.y'))
colnames(X) = c('SNP','P.LBD','P.AIS')
X_1 = na.omit(X)
# fwrite(X_1,file = '/home/glyyadmin/huanghui/CPASSOC/LBD_AIS.txt',sep = '\t',quote = F,row.names = F)
# 
# #CPASSOC分析
# X = fread('/home/glyyadmin/huanghui/CPASSOC/LBD_AIS.txt',header = T,sep = '\t',check.names = F)
X <- as.data.frame(X_1)
X <- X %>% distinct(SNP,.keep_all = TRUE)#去重
rownames(X) = X[,1]#第一列改为列名
X = X[,-1]#去除第一列
library(corrr)
CorrMatrix = cor(X)#计算CorrMatrix
SampleSize = c(123579,483078)#输入样本量
library("MASS")
library("Matrix")
require("compiler")
enableJIT(4)
#SHom: is more powerful when heterogeneity is not present.
#SHet:  is more powerful when heterogeneity is present.
Non_Trucated_TestScore <- function(X, SampleSize, CorrMatrix) 
{
  Wi = matrix(SampleSize, nrow = 1);
  sumW = sqrt(sum(Wi^2));
  W = Wi / sumW;
  Sigma = ginv(CorrMatrix);
  XX = apply(X, 1, function(x) {
    x1 <- matrix(x, ncol = length(x), nrow = 1); 
    T = W %*% Sigma %*% t(x1);
    T = (T*T) / (W %*% Sigma %*% t(W));
    return(T[1,1]);
  }        
  );        
  return(XX);
}
SHom <- cmpfun(Non_Trucated_TestScore);#SHom函数
Trucated_TestScore <- function(X, SampleSize, CorrMatrix, correct = 1, startCutoff = 0, endCutoff = 1, CutoffStep = 0.05, isAllpossible = T) 
{
  N = dim(X)[2];
  
  Wi = matrix(SampleSize, nrow = 1);
  sumW = sqrt(sum(Wi^2));
  W = Wi / sumW;    
  
  XX = apply(X, 1, function(x) {
    TTT = -1;
    
    if (isAllpossible == T ) {
      cutoff = sort(unique(abs(x)));      ## it will filter out any of them. 
    } else {
      cutoff = seq(startCutoff, endCutoff, CutoffStep);        
    }
    
    
    for (threshold in cutoff) {
      x1 = x;
      index = which(abs(x1) < threshold);
      
      if (length(index) == N) break;
      
      A = CorrMatrix;
      
      W1 = W;    
      if (length(index) !=0 ) {   
        x1 = x1[-index];                        
        A  = A[-index, -index];   ## update the matrix
        W1 = W[-index]; 
      }
      
      if (correct == 1)
      {
        index = which(x1 < 0);
        if (length(index) != 0) {
          W1[index] = -W1[index];    ## update the sign
        }
      }
      
      A = ginv(A);
      x1 = matrix(x1, nrow = 1); 
      W1 = matrix(W1, nrow = 1);
      T = W1 %*% A %*% t(x1);
      T = (T*T) / (W1 %*% A %*% t(W1));
      
      if (TTT < T[1,1]) TTT = T[1,1];    
    }
    return(TTT);
  }        
  );        
  return(XX);
}
SHet <- cmpfun(Trucated_TestScore);#SHet函数
EstimateGamma <- function (N = 1E6, SampleSize, CorrMatrix, correct = 1, startCutoff = 0, endCutoff = 1, CutoffStep = 0.05, isAllpossible = T) {
  
  Wi = matrix(SampleSize, nrow = 1);   
  sumW = sqrt(sum(Wi^2));
  W = Wi / sumW;
  
  Permutation = mvrnorm(n = N, mu = c(rep(0, length(SampleSize))), Sigma = CorrMatrix, tol = 1e-8, empirical = F);
  
  Stat =  Trucated_TestScore(X = Permutation, SampleSize = SampleSize, CorrMatrix = CorrMatrix, 
                             correct = correct, startCutoff = startCutoff, endCutoff = endCutoff, 
                             CutoffStep = CutoffStep, isAllpossible = isAllpossible);
  a = min(Stat)*3/4
  ex3 = mean(Stat*Stat*Stat)
  V =    var(Stat);
  
  for (i in 1:100){
    E = mean(Stat)-a;
    k = E^2/V
    theta = V/E
    a = (-3*k*(k+1)*theta**2+sqrt(9*k**2*(k+1)**2*theta**4-12*k*theta*(k*(k+1)*(k+2)*theta**3-ex3)))/6/k/theta
  }
  
  para = c(k,theta,a);
  return(para);
}      
EmpDist <- function (N = 1E6, SampleSize, CorrMatrix, correct = 1, startCutoff = 0, endCutoff = 1, CutoffStep = 0.05, isAllpossible = T) {
  
  Wi = matrix(SampleSize, nrow = 1);   
  sumW = sqrt(sum(Wi^2));
  W = Wi / sumW;
  
  Permutation = mvrnorm(n = N, mu = c(rep(0, length(SampleSize))), Sigma = CorrMatrix, tol = 1e-8, empirical = F);
  
  Stat =  Trucated_TestScore(X = Permutation, SampleSize = SampleSize, CorrMatrix = CorrMatrix, correct = correct, startCutoff = startCutoff, endCutoff = endCutoff, CutoffStep = CutoffStep, isAllpossible = isAllpossible);
  
  
  return(Stat);
}  

#SHet计算
# x =  SHet(X = X, SampleSize = SampleSize, CorrMatrix = CorrMatrix, correct = 1,  isAllpossible = F)#isAllpossible=T时，运行的时间较久。
# SHet=as.matrix(x)
# write.table(SHet,file = '/home/glyyadmin/huanghui/CPASSOC/SHet_PREG_DM_artery_disease.txt',row.names = T,quote = F,sep = '\t')

#SHom计算
shom = SHom(X=X,SampleSize = SampleSize,CorrMatrix = CorrMatrix)
SHom = as.matrix(shom)
SHom = as.data.frame(SHom)
SHom$SNP <- row.names(SHom)
fwrite(SHom,file = '/data/huanghui/mr/reproductive/thyroid-T2D/SHom_PREG_DM_artery_disease.txt',row.names = F,quote = F,sep = '\t')

#MTAG-CPASSOC-GWAS-PW
library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_1.txt',header = T)
df2 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_2.txt',header = T)
df2 <- df2[,c(1,6:12)]
library(tidyfst)
df <- df1 %>% inner_join_dt(df2, by = c("SNP"="SNP"))
df3 = read.table('/data/huanghui/mr/reproductive/thyroid-T2D/SHom_PREG_DM_artery_disease.txt',header = T)
df <- df %>% inner_join_dt(df3, by = c("SNP"="SNP"))
colnames(df) <- c("SNP","CHR","BP","A1","A2","Z.trait1","N.trait1","FRQ.trait1","mtag_beta.trait1","mtag_se.trait1",
                  "mtag_z.trait1","mtag_pval.trait1","Z.trait2","N.trait2","FRQ.trait2","mtag_beta.trait2","mtag_se.trait2",
                  "mtag_z.trait2","mtag_pval.trait2","P.CPASSOC")
df$trait1 <- "PREG_DM"
df$trait2 <- "artery_disease"
df4 <- df[df$mtag_pval.trait1<=5e-8 & df$mtag_pval.trait2<=5e-8 & df$P.CPASSOC<=5e-8,]
library(data.table)
library(R.utils)
flie<-fread(file="/data/huanghui/mr/reproductive/thyroid-T2D/PREG_DM_GEST_DIABETES_GWAS_PW.bfs.gz",header=T)
df5 <- df4 %>% inner_join_dt(flie, by = c("SNP"="id"))
df5 <- df5[df5$PPA_3>=0.05,]
write.table(df5,file = '/data/huanghui/mr/reproductive/thyroid-T2D/PREG_DM_GEST_DIABETES_combine.csv',row.names = F,quote = F,sep = ',')

library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_1.txt',header = T)
df2 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_2.txt',header = T)
df2 <- df2[,c(1,6:12)]
library(tidyfst)
df <- df1 %>% inner_join_dt(df2, by = c("SNP"="SNP"))
df3 = read.table('/data/huanghui/mr/reproductive/thyroid-T2D/SHom_PREG_DM_artery_disease.txt',header = T)
df <- df %>% inner_join_dt(df3, by = c("SNP"="SNP"))
colnames(df) <- c("SNP","CHR","BP","A1","A2","Z.trait1","N.trait1","FRQ.trait1","mtag_beta.trait1","mtag_se.trait1",
                  "mtag_z.trait1","mtag_pval.trait1","Z.trait2","N.trait2","FRQ.trait2","mtag_beta.trait2","mtag_se.trait2",
                  "mtag_z.trait2","mtag_pval.trait2","P.CPASSOC")
df$trait1 <- "Hypothyroidism"
df$trait2 <- "Type 2 diabetes"
library(tidyverse)
gathered <- df %>% pivot_longer(c(mtag_pval.trait1, mtag_pval.trait2),names_to = "Trait",values_to = "mtag_pval")
gathered$Trait <- ifelse(gathered$Trait=="mtag_pval.trait1","Hypothyroidism","Type 2 diabetes")
gathered$mtag_pval <- -log10(gathered$mtag_pval)
gathered$P.CPASSOC <- -log10(gathered$P.CPASSOC)
gathered <- gathered[gathered$mtag_pval>=-log10(5e-8) & gathered$P.CPASSOC>=-log10(5e-8),]
library(ggplot2)
library(ggthemes)
# pdf("/data/huanghui/mr/reproductive/thyroid-T2D/figure2.pdf", width=10, height=10)
tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure2.tif", width=1000, height=1000)
ggplot(gathered,aes(x=mtag_pval,y=P.CPASSOC,color=Trait,shape=Trait))+
  geom_point(size=2.5)+
  geom_smooth(method=lm,se=TRUE,fill="grey")+
  scale_color_brewer(palette="Set1")+
  scale_x_continuous(breaks=seq(12,18,1))+
  labs(x="Negative log10 p−value of MTAG",y="Negative log10 p−value of CPASSOC",title="scatterplot",caption="Sorce:gcookbook")+
  theme_few()+xlim(7,20)+ylim(7,20)+
  theme(plot.title=element_text(hjust=0.5,size=16),
        plot.caption=element_text(size=12),
        axis.text=element_text(size=12),
        axis.title=element_text(size=15))
dev.off()
###################################################MR
library(TwoSampleMR)
ao <- read.csv("/data/huanghui/mr/PCOS/ao_2023.05.15.csv")
exp_id <- ao[grepl("thyroid",ao$trait) & ao$ncase>1000,"id"]
list <- ao[grepl("Type 2 diabetes",ao$trait) & ao$ncase>10000,"id"]
exp_id <- c("ukb-b-20289", "ukb-b-19732","prot-c-2706_69_2","prot-a-2974","prot-a-530","prot-a-2432","prot-a-3102",
            "ebi-a-GCST006867","ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
out_id <- c("ukb-b-20289", "ukb-b-19732","prot-c-2706_69_2","prot-a-2974","prot-a-530","prot-a-2432","prot-a-3102",
            "ebi-a-GCST006867","ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
final <- ao[ao$id %in% c(exp_id,out_id),]
write.table(final,file="/data/huanghui/mr/reproductive/thyroid-T2D/table1.csv",sep=",",row.names = F)

library(TwoSampleMR)
mr_res <- NULL
exp_id <- c("ukb-b-20289", "ukb-b-19732","prot-c-2706_69_2","prot-a-2974","prot-a-530","prot-a-2432","prot-a-3102",
            "ebi-a-GCST006867","ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
list <- c("ukb-b-20289", "ukb-b-19732","prot-c-2706_69_2","prot-a-2974","prot-a-530","prot-a-2432","prot-a-3102",
          "ebi-a-GCST006867","ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
for(i in 1:length(exp_id))try({
  for(j in 1:length(list))try({
    repeat{
      try({
        exp_dat <- extract_instruments(outcomes=exp_id[i],clump=TRUE, r2=0.001,kb=10000,access_token= NULL,p1 = 5e-08)
        head(exp_dat)
        outcome <- extract_outcome_data(snps=exp_dat$SNP,outcomes=list[j],proxies = FALSE,maf_threshold = 0.01,
                                        access_token = NULL)
      })
      if(exists("outcome")){break}
      Sys.sleep(2)
    }
    dat1 <- harmonise_data(exposure_dat = exp_dat, outcome_dat = outcome)
    dat1 <- distinct(dat1)
    dat1$samplesize.exposure <- ifelse(exp_id[i]=="finn-b-E4_HYTHY_AI_STRICT_PURCH",44803,dat1$samplesize.exposure)
    dat1$samplesize.exposure <- ifelse(exp_id[i]=="finn-b-E4_HYTHY_AI_STRICT",45320,dat1$samplesize.exposure)
    dat1$SD<-dat1$se.exposure*dat1$samplesize.exposure^0.5#110207为该数据集的样本量
    dat1$Rsquare<-2*(1-dat1$eaf.exposure)*dat1$eaf.exposure*((dat1$beta.exposure/dat1$SD)^2)
    dat1$Fvalue<-dat1$Rsquare*(dat1$samplesize.exposure-2)/(1-dat1$Rsquare)
    # dat1<-subset(dat1,Fvalue>=10)
    dat1$id.exposure <- exp_id[i]
    dat1$id.outcome <- list[j]
    res <- mr(dat1)
    res
    presso <- run_mr_presso(dat1)
    mr_presso <- rbind(cbind(res[1,1:6],presso[[1]]$`Main MR results`[1,c(3,4,6)]))
    mr_presso$method <- "MR PRESSO"
    colnames(mr_presso) <- colnames(res)
    presso_add <- rbind(res,mr_presso)
    presso_add$OR <- exp(presso_add$b)
    presso_add$CL <- exp(presso_add$b-1.96*presso_add$se)
    presso_add$CU <- exp(presso_add$b+1.96*presso_add$se)
    presso_add$CI <- sprintf("%.4f (%.4f, %.4f)",exp(presso_add$b), exp(presso_add$b-1.96*presso_add$se), 
                             exp(presso_add$b+1.96*presso_add$se))
    all_method <- cbind(presso_add,mr_pleiotropy_test(dat1)[,5:7])
    all_method <- cbind(all_method,mr_heterogeneity(dat1)[,6:8])
    mr_res <- rbind(mr_res,all_method)
    print(i)
  })
})
write.table(mr_res,file="/data/huanghui/mr/reproductive/thyroid-T2D/table4.csv",sep=",",row.names = F)

setwd("/data/huanghui/mr/reproductive/thyroid-T2D/")
mrplot <- function(exp,out)try({
  exp_dat <- extract_instruments(outcomes=exp,clump=TRUE, r2=0.001,kb=10000,access_token= NULL,p1 = 5e-08)
  head(exp_dat)
  outcome <- extract_outcome_data(snps=exp_dat$SNP,outcomes=out,proxies = FALSE,maf_threshold = 0.01,access_token = NULL)
  dat1 <- harmonise_data(exposure_dat = exp_dat, outcome_dat = outcome)
  dat <- distinct(dat1)
  res <- mr(dat1)
  presso <- run_mr_presso(dat)
  mr_presso <- rbind(cbind(res[1,1:6],presso[[1]]$`Main MR results`[2,c(3,4,6)]))
  mr_presso$method <- "MR PRESSO"
  colnames(mr_presso) <- colnames(res)
  presso_add <- rbind(res,mr_presso)
  # leave-one-out analysis
  res_loo <- mr_leaveoneout(dat)
  res1 <- mr(dat, method_list=c("mr_ivw","mr_weighted_median","mr_ivw_radial","mr_two_sample_ml"))
  # scatter plot
  ######################################################
  d <- subset(dat, mr_keep)
  mr_results <- res1
  index <- d$beta.exposure < 0
  d$beta.exposure[index] <- d$beta.exposure[index] * 
    -1
  d$beta.outcome[index] <- d$beta.outcome[index] * 
    -1
  mrres <- subset(mr_results, id.exposure == d$id.exposure[1] & 
                    id.outcome == d$id.outcome[1])
  mrres$a <- 0
  if ("MR Egger" %in% mrres$method) {
    temp <- mr_egger_regression(d$beta.exposure, 
                                d$beta.outcome, d$se.exposure, d$se.outcome, 
                                default_parameters())
    mrres$a[mrres$method == "MR Egger"] <- temp$b_i
  }
  if ("MR Egger (bootstrap)" %in% mrres$method) {
    temp <- mr_egger_regression_bootstrap(d$beta.exposure, 
                                          d$beta.outcome, d$se.exposure, d$se.outcome, 
                                          default_parameters())
    mrres$a[mrres$method == "MR Egger (bootstrap)"] <- temp$b_i
  }
  library(openxlsx)
  tables1 <- presso_add
  tables1 <- tables1[tables1$id.exposure==dat$id.exposure[1] & tables1$id.outcome==dat$id.outcome[1] & tables1$method=="MR PRESSO",]
  p1 <- ggplot2::ggplot(data = d, ggplot2::aes(x = beta.exposure, y = beta.outcome)) + 
    ggplot2::geom_errorbar(ggplot2::aes(ymin = beta.outcome - se.outcome, ymax = beta.outcome + se.outcome), colour = "grey", width = 0) + 
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = beta.exposure - se.exposure, xmax = beta.exposure + se.exposure), colour = "grey", height = 0) + 
    ggplot2::geom_point() + 
    ggplot2::geom_abline(data = mrres, ggplot2::aes(intercept = a, slope = b, colour = method), show.legend = TRUE) +
    ggplot2::geom_abline(ggplot2::aes(intercept = 0, slope = tables1[,"b"], colour = "MR PRESSO"), show.legend = TRUE) +
    ggplot2::scale_colour_manual(values = c("#a6cee3", 
                                            "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", 
                                            "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", 
                                            "#6a3d9a", "#ffff99", "#b15928")) + 
    ggplot2::labs(colour = "MR Test", x = paste("SNP effect on", ao[ao$id==d$id.exposure[1],"trait"]), 
                  y = paste("SNP effect on", ao[ao$id==d$id.outcome[1],"trait"])) + 
    ggplot2::theme(legend.position = "top",legend.direction = "vertical") + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2))
  ggsave(paste("figure3-",dat$id.exposure[1],"-",dat$id.outcome[1],".tiff",sep=""),width = 10, height = 10, dpi = 300)
  ############################################################
  res_single <- mr_singlesnp(dat,all_method=c("mr_ivw","mr_weighted_median","mr_ivw_radial","mr_two_sample_ml"))# to specify method used
  d <- res_single
  d <- d %>% distinct(SNP, .keep_all = T)
  if (sum(!grepl("All", d$SNP)) < 2) {
    return(blank_plot("Insufficient number of SNPs"))
  }
  library(openxlsx)
  new_row = cbind(d[1,1:5],data.frame("All - MR PRESSO",tables1[,c("b","se","pval")]))
  colnames(new_row)=colnames(d)
  d=rbind(d,new_row)
  levels(d$SNP)[levels(d$SNP) == "All - Inverse variance weighted"] <- "All - IVW"
  levels(d$SNP)[levels(d$SNP) == "All - weighted median"] <- "All - weighted median"
  am <- grep("All", d$SNP, value = TRUE)
  d$up <- d$b + 1.96 * d$se
  d$lo <- d$b - 1.96 * d$se
  d$tot <- 0.01
  d$tot[d$SNP %in% am] <- 1
  d$SNP <- as.character(d$SNP)
  nom <- d$SNP[!d$SNP %in% am]
  nom <- nom[order(d$b[!d$SNP %in% am])]
  d <- rbind(d, d[nrow(d), ])
  d$SNP[nrow(d) - 1] <- ""
  d$b[nrow(d) - 1] <- NA
  d$up[nrow(d) - 1] <- NA
  d$lo[nrow(d) - 1] <- NA
  d$SNP <- ordered(d$SNP, levels = c(am, "", nom))
  xint <- 0
  p2 <- ggplot2::ggplot(d, ggplot2::aes(y = SNP, x = b)) + 
    ggplot2::geom_vline(xintercept = xint, linetype = "dotted") + 
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lo, xmax = up, size = as.factor(tot), colour = as.factor(tot)), height = 0) + 
    ggplot2::geom_point(ggplot2::aes(colour = as.factor(tot))) + 
    ggplot2::geom_hline(ggplot2::aes(yintercept = which(levels(SNP) %in% "")), colour = "grey") + 
    ggplot2::scale_colour_manual(values = c("black", "red")) + 
    ggplot2::scale_size_manual(values = c(0.3, 1)) + 
    ggplot2::theme(legend.position = "none", axis.text.y = ggplot2::element_text(size = 8), axis.ticks.y = ggplot2::element_line(size = 0), 
                   axis.title.x = ggplot2::element_text(size = 8)) + 
    ggplot2::labs(y = "", x = paste0("MR effect size for\n'", 
                                     ao[ao$id==d$id.exposure[1],"trait"], "' on '", ao[ao$id==d$id.outcome[1],"trait"], "'"))
  
  
  ggsave(paste("figure4-",dat$id.exposure[1],"-",dat$id.outcome[1],".tiff",sep=""),width = 10, height = 10, dpi = 300)
  
  ################################################################
  if (sum(!grepl("All", d$SNP)) < 2) {
    return(blank_plot("Insufficient number of SNPs"))
  }
  am <- grep("All", d$SNP, value = TRUE)
  d$SNP <- gsub("All - ", "", d$SNP)
  am <- gsub("All - ", "", am)
  p3 <- ggplot2::ggplot(subset(d, !SNP %in% am), ggplot2::aes(y = 1/se, x = b)) + ggplot2::geom_point() + 
    ggplot2::geom_vline(data = subset(d, SNP %in% am), ggplot2::aes(xintercept = b, colour = SNP)) + 
    ggplot2::scale_colour_manual(values = c("#a6cee3", 
                                            "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", 
                                            "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", 
                                            "#6a3d9a", "#ffff99", "#b15928")) + ggplot2::labs(y = expression(1/SE[IV]), title=d$id.exposure[1],
                                                                                              x = expression(beta[IV]), colour = "MR Method") + 
    ggplot2::theme(legend.position = "top", legend.direction = "horizontal")
  
  ggsave(paste("figure5-",dat$id.exposure[1],"-",dat$id.outcome[1],".tiff",sep=""),width = 10, height = 10, dpi = 300)
  
})
mrplot("ukb-b-4226","ebi-a-GCST006867")
mrplot("ukb-b-19732","ebi-a-GCST006867")


############################## PCGA ############################################
library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_1.txt',header = T)
df1 = df1[,c("CHR","BP","mtag_pval")]
colnames(df1) <- c("CHR","BP","P")
fwrite(df1,file = '/data/huanghui/mr/reproductive/thyroid-T2D/trait_1_PCGA.txt',row.names = F,quote = F,sep = '\t')

df2 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_2.txt',header = T)
df2 = df2[,c("CHR","BP","mtag_pval")]
colnames(df2) <- c("CHR","BP","P")
fwrite(df2,file = '/data/huanghui/mr/reproductive/thyroid-T2D/trait_2_PCGA.txt',row.names = F,quote = F,sep = '\t')
cd /data/huanghui/mr/reproductive/thyroid-T2D
gzip -k trait_1_PCGA.txt trait_2_PCGA.txt

############################## TWAS ############################################
cd /data/huanghui/gwas_py/coloc_code/TWAS
wget https://github.com/gusevlab/fusion_twas/archive/master.zip
unzip master.zip
cd fusion_twas-master
wget https://data.broadinstitute.org/alkesgroup/FUSION/LDREF.tar.bz2
tar xjvf LDREF.tar.bz2
wget https://github.com/gabraham/plink2R/archive/master.zip
unzip master.zip
wget https://data.broadinstitute.org/alkesgroup/FUSION/WGT/GTEx.Whole_Blood.tar.bz2
tar xjf GTEx.Whole_Blood.tar.bz2
wget https://data.broadinstitute.org/alkesgroup/FUSION/WGT/GTEx.Whole_Blood.tar.bz2
tar xjf GTEx.Whole_Blood.tar.bz2
wget https://s3.us-west-1.amazonaws.com/gtex.v8.fusion/ALL/GTExv8.ALL.Whole_Blood.tar.gz
tar -zxvf GTExv8.ALL.Whole_Blood.tar.gz
tar -zxvf GTExv8.ALL.Thyroid.tar.gz

install.packages(c('optparse','RColorBrewer','glmnet'))
install.packages('/data/huanghui/gwas_py/coloc_code/TWAS/plink2R-master/plink2R/',repos=NULL)
install.packages(c('Rcpp'))
export PATH="/usr/bin"
outcome=c("ukb-b-19732","ebi-a-GCST006867")[2]
tissue=c("GTExv8.ALL.Thyroid.pos","GTExv8.ALL.Whole_Blood.pos")[2]
result <- NULL
for(i in 1:22){
  linuxcode_munge <- paste0("Rscript /data/huanghui/gwas_py/coloc_code/TWAS/fusion_twas-master/FUSION.assoc_test.R --sumstats /data/huanghui/mr/reproductive/",outcome,".sumstats.gz --weights /data/huanghui/gwas_py/coloc_code/TWAS/GTEx/",tissue," --weights_dir /data/huanghui/gwas_py/coloc_code/TWAS/GTEx/ --ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. --chr ",i, " --out /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".dat",sep="")
  result <- rbind(result,linuxcode_munge)
  write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/linuxcode_twas.txt",sep=" ",row.names = F, quote = F)
}
result <- NULL
for(i in 1:22){
  linuxcode_munge <- paste0("cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".dat | awk 'NR == 1 || $NF < 0.05/2058' > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".top",sep="")
  result <- rbind(result,linuxcode_munge)
  write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/linuxcode_top.txt",sep=" ",row.names = F, quote = F)
}
#cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.dat | awk 'NR == 1 || $NF < 0.05/2058' > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.top
result <- NULL
for(i in 1:22){
  linuxcode_munge <- read.table(paste0("/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".top",sep=""),header = T)
  result <- rbind(result,linuxcode_munge)
  write.table(result,paste0("/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/twas_result-",outcome,"-",tissue,".txt"),sep=" ",row.names = F, quote = F)
}

result <- NULL
for(i in 1:22){
  linuxcode_munge <- paste0("Rscript  /data/huanghui/gwas_py/coloc_code/TWAS/fusion_twas-master/FUSION.post_process.R --sumstats /data/huanghui/mr/reproductive/ukb-b-19732.sumstats.gz --input /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".top --out /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".top.analysis --ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. --chr ",i," --plot --locus_win 100000",sep="")
  result <- rbind(result,linuxcode_munge)
  write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/linuxcode_plot.txt",sep=" ",row.names = F, quote = F)
}
#Rscript  /data/huanghui/gwas_py/coloc_code/TWAS/fusion_twas-master/FUSION.post_process.R --sumstats /data/huanghui/mr/reproductive/ukb-b-19732.sumstats.gz --input /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.top --out /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.top.analysis --ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. --chr 22 --plot --locus_win 100000

############################coloc##############################################
library(gwasglue)
library(dplyr)
library(gassocplot)
library(coloc)
top <- ieugwasr::tophits('ukb-b-19732') %>% arrange(p)
top
chrpos <- paste0(top$chr[1], ":", top$position[1] - 90000, "-", top$position[1] + 90000)
chrpos <- c("6:32537714-32717714","6:32714881-32894881","6:32714879-32894879","6:32714909-32894909","10:124077512-124257512",
            "1:114287568-114467568")
out <- ieugwasr_to_coloc(id1='ukb-b-19732', id2='ebi-a-GCST006867', chrompos=chrpos[6])
res <- coloc::coloc.abf(out[[1]], out[[2]])
temp <- coloc_to_gassocplot(out)
pdf("/data/huanghui/mr/reproductive/thyroid-T2D/figure6-6.pdf", width=10, height=10)
gassocplot::stack_assoc_plot(temp$markers, temp$z, temp$corr, traits=temp$traits)
dev.off()

############################## MTAG manhattun ############################################
library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_1.txt',header = T)
df2 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/tutorial_results_1.1NS_trait_2.txt',header = T)
df2 <- df2[,c(1,6:12)]
library(tidyfst)
df <- df1 %>% inner_join_dt(df2, by = c("SNP"="SNP"))
data <- df[,c("SNP","CHR","BP","mtag_pval.x","mtag_pval.y")]
colnames(data) <- c("SNP","Chromosome","Position","trait1","trait2")
data$trait2 <- ifelse(data$trait2==0,4.599743e-285,data$trait2)
library(CMplot)
setwd("/data/huanghui/mr/reproductive/thyroid-T2D/")
CMplot(data,plot.type="c",
       r=0.4,col=c("grey30","grey60"),
       chr.labels=paste("Chr",c(1:22),sep=""),
       threshold=c(1e-6,1e-4),cir.chr.h=1.5,
       amplify=TRUE,threshold.lty=c(1,2),
       threshold.col=c("red","blue"),signal.line=1,
       signal.col=c("red","green"),
       chr.den.col=c("darkgreen","yellow","red"),
       bin.size=1e6,outward=FALSE,file="pdf",
       dpi=300,file.output=TRUE,verbose=TRUE)
CMplot(data,plot.type="c",chr.labels=paste("Chr",c(1:22),sep=""),r=0.4,
       outward=FALSE,cir.chr.h=1.3,chr.den.col="black",file="jpg",
       dpi=300,file.output=TRUE,verbose=TRUE)
CMplot(data,plot.type="q",col=c("dodgerblue1", "olivedrab3", "darkgoldenrod1"),threshold=1e6,
       signal.pch=19,signal.cex=1.5,signal.col="red",conf.int.col="grey",box=FALSE,multracks=F,
       file="jpg",dpi=300,file.output=TRUE,verbose=TRUE)


############################## SMR ############################################
# library(data.table)
# df1 = fread('/data/huanghui/mr/reproductive/ukb-b-19732.txt',header = T)
# filtered_data <- df1[!grepl(",",df1$SNP), 1:8]
# fwrite(filtered_data,file = '/data/huanghui/mr/GDM/smr_artery_disease.txt',row.names = F,quote = F,sep = '\t')
conda activate py39
smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ukb-b-19732.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Whole_Blood.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/smr_out_ukb-b-19732 \
--thread-num 22
smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ebi-a-GCST006867.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Whole_Blood.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/smr_out_ebi-a-GCST006867 \
--thread-num 22

smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ukb-b-19732.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Thyroid.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/smr_Thyroid_ukb-b-19732 \
--thread-num 22
smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ebi-a-GCST006867.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Thyroid.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/smr_Thyroid_ebi-a-GCST006867 \
--thread-num 22

source("/data/huanghui/gwas_py/coloc_code/SMR/plot_SMR.r") 
# Read the data file in R:
SMRData = ReadSMRData("/data/huanghui/gwas_py/coloc_code/SMR/smr_result/plot/smr_plot_ebi-a-GCST007091.ENSG00000204650.txt")
# Plot the SMR results in a genomic region centred around a probe:
SMRLocusPlot(data=SMRData, smr_thresh=8.4e-6, heidi_thresh=0.05, plotWindow=1000, max_anno_probe=16)
# Plot effect sizes from GWAS against those from eQTL study:
SMREffectPlot(data=SMRData, trait_name="BMI") 
# trait_name: name of the trait or disease. 

#SMR
library(data.table)
setwd("/data/huanghui/mr/reproductive/thyroid-T2D/")
df1 = fread('smr_Thyroid_ebi-a-GCST006867.smr',header = T)
df1$fdr <- p.adjust(df1$p_SMR,method = "fdr")
df1 = df1[df1$fdr<=0.05,]
df1$trait <- "ebi-a-GCST006867"
df1$tissue <- "Thyroid"
df2 = fread('smr_Thyroid_ukb-b-19732.smr',header = T)
df2$fdr <- p.adjust(df2$p_SMR,method = "fdr")
df2 = df2[df2$fdr<=0.05,]
df2$trait <- "ukb-b-19732"
df2$tissue <- "Thyroid"
df3 = fread('smr_out_ebi-a-GCST006867.smr',header = T)
df3$fdr <- p.adjust(df3$p_SMR,method = "fdr")
df3 = df1[df1$fdr<=0.05,]
df3$trait <- "ebi-a-GCST006867"
df3$tissue <- "Whole blood"
df4 = fread('smr_out_ukb-b-19732.smr',header = T)
df4$fdr <- p.adjust(df4$p_SMR,method = "fdr")
df4 = df4[df4$fdr<=0.05,]
df4$trait <- "ukb-b-19732"
df4$tissue <- "Whole blood"
df <- rbind(df1,df2,df3,df4)
frequency <- table(df$Gene)
frequency <- as.data.frame(frequency)
write.table(df,file = 'smr_out_PREG_DM.csv',row.names = F,quote = F,sep = ',')

#MTAG
library(data.table)
library(tidyfst)
hg19 <- fread("/home/glyyadmin/huanghui/mr/hg19/hg19.txt",sep = " ")
head(hg19)
list <- c("ukb-b-19732.vcf.gz","ebi-a-GCST006867.vcf.gz")
for (i in 1:length(list)) try({
  x<-fread(paste0("/data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),".txt"),header=T)
  x$z <- x$b/x$se
  x <- x %>% inner_join_dt(hg19, by = c("SNP"="V5"))
  x$chr <- tstrsplit(x$V2,'chr')[[2]]
  x$chr <- tstrsplit(x$chr,'_')[[1]]
  x$OR <- exp(x$b)
  x <- x[,c("SNP","chr","V4","A1","A2","freq","OR","b","se","p","n")]
  fwrite(x,paste0("/data/huanghui/mr/reproductive/thyroid-T2D/",substring(list[i], 1, nchar(list[i])-7),"_raw.txt"),sep=" ",row.names = F, quote = F)
})
gzip -k ebi-a-GCST006867_raw.txt tutorial_results_1.1NS_trait_1.txt tutorial_results_1.1NS_trait_2.txt ukb-b-19732_raw.txt



library(TwoSampleMR)
exp_id <- c("finn-b-O15_PREG_DM","finn-b-GEST_DIABETES")
out_id <- c("ebi-a-GCST90038643","ebi-a-GCST90018890")
exposure_dat_mv<-mv_extract_exposures(c("finn-b-GEST_DIABETES","ukb-b-19953","ebi-a-GCST90029014","ebi-a-GCST90038604")) #Asthma、Smoking initiation
outcome_dat_mv<-extract_outcome_data(exposure_dat_mv$SNP,"ebi-a-GCST90018890") #atopic dermatitis
#整合数据
mvdat<-mv_harmonise_data(exposure_dat_mv,outcome_dat_mv,harmonise_strictness = 2)
#对数据进行MVMR的分析
res <- mv_multiple(mvdat)
res
write.table(res,file = '/data/huanghui/mr/GDM/M-Y.csv',sep = ',')

library(TwoSampleMR)
exp_id <- c("finn-b-O15_PREG_DM","finn-b-GEST_DIABETES")
out_id <- c("ebi-a-GCST90038643","ebi-a-GCST90018890")
exposure_dat_mv<-extract_instruments(c("finn-b-O15_PREG_DM","finn-b-GEST_DIABETES")) #Asthma、Smoking initiation
outcome_dat_mv<-extract_outcome_data(exposure_dat_mv$SNP,c("ukb-b-19953","ebi-a-GCST90029014","ebi-a-GCST90038604")) #atopic dermatitis
#整合数据
mvdat<-harmonise_data(exposure_dat_mv,outcome_dat_mv)
#对数据进行MVMR的分析
res <- mr(mvdat)
res
fwrite(res,file = '/data/huanghui/mr/GDM/M-Y.txt',row.names = F,quote = F,sep = '\t')


