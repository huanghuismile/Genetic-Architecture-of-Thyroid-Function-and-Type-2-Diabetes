########################################table 1##########################################################
library(TwoSampleMR)
exp_id <- c("ukb-b-20289","ukb-b-19732")
out_id <- c("ieu-a-1","ebi-a-GCST006867","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212",
            "ebi-a-GCST005179", "ebi-a-GCST005217", "ebi-a-GCST005185")
final <- ao[ao$id%in%c(exp_id,out_id),]
write.table(final,file="/data/huanghui/mr/reproductive/thyroid-T2D/table1.csv",sep=",",row.names = F)

########################################table 2##########################################################
list <- c("formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC.txt.gz",  
          "ukb-b-20289.vcf.gz", "ukb-b-19732.vcf.gz","ieu-a-1.vcf.gz","ebi-a-GCST006867.vcf.gz","ebi-a-GCST006368.vcf.gz",
          "ebi-a-GCST005186.vcf.gz","ieu-b-4841.vcf.gz","ebi-a-GCST001212.vcf.gz","ebi-a-GCST005179.vcf.gz", 
          "ebi-a-GCST005217.vcf.gz", "ebi-a-GCST005185.vcf.gz")
result <- NULL
for (i in 1:length(list)) try({
  for (j in 1:length(list)) try({
    x<-read_log(paste0("/data/huanghui/mr/reproductive/",substring(list[i], 1, nchar(list[i])-7),"_",substring(list[j], 1, nchar(list[j])-7),".log"),skip = 60,trim_ws = TRUE)
    colnames(x) <- x[1,]
    x <- x[2,]
    x$p1 <- ifelse(substring(list[i], 1, nchar(list[i])-7) %in% ao$id,ao[ao$id==substring(list[i], 1, nchar(list[i])-7),"trait"],substring(list[i], 1, nchar(list[i])-7))
    x$p2 <- ifelse(substring(list[j], 1, nchar(list[j])-7) %in% ao$id,ao[ao$id==substring(list[j], 1, nchar(list[j])-7),"trait"],substring(list[j], 1, nchar(list[j])-7))
    result <- rbind(result,x)
    write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/table2.csv",sep=",",row.names = F, quote = F)
  })
}) 

########################################table 3##########################################################
library(TwoSampleMR)
mr_res <- NULL
list <- c("ukb-b-20289", "ukb-b-19732","ebi-a-GCST005179","ebi-a-GCST005217","ebi-a-GCST005185","ebi-a-GCST006867",
          "ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
for(i in 1:length(list))try({
  for(j in 1:length(list))try({
    repeat{
      try({
        exp_dat <- extract_instruments(outcomes=list[i],clump=TRUE, r2=0.001,kb=10000,access_token= NULL,p1 = 5e-08)
        head(exp_dat)
        outcome <- extract_outcome_data(snps=exp_dat$SNP,outcomes=list[j],proxies = FALSE,maf_threshold = 0.01,
                                        access_token = NULL)
      })
      if(exists("outcome")){break}
      Sys.sleep(2)
    }
    dat1 <- harmonise_data(exposure_dat = exp_dat, outcome_dat = outcome)
    dat1 <- distinct(dat1)
    dat1$samplesize.exposure <- ifelse(list[i]=="finn-b-E4_HYTHY_AI_STRICT_PURCH",44803,dat1$samplesize.exposure)
    dat1$samplesize.exposure <- ifelse(list[i]=="finn-b-E4_HYTHY_AI_STRICT",45320,dat1$samplesize.exposure)
    dat1$SD<-dat1$se.exposure*dat1$samplesize.exposure^0.5#110207为该数据集的样本量
    dat1$Rsquare<-2*(1-dat1$eaf.exposure)*dat1$eaf.exposure*((dat1$beta.exposure/dat1$SD)^2)
    dat1$Fvalue<-dat1$Rsquare*(dat1$samplesize.exposure-2)/(1-dat1$Rsquare)
    # dat1<-subset(dat1,Fvalue>=10)
    dat1$id.exposure <- list[i]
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
mrplot("ukb-b-19732","ebi-a-GCST006867")

########################################table 4##########################################################
library(TwoSampleMR)
exp=c("/data/huanghui/mr/reproductive/formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC.txt")
exp_dat <- read_exposure_data(
  filename = exp[2],
  clump = F,
  sep= "\t",
  snp_col = "SNP",
  beta_col = "b",
  se_col = "se",
  effect_allele_col ="A1",
  other_allele_col = "A2",
  eaf_col = "freq",
  pval_col = "p"
)
head(exp_dat)
library(dplyr)
library(ieugwasr)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_dat$SNP, pval=exp_dat$pval.exposure, id=exp_dat$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_exp1 <- exp_dat[(exp_dat$SNP %in% clump_dat$rsid),]

mr_res <- NULL
list <- c("ebi-a-GCST005179","ebi-a-GCST005217","ebi-a-GCST005185","ukb-b-20289", "ukb-b-19732","ebi-a-GCST006867",
          "ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
for(i in 1:length(list))try({
  repeat{
    try({
      outcome <- extract_outcome_data(snps=df_dat_exp1$SNP,outcomes=list[i],proxies = FALSE,maf_threshold = 0.01,access_token = NULL)
    })
    if(exists("outcome")){break}
    Sys.sleep(2)
  }
  dat1 <- harmonise_data(exposure_dat = df_dat_exp1, outcome_dat = outcome)
  dat1 <- distinct(dat1)
  dat1$id.outcome <- list[i]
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
write.table(mr_res,file="/data/huanghui/mr/reproductive/thyroid-T2D/table4-2.csv",sep=",",row.names = F)


library(TwoSampleMR)
exp_id <- c("ebi-a-GCST005179","ebi-a-GCST005217","ebi-a-GCST005185","ukb-b-20289", "ukb-b-19732","ebi-a-GCST006867",
          "ieu-a-1","ebi-a-GCST006368","ebi-a-GCST005186","ieu-b-4841","ebi-a-GCST001212")
list <- c("/data/huanghui/mr/reproductive/formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC.txt",
          "/data/huanghui/mr/reproductive/formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC.txt",
          "/data/huanghui/mr/reproductive/formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt",
          "/data/huanghui/mr/reproductive/formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC.txt")
mr_res <- NULL
for(i in 1:length(exp_id))try({
  for(j in 1:length(list))try({
    repeat{
      try({
        exp_dat <- extract_instruments(outcomes=exp_id[i],clump=TRUE, r2=0.001,kb=10000,access_token= NULL,p1 = 5e-08)
        head(exp_dat)
        outcome <- read_outcome_data(filename = list[j],
                                     snps=exp_dat$SNP,
                                     sep= "\t",
                                     snp_col = "SNP",
                                     beta_col = "b",
                                     se_col = "se",
                                     effect_allele_col ="A1",
                                     other_allele_col = "A2",
                                     eaf_col = "freq",
                                     pval_col = "p")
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
write.table(mr_res,file="/data/huanghui/mr/reproductive/thyroid-T2D/table4-2.csv",sep=",",row.names = F)

#table 5
########################################table 5##########################################################
library(linkET)
library(dplyr)
library(ggplot2)
library(vegan)
data("varechem", package = "vegan")
data("varespec", package = "vegan")
mantel <- mantel_test(varespec, varechem,
                      spec_select = list(Spec01 = 1:7,
                                         Spec02 = 8:18,
                                         Spec03 = 19:37,
                                         Spec04 = 38:44)) %>% 
  mutate(rd = cut(r, breaks = c(-Inf, 0.2, 0.4, Inf),
                  labels = c("< 0.2", "0.2 - 0.4", ">= 0.4")),
         pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
                  labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")))

pdf("/data/huanghui/mr/reproductive/thyroid-T2D/figure7.pdf", width=10, height=10)
## 现学现用
set_corrplot_style()
mantel1 <- fread('/data/huanghui/mr/reproductive/thyroid-T2D/mantel2.csv',sep=",",header = T)
qcorrplot(gcm_rg[c("Hypothyroidism","Hyperthyroidism","TSH","FT3", "FT4","TT3"),c("Hypothyroidism","Hyperthyroidism","TSH",
                                                                                  "FT3", "FT4","TT3")], type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(aes(colour = rd), arrow = arrow(length=unit(0.30,"cm")),
              data = mantel1, 
              curvature = nice_curvature()) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  #scale_colour_manual(values = color_pal(3)) +
  scale_colour_manual(values = c("#CCCCCC99","#D95F02","#1B9E77")) +
  guides(colour = guide_legend(title = "P value of Causal association", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "Genetic correlation r", order = 3))
dev.off()

pdf("/data/huanghui/mr/reproductive/thyroid-T2D/figure8.pdf", width=10, height=10)
## 现学现用
set_corrplot_style()
mantel1 <- fread('/data/huanghui/mr/reproductive/thyroid-T2D/mantel1.csv',sep=",",header = T)
qcorrplot(gcm_rg[c("Type 2 diabetes","Homeostasis model assessment of insulin resistance","Insulin levels adjusted for BMI",                                
                   "Fasting blood insulin","Proinsulin levels","Body mass index","Fasting blood glucose","Adiponectin","HbA1c"),
                 c("Type 2 diabetes","Homeostasis model assessment of insulin resistance","Insulin levels adjusted for BMI",                                
                   "Fasting blood insulin","Proinsulin levels","Body mass index","Fasting blood glucose","Adiponectin","HbA1c")], type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(aes(colour = rd), 
              data = mantel1, arrow = arrow(length=unit(0.30,"cm")),
              curvature = nice_curvature()) +
  scale_size_manual(values = c(0.5, 1, 2)) +
  #scale_colour_manual(values = color_pal(3)) +
  scale_colour_manual(values = c("#CCCCCC99","#D95F02","#1B9E77")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  guides(colour = guide_legend(title = "P value of Causal association", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "Genetic correlation r", order = 3))
dev.off()
########################################table 6##########################################################
library(MendelianRandomization)  
library(TwoSampleMR)  
library(MVMR)  
#install_github("WSpiller/MVMR", build_opts = c("--no-resave-data", "--no-manual"), build_vignettes = TRUE)
#install.packages("data.table")  
library(data.table)  
library(dplyr)
library(ieugwasr)
exposure_dat_mv<-mv_extract_exposures(c("ukb-b-19732","ieu-b-4841","ebi-a-GCST001212","ebi-a-GCST005217",
"ebi-a-GCST006368","ebi-a-GCST005186","ieu-a-1","ebi-a-GCST005179","ebi-a-GCST005185"))
outcome_dat_mv<-extract_outcome_data(exposure_dat_mv$SNP,"ebi-a-GCST006867")
mvdat<-mv_harmonise_data(exposure_dat_mv,outcome_dat_mv,harmonise_strictness = 2)
res <- mv_multiple(mvdat)
result<-res$result
result

exp=c("/data/huanghui/mr/reproductive/formatted_invnormTT3_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/formatted_invnormFT3_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/formatted_invnormTSH_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/formatted_invnormFT4_overall_130421_invvar1.txt-QCfiltered_GC.txt",
      "/data/huanghui/mr/reproductive/ukb-b-20289.txt",
      "/data/huanghui/mr/reproductive/ukb-b-19732.txt",
      "/data/huanghui/mr/reproductive/ebi-a-GCST006867.txt")
exp_a <- read_exposure_data(filename = exp[1],clump = F,sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                            effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")
head(exp_a)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_a$SNP, pval=exp_a$pval.exposure, id=exp_a$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_a <- exp_a[(exp_a$SNP %in% clump_dat$rsid),]
exp_b <- read_exposure_data(filename = exp[2],clump = F,sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                            effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")
head(exp_b)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_b$SNP, pval=exp_b$pval.exposure, id=exp_b$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_b <- exp_b[(exp_b$SNP %in% clump_dat$rsid),]
exp_c <- read_exposure_data(filename = exp[3],clump = F,sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                            effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")
head(exp_c)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_c$SNP, pval=exp_c$pval.exposure, id=exp_c$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_c <- exp_c[(exp_c$SNP %in% clump_dat$rsid),]
exp_d <- read_exposure_data(filename = exp[4],clump = F,sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                            effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")
head(exp_d)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_d$SNP, pval=exp_d$pval.exposure, id=exp_d$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_d <- exp_d[(exp_d$SNP %in% clump_dat$rsid),]
exp_e <- read_exposure_data(filename = exp[5],clump = F,sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                            effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")
head(exp_e)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_e$SNP, pval=exp_e$pval.exposure, id=exp_e$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_e <- exp_e[(exp_e$SNP %in% clump_dat$rsid),]
exp_f <- read_exposure_data(filename = exp[6],clump = F,sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                            effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")
head(exp_f)
clump_dat <- ld_clump(dplyr::tibble(rsid=exp_f$SNP, pval=exp_f$pval.exposure, id=exp_f$id.exposure),
                      clump_r2=0.001,clump_kb=10000,clump_p=5e-8,
                      bfile="/data/huanghui/mr/hg19/1kg.v3/EUR/EUR", ## 欧洲的EUR
                      plink_bin="/home/glyyadmin/R/x86_64-pc-linux-gnu-library/4.3/plinkbinr/bin/plink_Linux")
df_dat_f <- exp_f[(exp_f$SNP %in% clump_dat$rsid),]

#########第三步，去掉重复的SNP######  
exp1_a<-df_dat_a[,"SNP"]  
exp1_b<-df_dat_b[,"SNP"]  
exp1_c<-df_dat_c[,"SNP"]  
exp1_d<-df_dat_d[,"SNP"]
exp1_e<-df_dat_e[,"SNP"]
exp1_f<-df_dat_f[,"SNP"]
exp<-rbind(as.matrix(exp1_a),as.matrix(exp1_b),as.matrix(exp1_c),as.matrix(exp1_d),as.matrix(exp1_e),as.matrix(exp1_f))  
exp<-unique(exp)   ###去重 
exp<-as.data.frame(exp)
########第四步，提取所snp信息在暴露1/2，以及结局中############  
exp_a<-merge(exp,exp_a,by.x = "V1",by.y = "SNP")  
exp_b<-merge(exp,exp_b,by.x = "V1",by.y = "SNP")  
exp_c<-merge(exp,exp_c,by.x = "V1",by.y = "SNP")  
exp_d<-merge(exp,exp_d,by.x = "V1",by.y = "SNP")
exp_e<-merge(exp,exp_e,by.x = "V1",by.y = "SNP")
exp_f<-merge(exp,exp_f,by.x = "V1",by.y = "SNP")
exp_g<-read_outcome_data(snps=exp$V1,filename="/data/huanghui/mr/reproductive/ebi-a-GCST006867.txt",
                         sep= "\t",snp_col = "SNP",beta_col = "b",se_col = "se",
                         effect_allele_col ="A1",other_allele_col = "A2",eaf_col = "freq",pval_col = "p")

#读取实例数据  
#准备数据  
library(dplyr)
final <- inner_join(exp_a,exp_b,by=c("V1"="V1"))
final <- inner_join(final,exp_c,by=c("V1"="V1"))
final <- inner_join(final,exp_d,by=c("V1"="V1"))
final <- inner_join(final,exp_e,by=c("V1"="V1"))
final <- inner_join(final,exp_f,by=c("V1"="V1"))
final <- inner_join(final,exp_g,by=c("V1"="SNP"))
colnames(exp_a)<-c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure",
                   "pval.exposure","exposure","mr_keep.exposure","pval_origin.exposure","id.exposure","data_source.exposure")
mvdat_a <- harmonise_data(exp_a[exp_a$SNP%in%final$V1,],exp_g[exp_g$SNP%in%final$V1,])
colnames(exp_b)<-c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure",
                   "pval.exposure","exposure","mr_keep.exposure","pval_origin.exposure","id.exposure","data_source.exposure")
mvdat_b <- harmonise_data(exp_b[exp_b$SNP%in%final$V1,],exp_g[exp_g$SNP%in%final$V1,])
colnames(exp_c)<-c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure",
                   "pval.exposure","exposure","mr_keep.exposure","pval_origin.exposure","id.exposure","data_source.exposure")
mvdat_c <- harmonise_data(exp_c[exp_c$SNP%in%final$V1,],exp_g[exp_g$SNP%in%final$V1,])
colnames(exp_d)<-c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure",
                   "pval.exposure","exposure","mr_keep.exposure","pval_origin.exposure","id.exposure","data_source.exposure")
mvdat_d <- harmonise_data(exp_d[exp_d$SNP%in%final$V1,],exp_g[exp_g$SNP%in%final$V1,])
colnames(exp_e)<-c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure",
                   "pval.exposure","exposure","mr_keep.exposure","pval_origin.exposure","id.exposure","data_source.exposure")
mvdat_e <- harmonise_data(exp_e[exp_e$SNP%in%final$V1,],exp_g[exp_g$SNP%in%final$V1,])
colnames(exp_f)<-c("SNP","effect_allele.exposure","other_allele.exposure","eaf.exposure","beta.exposure","se.exposure",
                   "pval.exposure","exposure","mr_keep.exposure","pval_origin.exposure","id.exposure","data_source.exposure")
mvdat_f <- harmonise_data(exp_f[exp_f$SNP%in%final$V1,],exp_g[exp_g$SNP%in%final$V1,])

final <- inner_join(mvdat_a,mvdat_b,by=c("SNP"="SNP"))
final <- inner_join(final,mvdat_c,by=c("SNP"="SNP"))
final <- inner_join(final,mvdat_d,by=c("SNP"="SNP"))
final <- inner_join(final,mvdat_e,by=c("SNP"="SNP"))
final <- inner_join(final,mvdat_f,by=c("SNP"="SNP"))
final <- inner_join(final,exp_g,by=c("SNP"="SNP"))
p<-cbind(final$pval.exposure.x,final$pval.exposure.y,final$pval.exposure.x.x,final$pval.exposure.y.y,final$pval.exposure.x.x.x,final$pval.exposure.y.y.y)
final <- final[-c(93,106,2,151,148,38,155,97,58,47,46,225,202,108,110,125,65,181,165,27,77,45,29,57),]
snpid<-unique(rbind(as.matrix(final[(final$pval.exposure.x<=5e-8),"SNP"]),as.matrix(final[(final$pval.exposure.y<=5e-8),"SNP"]),
                    as.matrix(final[(final$pval.exposure.x.x<=5e-8),"SNP"]),as.matrix(final[(final$pval.exposure.y.y<=5e-8),"SNP"]),
                    as.matrix(final[(final$pval.exposure.x.x.x<=5e-8),"SNP"]),as.matrix(final[(final$pval.exposure.y.y.y<=5e-8),"SNP"])))


MRMVInputObject <- mr_mvinput(bx = cbind(final$beta.exposure.x,final$beta.exposure.y,
                                         final$beta.exposure.y.y,final$beta.exposure.y.y.y),  
                              bxse = cbind(final$se.exposure.x,final$se.exposure.y,
                                           final$se.exposure.y.y,final$se.exposure.y.y.y),  
                              by = final$beta.outcome,   
                              byse = final$se.outcome)  

MRMVInputObject
MRMVObject <- mr_mvivw(MRMVInputObject,   
                       model = "default",  
                       correl = F,  
                       robust = T,
                       correl.x = gcm_rg[c("TT3","FT3","FT4","Hypothyroidism"),c("TT3","FT3","FT4","Hypothyroidism")],
                       distribution = "normal",  
                       alpha = 0.05)  

MRMVObject




MRMVInputObject <- mr_mvinput(bx = cbind(final$beta.exposure.x,final$beta.exposure.y,final$beta.exposure.x.x,
                                         final$beta.exposure.y.y,final$beta.exposure.x.x.x,final$beta.exposure.y.y.y),  
                              bxse = cbind(final$se.exposure.x,final$se.exposure.y,final$se.exposure.x.x,
                                           final$se.exposure.y.y,final$se.exposure.x.x.x,final$se.exposure.y.y.y),  
                              by = final$beta.outcome,   
                              byse = final$se.outcome)  

MRMVInputObject
library(MRPRESSO)
mr_presso(BetaOutcome = "beta.outcome",
          BetaExposure = c("beta.exposure.x","beta.exposure.y","beta.exposure.x.x",
                           "beta.exposure.y.y","beta.exposure.x.x.x","beta.exposure.y.y.y"), 
          SdOutcome ="se.outcome", 
          SdExposure = c("se.exposure.x","se.exposure.y","se.exposure.x.x",
                         "se.exposure.y.y","se.exposure.x.x.x","se.exposure.y.y.y"),
          OUTLIERtest = TRUE, 
          DISTORTIONtest = TRUE, 
          data = final,
          NbDistribution = 300, 
          SignifThreshold = 0.05)
#IVW方法  
MRMVObject <- mr_mvivw(MRMVInputObject,   
                       model = "default",  
                       correl = F,  
                       robust = T,
                       correl.x = gcm_rg[c("TT3","FT3","TSH", "FT4","Hyperthyroidism","Hypothyroidism"),c("TT3","FT3","TSH", "FT4","Hyperthyroidism","Hypothyroidism")],
                       distribution = "normal",  
                       alpha = 0.05)  

MRMVObject
MRMVObject <- mr_mvlasso(MRMVInputObject,   
                         orientate = 1,
                         distribution = "normal",
                         alpha = 0.05)  

MRMVObject
#egger方法  
MRMVObject<-mr_mvegger(  
  MRMVInputObject,  
  orientate = 1,  
  correl = FALSE,  
  distribution = "normal",  
  alpha = 0.05)  

MRMVObject
#median  
MRMVObject<-mr_mvmedian(  
  MRMVInputObject,  
  distribution = "normal",  
  alpha = 0.05,  
  iterations = 1000,  
  seed = 123456  
)  

MRMVObject
#remotes::install_github("WSpiller/RMVMR", build_opts = c("--no-resave-data", "--no-manual"), build_vignettes = TRUE)  
library(MVMR)  
#rawdat_mvmr<-rawdat_rmvmr  
F.data <- format_mvmr(BXGs = cbind(final$beta.exposure.x,final$beta.exposure.y,final$beta.exposure.x.x,
                                   final$beta.exposure.y.y,final$beta.exposure.x.x.x,final$beta.exposure.y.y.y),  
                      seBXGs = cbind(final$se.exposure.x,final$se.exposure.y,final$se.exposure.x.x,
                                     final$se.exposure.y.y,final$se.exposure.x.x.x,final$se.exposure.y.y.y),  
                      BYG = final$beta.outcome,   
                      seBYG = final$se.outcome,RSID=final$SNP)
 
head(F.data)  
Xcovmat<-phenocov_mvmr(gcm_rg[c("TT3","FT3","TSH", "FT4","Hyperthyroidism","Hypothyroidism"),c("TT3","FT3","TSH", "FT4","Hyperthyroidism","Hypothyroidism")],F.data[,10:15])
sres <- strength_mvmr(r_input = F.data, gencov = Xcovmat)  
pres <- pleiotropy_mvmr(r_input = F.data, gencov = Xcovmat)  
res <- ivw_mvmr(r_input = F.data,gencov = Xcovmat)
########################################table 6##########################################################
exp_dat <- extract_instruments(outcomes="ukb-b-19732",clump=TRUE, r2=0.001,kb=10000,access_token= NULL,p1 = 5e-08)
head(exp_dat)
outcome <- extract_outcome_data(snps=exp_dat$SNP,outcomes="ebi-a-GCST006867",proxies = FALSE,maf_threshold = 0.01,access_token = NULL)
dat1 <- harmonise_data(exposure_dat = exp_dat, outcome_dat = outcome)
dat <- distinct(dat1)
res <- mr(dat,method_list = c("mr_two_sample_ml","mr_egger_regression","mr_weighted_median","mr_ivw","mr_ivw_radial"))
mr_presso <- run_mr_presso(dat)
tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure9.tiff", units="in", width=6, height=6, res=300)
effect_col = colors()[75]
vals = c(dat$beta.exposure-dat$se.exposure, dat$beta.exposure+dat$se.exposure)
xmin = min(vals); xmax = max(vals)
vals = c(dat$beta.outcome-dat$se.outcome, dat$beta.outcome+dat$se.outcome)
ymin = min(vals); ymax = max(vals)
par(mar=c(5,5,4,2))
plot(dat$beta.exposure, dat$beta.outcome, pch=20, cex=0.8, bty="n", cex.axis=1.1, cex.lab=1.2,
     col=effect_col, 
     xlab=expression(SNP~associated~with~Hypothyroidism~(italic(b[zx]))),
     ylab=expression(SNP~associated~with~Type~2~diabetes~(italic(b[zy]))))
abline(0, res$b[3], lwd=1.5, lty=2, col="red")#Inverse variance weighted
abline(0, res$b[1], lwd=1.5, lty=2, col="blue")#Maximum likelihood
abline(0, res$b[2], lwd=1.5, lty=2, col="#3cb346")#Weighted median
abline(0, mr_presso[[1]]$`Main MR results`[1,3], lwd=1.5, lty=2, col="orange")#mr_presso
abline(0, res$b[5], lwd=1.5, lty=2, col="grey")#radial
nsnps = length(dat$beta.exposure)
for( i in 1:nsnps ) {
  # x axis
  xstart = dat$beta.exposure[i] - dat$se.exposure[i]; xend = dat$beta.exposure[i] + dat$se.exposure[i]
  ystart = dat$beta.outcome[i]; yend = dat$beta.outcome[i]
  segments(xstart, ystart, xend, yend, lwd=1.5, col=effect_col)
  # y axis
  xstart = dat$beta.exposure[i]; xend = dat$beta.exposure[i] 
  ystart = dat$beta.outcome[i] - dat$se.outcome[i]; yend = dat$beta.outcome[i] + dat$se.outcome[i]
  segments(xstart, ystart, xend, yend, lwd=1.5, col=effect_col)
}
legend("topright",legend=c("Inverse variance weighted","MR Egger","Weighted median","MR-PRESSO","Weighted mode"),
       col=c("red","blue","#3cb346","orange","grey"),lty=1,lwd=1)
dev.off()

########################################table 7##########################################################
tar -zxvf GTExv8.ALL.Adipose_Subcutaneous.tar.gz 
tar -zxvf GTExv8.ALL.Adipose_Visceral_Omentum.tar.gz            
tar -zxvf GTExv8.ALL.Adrenal_Gland.tar.gz
tar -zxvf GTExv8.ALL.Artery_Aorta.tar.gz                      
tar -zxvf GTExv8.ALL.Artery_Coronary.tar.gz
tar -zxvf GTExv8.ALL.Artery_Tibial.tar.gz                       
tar -zxvf GTExv8.ALL.Brain_Amygdala.tar.gz
tar -zxvf GTExv8.ALL.Brain_Anterior_cingulate_cortex_BA24.tar.gz 
tar -zxvf GTExv8.ALL.Brain_Caudate_basal_ganglia.tar.gz
tar -zxvf GTExv8.ALL.Brain_Cerebellar_Hemisphere.tar.gz       
tar -zxvf GTExv8.ALL.Brain_Cerebellum.tar.gz
tar -zxvf GTExv8.ALL.Brain_Cortex.tar.gz                        
tar -zxvf GTExv8.ALL.Brain_Frontal_Cortex_BA9.tar.gz
tar -zxvf GTExv8.ALL.Brain_Hippocampus.tar.gz                  
tar -zxvf GTExv8.ALL.Brain_Hypothalamus.tar.gz
tar -zxvf GTExv8.ALL.Brain_Nucleus_accumbens_basal_ganglia.tar.gz
tar -zxvf GTExv8.ALL.Brain_Putamen_basal_ganglia.tar.gz
tar -zxvf GTExv8.ALL.Brain_Spinal_cord_cervical_c-1.tar.gz      
tar -zxvf GTExv8.ALL.Brain_Substantia_nigra.tar.gz
tar -zxvf GTExv8.ALL.Breast_Mammary_Tissue.tar.gz             
tar -zxvf GTExv8.ALL.Cells_Cultured_fibroblasts.tar.gz
tar -zxvf GTExv8.ALL.Cells_EBV-transformed_lymphocytes.tar.gz  
tar -zxvf GTExv8.ALL.Colon_Sigmoid.tar.gz
tar -zxvf GTExv8.ALL.Colon_Transverse.tar.gz              
tar -zxvf GTExv8.ALL.Esophagus_Gastroesophageal_Junction.tar.gz
tar -zxvf GTExv8.ALL.Esophagus_Mucosa.tar.gz                    
tar -zxvf GTExv8.ALL.Esophagus_Muscularis.tar.gz
tar -zxvf GTExv8.ALL.Heart_Atrial_Appendage.tar.gz            
tar -zxvf GTExv8.ALL.Heart_Left_Ventricle.tar.gz
tar -zxvf GTExv8.ALL.Kidney_Cortex.tar.gz                       
tar -zxvf GTExv8.ALL.Liver.tar.gz
tar -zxvf GTExv8.ALL.Lung.tar.gz                             
tar -zxvf GTExv8.ALL.Minor_Salivary_Gland.tar.gz
tar -zxvf GTExv8.ALL.Muscle_Skeletal.tar.gz                      
tar -zxvf GTExv8.ALL.Nerve_Tibial.tar.gz
tar -zxvf GTExv8.ALL.Ovary.tar.gz                           
tar -zxvf GTExv8.ALL.Pancreas.tar.gz
tar -zxvf GTExv8.ALL.Pituitary.tar.gz                          
tar -zxvf GTExv8.ALL.Prostate.tar.gz
tar -zxvf GTExv8.ALL.Skin_Not_Sun_Exposed_Suprapubic.tar.gz     
tar -zxvf GTExv8.ALL.Skin_Sun_Exposed_Lower_leg.tar.gz
tar -zxvf GTExv8.ALL.Small_Intestine_Terminal_Ileum.tar.gz      
tar -zxvf GTExv8.ALL.Spleen.tar.gz
tar -zxvf GTExv8.ALL.Stomach.tar.gz                         
tar -zxvf GTExv8.ALL.Testis.tar.gz
tar -zxvf GTExv8.ALL.Uterus.tar.gz
tar -zxvf GTExv8.ALL.Vagina.tar.gz                          

list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz")
outcome=c("ukb-b-19732","ebi-a-GCST006867")[2]
tissue=paste0(substr(list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz"),1,
              nchar(list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz"))-7),".pos",sep="")
result <- NULL
for(j in 1:length(tissue))try({
for(i in 1:22){
  linuxcode_munge <- paste0("Rscript /data/huanghui/gwas_py/coloc_code/TWAS/fusion_twas-master/FUSION.assoc_test.R --sumstats /data/huanghui/mr/reproductive/",outcome,".sumstats.gz --weights /data/huanghui/gwas_py/coloc_code/TWAS/GTEx/",tissue[j]," --weights_dir /data/huanghui/gwas_py/coloc_code/TWAS/GTEx/ --ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. --chr ",i, " --out /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".dat",sep="")
  result <- rbind(result,linuxcode_munge)
}
for(i in 1:22){
  linuxcode_munge <- paste0("cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".dat | awk 'NR == 1 || $NF < 0.05/2058' > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".top",sep="")
  result <- rbind(result,linuxcode_munge)
}
#cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.dat | awk 'NR == 1 || $NF < 0.05/2058' > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.top
linuxcode_munge <- paste("cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.1.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.2.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.3.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.4.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.5.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.6.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.7.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.8.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.9.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.10.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.11.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.12.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.13.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.14.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.15.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.16.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.17.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.18.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.19.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.20.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.21.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.22.top | uniq > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/twas_result-",outcome,"-",tissue[j],".txt",sep="")
result <- rbind(result,linuxcode_munge)
write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/twas_result-code.txt",row.names = F, quote = F,col.names = F)
})

result <- NULL
for(j in 1:length(tissue))try({
    i=6
    linuxcode_munge1 <- paste0("Rscript /data/huanghui/gwas_py/coloc_code/TWAS/fusion_twas-master/FUSION.assoc_test.R --sumstats /data/huanghui/mr/reproductive/",outcome,".sumstats.gz --weights /data/huanghui/gwas_py/coloc_code/TWAS/GTEx/",tissue[j]," --weights_dir /data/huanghui/gwas_py/coloc_code/TWAS/GTEx/ --ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. --chr ",i, " --out /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".dat",sep="")
    linuxcode_munge2 <- paste0("cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".dat.MHC | awk 'NR == 1 || $NF < 0.05/2058' > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.",i,".MHC.top",sep="")
    linuxcode_munge <- rbind(linuxcode_munge1,linuxcode_munge2)
  #cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.dat | awk 'NR == 1 || $NF < 0.05/2058' > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/ukb-b-19732.22.top
  linuxcode_munge3 <- paste("cat /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/Whole_Blood-ukb-b-19732.6.MHC.top /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/twas_result-",outcome,"-",tissue[j],".txt | uniq > /data/huanghui/mr/reproductive/thyroid-T2D/TWAS/twas_result-new",outcome,"-",tissue[j],".txt",sep="")
  linuxcode_munge4 <- rbind(linuxcode_munge,linuxcode_munge3)
  result <- rbind(result,linuxcode_munge4)
  write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/twas_result-code.txt",row.names = F, quote = F,col.names = F)
})

setwd("/data/huanghui/mr/reproductive/thyroid-T2D/TWAS/")
tissue=paste0("twas_result-newukb-b-19732-",substr(list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz"),1,
                     nchar(list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz"))-7),".pos.txt",sep="")
result1 <- NULL
for(j in 1:length(tissue))try({
  twas <- read.table(tissue[j])
  twas <- distinct(twas)
  colnames(twas) <- twas[1,]
  twas <- twas[-1,]
  twas <- twas[twas$TWAS.P<=0.05/2582,]
  result1 <- rbind(result1,twas)
})
tissue=paste0("twas_result-newebi-a-GCST006867-",substr(list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz"),1,
                                                nchar(list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTEx",pattern = ".tar.gz"))-7),".pos.txt",sep="")

result2 <- NULL
for(j in 1:length(tissue))try({
twas <- read.table(tissue[j])
twas <- distinct(twas)
colnames(twas) <- twas[1,]
twas <- twas[-1,]
twas <- twas[twas$TWAS.P<=0.05/2582,]
result2 <- rbind(result2,twas)
})
library(dplyr)
result_freq <- inner_join(result1,result2,by=c("PANEL"="PANEL","ID"="ID"))
result_freq <- result_freq[result_freq$MODEL.x=="enet",]
freq <- as.data.frame(table(result_freq$ID))
library(stringi)##加载包
freq$Var1=stri_sub(freq$Var1,1,15)##保留前15位

result1$variable <- "Hypothyroidism"
result2$variable <- "Type 2 diabetes"
result <- rbind(result1,result2)
result$TWAS.P <- as.numeric(result$TWAS.P)
#result$TWAS.P <- -log10(result$TWAS.P)
result$Gene <- stri_sub(result$ID,1,15)
result <- result[result$MODEL=="enet",]
library(AnnotationDbi)
library(org.Hs.eg.db)

result <- select(org.Hs.eg.db,
                 keys = result$Gene,
                 columns = c("SYMBOL","GENENAME","ENTREZID"),
                 keytype = "ENSEMBL")

###select选择一个函数（org函数）
####keys=x是表示数据来源（来源于x，x是刚刚赋值的gsea$ensembleID）
###column是需要获得的类型（需要获得get，get <- c("SYMBOL","GENENAME""ENTREZID")
###keytype是输入的类型（ENSEMBL）
#####【'select()' returned 1:many mapping between keys and columns】不是一一映射的，是有重合的。
result <- na.omit(result)###去除result里面的NA值（有些在org包里匹配不到的）
table(duplicated(result$ENTREZID))

map2 = mapIds(org.Hs.eg.db,result$Gene,"SYMBOL","ENSEMBL")
countf2 <- cbind(result,map2)
countf2$tissue=stri_sub(countf2$PANEL,12,nchar(countf2$PANEL))
write.table(countf2,"/data/huanghui/mr/reproductive/thyroid-T2D/twas_result1.csv",sep=",",row.names = F, quote = F,col.names = T)

countf2 <- countf2[countf2$ID%in%freq$Var1[freq$Freq>3]&!is.na(countf2$map2),]
countf2$Tissue=stri_sub(countf2$PANEL,12,nchar(countf2$PANEL))
library(RColorBrewer)
library(ggplot2)
library(dplyr)
tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure10.tiff", units="in", width=10, height=8, res=300)
ggplot(countf2, aes(ifelse(variable == "Hypothyroidism", TWAS.P, -TWAS.P), Tissue, 
                   color = factor(map2))) +  
  #geom_segment(aes(yend = factor(ID,levels = unique(ID))), color = "grey", xend = 0) + 
  geom_point(aes(color = factor(map2)), show.legend = T) + 
  scale_color_manual(values = colorRampPalette(brewer.pal(8, "Set1"))(11)) + 
  #guides(colour = guide_legend(override.aes = list(shape = 15, size = 6))) + 
  #scale_size_area(max_size = 10) + 
  #scale_y_discrete(limits = rev) + 
  #facet_wrap(~overall) + #add title
  labs(x = "-log10(TWAS.P)", y = "Tissue",col="Gene") + 
  theme_bw() + 
  # theme(
  #   panel.grid.major.y = element_blank(),
  #   axis.text.x = element_text(angle = 45, size = 12, hjust = 1),
  #   axis.text.y = element_text(size = 12),
  #   legend.title = element_text(size = 15),
  #   legend.key.height = unit(0.8, "cm"),
  #   legend.text = element_text(size = 12),
  #   strip.text = element_text(size = 15),
  #   legend.justification = "top")+
  scale_x_continuous(labels = abs,limits = c(-40,40),expand = expansion(mult = c(0.1, 0.1)))
dev.off()


tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure10.tiff", units="in", width=12, height=8, res=300)
ggplot(result, aes(
  x = factor(Tissue,levels = unique(Tissue)),             # 将第一列转化为因子，目的是显示顺序与文件顺序相同，否则按照字母顺序排序
  y = ifelse(variable == "Hypothyroidism", TWAS.P, -TWAS.P),  # 判断分组情况，将两个柱子画在0的两侧
  fill = variable)) +
  geom_point(aes(color = factor(ID)), show.legend = T) + 
  coord_flip()+                                               # x轴与y轴互换位置
  scale_y_continuous(                                         # 调整y轴
    labels = abs,                                             # 刻度设置为绝对值
    expand = expansion(mult = c(0.1, 0.1)))
dev.off()

########################################table 8##########################################################
list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd")
setwd("/data/huanghui/mr/reproductive/thyroid-T2D/smr/")
outcome=c("ukb-b-19732","ebi-a-GCST006867")[2]
tissue=substr(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"),1,
              nchar(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"))-5)
result <- NULL
for(j in 1:length(tissue))try({
    linuxcode_munge <- paste0("smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur --gwas-summary /data/huanghui/mr/reproductive/",outcome,".txt --beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/",tissue[j]," --out /data/huanghui/mr/reproductive/thyroid-T2D/smr/smr_",outcome,"_",substr(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"),1,
                                                                                                                                                                                                                                                                                                           nchar(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"))-10)[j]," --thread-num 22",sep="")
    result <- rbind(result,linuxcode_munge)
    write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/smr/smr_result-code.txt",row.names = F, quote = F,col.names = F)
})
conda activate py39
smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ukb-b-19732.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Whole_Blood.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/smr_out_ukb-b-19732 \
--thread-num 22

tissue=paste0("smr_ukb-b-19732_",substr(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"),1,
                                        nchar(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"))-10),".smr",sep="")
result1 <- NULL
for(j in 1:length(tissue))try({
  twas <- read.table(tissue[j])
  twas <- distinct(twas)
  colnames(twas) <- twas[1,]
  twas <- twas[-1,]
  twas$FDR <- p.adjust(twas$p_SMR,method="fdr")
  twas$tissue <- substr(tissue[j],17,nchar(tissue[j])-4)
  twas <- twas[twas$FDR<=0.05,]
  result1 <- rbind(result1,twas)
})
result1$variable <- "Hypothyroidism"
tissue=paste0("smr_ebi-a-GCST006867_",substr(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"),1,
                                        nchar(list.files("/data/huanghui/mr/eQTL/eQTL_besd_lite/",pattern = ".besd"))-10),".smr",sep="")

result2 <- NULL
for(j in 1:length(tissue))try({
  twas <- read.table(tissue[j])
  twas <- distinct(twas)
  colnames(twas) <- twas[1,]
  twas <- twas[-1,]
  twas$FDR <- p.adjust(twas$p_SMR,method="fdr")
  twas$tissue <- substr(tissue[j],22,nchar(tissue[j])-4)
  twas <- twas[twas$FDR<=0.05,]
  result2 <- rbind(result2,twas)
})
result2$variable <- "Type 2 diabetes"
result <- rbind(result1,result2)
write.table(result,"/data/huanghui/mr/reproductive/thyroid-T2D/smr_result1.csv",sep=",",row.names = F, quote = F,col.names = T)
library(dplyr)
result_freq1 <- inner_join(result1,result2,by=c("tissue"="tissue","probeID"="probeID"))
freq <- as.data.frame(table(result_freq1$probeID))
result <- result[result$probeID%in%freq$Var1[freq$Freq>3],]
result$p_SMR <- as.numeric(result$p_SMR)
result$SMR.P <- -log10(result$p_SMR)
library(RColorBrewer)
library(ggplot2)
library(dplyr)
tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure11.tiff", units="in", width=10, height=8, res=300)
ggplot(result, aes(ifelse(variable == "Hypothyroidism", SMR.P, -SMR.P), tissue, 
                    color = factor(Gene))) +  
  #geom_segment(aes(yend = factor(ID,levels = unique(ID))), color = "grey", xend = 0) + 
  geom_point(aes(color = factor(Gene)), show.legend = T) + 
  #scale_color_manual(values = colorRampPalette(brewer.pal(8, "Set1"))(11)) + 
  labs(x = "-log10(SMR.P)", y = "Tissue",col="Gene") + 
  theme_bw() + 
  scale_x_continuous(labels = abs,limits = c(-25,25),expand = expansion(mult = c(0.1, 0.1)))
dev.off()

########################################table 9##########################################################
library(VennDiagram)
dat <- read.table("/data/huanghui/mr/reproductive/thyroid-T2D/venn.csv",sep=",",header=T)
venn_list <- list(TWAS = dat$TWAS, SMR = dat$SMR, Hypothyroidism = dat$Hypothyroidism, T2D = dat$T2D)
#tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure11.tiff", units="in", width=10, height=8, res=300)
venn.diagram(venn_list, filename = '/data/huanghui/mr/reproductive/thyroid-T2D/venn4.png', imagetype = 'png', 
             fill = c('red', 'blue', '#4DAF4A', 'orange'), alpha = 0.50, 
             cat.col = c('red', 'blue', '#4DAF4A', 'orange'), cat.cex = 1.5, cat.fontfamily = 'serif',
             col = c('red', 'blue', '#4DAF4A', 'orange'), cex = 1.5, fontfamily = 'serif')
inter <- get.venn.partitions(venn_list)
for (i in 1:nrow(inter)) inter[i,'values'] <- paste(inter[[i,'..values..']], collapse = ', ')
write.table(inter[-c(5, 6)], 'venn4_inter.txt', row.names = FALSE, sep = '\t', quote = FALSE)

########################################table 10##########################################################
library(dplyr)
library(stringi)##加载包
result_freq$tissue=stri_sub(result_freq$PANEL,12,nchar(result_freq$PANEL))
result_freq$gene=stri_sub(result_freq$ID,1,15)
library(AnnotationDbi)
library(org.Hs.eg.db)
map2 = mapIds(org.Hs.eg.db,result_freq$gene,"SYMBOL","ENSEMBL")
countf2 <- cbind(result_freq,map2)
#countf2 <- countf2[!is.na(countf2$map2),]
result_freq2 <- left_join(countf2[countf2$map2%in%inter$..values..$`1`,],result_freq1,by=c("gene"="probeID","tissue"="tissue"))
str(result_freq2)
table(result_freq2$tissue)
write.table(table(result_freq2$tissue),"/data/huanghui/mr/reproductive/thyroid-T2D/twas_result1.csv",sep=",",row.names = F, quote = F,col.names = T)

str(countf2[countf2$map2%in%inter$..values..$`1`,])
str(result_freq1[result_freq1$Gene.x%in%inter$..values..$`1`,])
library(tidyverse)
library(ragg)
data <- read.table("/data/huanghui/mr/reproductive/thyroid-T2D/twas_result1.csv",sep=",",header=T)
data$id <- seq(1, nrow(data))
head(data)
# 设置添加label标签信息
# Get the name and the y position of each label
label_data <- data
number_of_bar <- nrow(label_data)
angle <- 90 - 360 * (label_data$id-0.5) /number_of_bar     # I substract 0.5 because the letter must have the angle of the center of the bars. Not extreme right(1) or extreme left (0)
label_data$hjust <- ifelse( angle < -90, 1, 0)
label_data$angle <- ifelse(angle < -90, angle+180, angle)
head(label_data)
# 绘制排序分组环状条形图
tiff("/data/huanghui/mr/reproductive/thyroid-T2D/figure12.tiff", units="in", width=10, height=8, res=300)
p <- ggplot(data, aes(x=as.factor(id), y=Freq, fill=group)) +       # Note that id is a factor. If x is numeric, there is some space between the first bar
  geom_bar(stat="identity", alpha=0.5) +
  ylim(-8,10) +
  theme_minimal() +
  #scale_fill_brewer(palette = "Set1") +
  theme(
    legend.position = "none",
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    plot.margin = unit(rep(-1,4), "cm") 
  ) +
  coord_polar() + 
  geom_text(data=label_data, aes(x=id, y=Freq+1, label=Tissue, hjust=hjust), color="black", fontface="bold",alpha=0.6, size=2.5, angle= label_data$angle, inherit.aes = FALSE ) 
p
dev.off()

########################################table 11##########################################################
smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ebi-a-GCST006867.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Artery_Aorta.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_Blood.txt \
--plot \
--probe ENSG00000157150 \
--probe-wind 500 \
--gene-list /data/huanghui/gwas_py/coloc_code/SMR/glist-hg19

smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ebi-a-GCST006867.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Artery_Tibial.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_Thyroid.txt \
--plot \
--probe ENSG00000157150 \
--probe-wind 500 \
--gene-list /data/huanghui/gwas_py/coloc_code/SMR/glist-hg19

smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ukb-b-19732.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Artery_Aorta.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_Blood.txt \
--plot \
--probe ENSG00000157150 \
--probe-wind 500 \
--gene-list /data/huanghui/gwas_py/coloc_code/SMR/glist-hg19

smr --bfile /data/huanghui/gwas_py/coloc_code/SMR/g1000_eur \
--gwas-summary /data/huanghui/mr/reproductive/ukb-b-19732.txt \
--beqtl-summary /data/huanghui/mr/eQTL/eQTL_besd_lite/Artery_Tibial.lite \
--out /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_Thyroid.txt \
--plot \
--probe ENSG00000157150 \
--probe-wind 500 \
--gene-list /data/huanghui/gwas_py/coloc_code/SMR/glist-hg19

setwd("/data/huanghui/mr/reproductive/thyroid-T2D/plot")
conflicts_prefer(base::rbind)
conflicts_prefer(base::intersect)
nameall=c("ebi-a-GCST006867_Blood.txt.ENSG00000157150","ebi-a-GCST006867_Thyroid.txt.ENSG00000157150",
          "ukb-b-19732_Blood.txt.ENSG00000157150","ukb-b-19732_Thyroid.txt.ENSG00000157150")
for(i in 1:length(nameall))try({
  filename=nameall[i]   
  SMRData = ReadSMRData(paste0(filename,".txt",sep=""))
  data=SMRData; trait_name=filename;cisWindow=2000; transWindow=5000; pointsize=20;
  tiff(paste0(filename,"_effect.tif",sep=""),width = 800, height = 800)
  image.scale <- function(z, zlim, col = heat.colors(12),breaks, horiz=TRUE, ylim=NULL, xlim=NULL, ...){
    if(!missing(breaks)){
      if(length(breaks) != (length(col)+1)){stop("must have one more break than colour")}
    }
    if(missing(breaks) & !missing(zlim)){
      breaks <- seq(zlim[1], zlim[2], length.out=(length(col)+1)) 
    }
    if(missing(breaks) & missing(zlim)){
      zlim <- range(z, na.rm=TRUE)
      zlim[2] <- zlim[2]+c(zlim[2]-zlim[1])*(1E-3)#adds a bit to the range in both directions
      zlim[1] <- zlim[1]-c(zlim[2]-zlim[1])*(1E-3)
      breaks <- seq(zlim[1], zlim[2], length.out=(length(col)+1))
    }
    poly <- vector(mode="list", length(col))
    for(i in seq(poly)){
      poly[[i]] <- c(breaks[i], breaks[i+1], breaks[i+1], breaks[i])
    }
    xaxt <- ifelse(horiz, "s", "n")
    yaxt <- ifelse(horiz, "n", "s")
    if(horiz){YLIM<-c(0,1); XLIM<-range(breaks)}
    if(!horiz){YLIM<-range(breaks); XLIM<-c(0,1)}
    if(missing(xlim)) xlim=XLIM
    if(missing(ylim)) ylim=YLIM
    plot(1,1,t="n",ylim=ylim, xlim=xlim, xaxt=xaxt, yaxt=yaxt, xaxs="i", yaxs="i", ...)  
    for(i in seq(poly)){
      if(horiz){
        olygon(poly[[i]], c(0,0,1,1), col=col[i], border=NA)
      }
      if(!horiz){
        polygon(c(0,0,1,1), poly[[i]], col=col[i], border=NA)
      }
    }
  }
  # parameters for plot
  pch_top = 24; pch_cis = 21; pch_trans = 22
  col_top = "red"; col_cis = "Navy"; col_trans = "green"
  cex_coeff=3/4 * pointsize/15;
  
  # Extract the probe for plot
  snbuf = which(as.character(data$eQTL[,1])==data$probeID)
  if(length(snbuf)==0) {
    print(paste("ERROR: no eQTL infomation found for probe",data$probeID,"!",sep=""));
    quit();
  }
  plotData = data$eQTL[snbuf,]
  idx=which(is.na(plotData[,5]))
  if(length(idx)>0) plotData=plotData[-idx,]
  
  # SNPs in common
  snpbuf = Reduce(intersect, list(as.character(plotData[,2]), data$GWAS[,1]))
  plotData = plotData[match(snpbuf, as.character(plotData[,2])),]
  plotGWAS = data$GWAS[match(snpbuf, as.character(data$GWAS[,1])),]
  # Effect size
  snplist = as.character(plotData[,2])
  bZX = as.numeric(as.character(plotData[,3]));
  seZX = as.numeric(as.character(plotData[,4]));
  snpCorr=as.numeric(as.character(plotData[,5]));
  bZY = as.numeric(as.character(plotGWAS[,2]));
  seZY = as.numeric(as.character(plotGWAS[,3]));
  # Limit
  xmin =  min(bZX - seZX, na.rm=T)
  xmax =  max(bZX + seZX, na.rm=T)
  ymin =  min(bZY - seZY, na.rm=T)
  ymax =  max(bZY + seZY, na.rm=T)
  
  if(xmin>0) xmin = -xmax/2
  if(xmax<0) xmax = -xmin/2
  if(ymin>0) ymin = -ymax/2
  if(ymax<0) ymax = -ymin/2
  
  # Plots
  par(mar=c(5,6.5,5,1), xpd=FALSE)
  layout(matrix(c(1,2), nrow=1, ncol=2), widths=c(4.5,1), heights=c(1,1))
  
  # Start to plot
  nsnps = dim(plotData)[1]
  # Split data to cis- and trans-
  idx=which(data$SMR[,1]==data$probeID);
  if(length(idx)!=1)
  {
    print("ERROR: plot file is not correct!");
    quit();
  }
  if(is.na(data$SMR[idx,8]))
  {
    print(paste("ERROR: no SMR reslult for probe",data$probeID,"!",sep=""));
    quit();
  }
  probeChr = as.numeric(as.character(data$SMR[idx,2]))
  probeBP = as.numeric(as.character(data$SMR[idx,3]))
  GeneID =as.character(data$SMR[idx,4])
  idx=match(snplist,data$SNP[,1]);
  snpChr = as.numeric(as.character(data$SNP[idx,2]))
  snpBP = as.numeric(as.character(data$SNP[idx,3]))
  cisIndx = which(probeChr==snpChr & abs(snpBP-probeBP)<cisWindow*1000);
  ncis = length(cisIndx)
  transIndx = which(probeChr!=snpChr | (probeChr==snpChr & abs(snpBP-probeBP)>transWindow*1000));
  ntrans = length(transIndx)
  # Plot the cis-eQTL
  snplist_tmp = snplist[cisIndx]
  maxsnpCorr = snpCorr[cisIndx]
  bZX_tmp = bZX[cisIndx]; seZX_tmp = seZX[cisIndx]; zZX_tmp = bZX_tmp/seZX_tmp;
  bZY_tmp = bZY[cisIndx]; seZY_tmp = seZY[cisIndx]; zZY_tmp = bZY_tmp/seZY_tmp;
  maxid = which.max(zZX_tmp^2)
  maxsnp = snplist[maxid]
  maxsnpCorr = maxsnpCorr^2;
  for( k in 1 : ncis ) {
    # effect sizes
    colbuf = rgb(0, 0, 128/255, maxsnpCorr[k])        
    colcir = rgb(0, 0, 1-maxsnpCorr[k]);
    cex = 1
    plot(bZX_tmp[k], bZY_tmp[k], pch=pch_cis, col=colcir, bg=colbuf,
         bty="n", xlim=c(xmin, xmax), ylim=c(ymin, ymax),
         cex=cex, xlab="", ylab="", xaxt="n", yaxt="n")
    par(new=TRUE)
    plot(bZX_tmp[k], bZY_tmp[k], pch=20, col=colcir, bg=colbuf,
         bty="n", xlim=c(xmin, xmax), ylim=c(ymin, ymax),
         cex=0.1, xlab="", ylab="", xaxt="n", yaxt="n")
    par(new=TRUE)
  }
  
  # standard error
  # cis eQTL
  for( k in 1 : ncis ) {
    colcir = rgb(0, 0, 1-maxsnpCorr[k]);
    segments(bZX_tmp[k]-seZX_tmp[k], bZY_tmp[k], bZX_tmp[k]+seZX_tmp[k], bZY_tmp[k],
             col=colcir, lwd=0.5+maxsnpCorr[k])
    segments(bZX_tmp[k], bZY_tmp[k]-seZY_tmp[k], bZX_tmp[k], bZY_tmp[k]+seZY_tmp[k],
             col=colcir, lwd=0.5+maxsnpCorr[k])
  }
  
  # line
  colline = rgb(244/255,164/255,96/255,1)
  bXY = bZY_tmp[maxid]/bZX_tmp[maxid]
  abline(0, bXY, col=colline, lwd=2, lty=2)
  
  # plot effect size of the top SNP
  colbuf = "white"
  colcir = col_top
  cex=2.3
  par(new=TRUE)
  plot(bZX_tmp[maxid], bZY_tmp[maxid], pch=pch_top, col=colcir, bg=colbuf,
       bty="n", xlim=c(xmin, xmax), ylim=c(ymin, ymax),
       cex=cex, xlab="", ylab="", xaxt="n", yaxt="n")
  colbuf = col_top
  colcir = col_top
  cex = 1
  par(new=TRUE)
  plot(bZX_tmp[maxid], bZY_tmp[maxid], pch=pch_top, col=colcir, bg=colbuf,
       bty="n", xlim=c(xmin, xmax), ylim=c(ymin, ymax),
       cex=cex, xlab="", ylab="", xaxt="n", yaxt="n")
  
  # se of the top SNP
  colcir = rgb(1,0,0)
  segments(bZX_tmp[maxid]-seZX_tmp[maxid], bZY_tmp[maxid],
           bZX_tmp[maxid]+seZX_tmp[maxid], bZY_tmp[maxid],
           col=colcir, lwd=1.5)
  segments(bZX_tmp[maxid], bZY_tmp[maxid]-seZY_tmp[maxid],
           bZX_tmp[maxid], bZY_tmp[maxid]+seZY_tmp[maxid],
           col=colcir, lwd=1.5)
  
  # Plot the trans-eQTLs
  if(ntrans>0) {
    snplist_tmp = snplist[transIndx]
    bZX_tmp = bZX[transIndx]; seZX_tmp = seZX[transIndx]; zZX_tmp = bZX_tmp/seZX_tmp;
    bZY_tmp = bZY[transIndx]; seZY_tmp = seZY[transIndx]; zZY_tmp = bZY_tmp/seZY_tmp;
    par(new=TRUE)
    for( k in 1 : ntrans ) {
      # effect sizes
      colbuf = col_trans;
      colcir = col_trans;
      cex = 1
      plot(bZX_tmp[k], bZY_tmp[k], pch=pch_cis, col=colcir, bg=colbuf,
           bty="n", xlim=c(xmin, xmax), ylim=c(ymin, ymax),
           cex=cex, xlab="", ylab="", xaxt="n", yaxt="n")
      par(new=TRUE)
      plot(bZX_tmp[k], bZY_tmp[k], pch=20, col=colcir, bg=colbuf,
           bty="n", xlim=c(xmin, xmax), ylim=c(ymin, ymax),
           cex=0.1, xlab="", ylab="", xaxt="n", yaxt="n")
      par(new=TRUE)
    }
    # standard error
    # trans-eQTL
    for( k in 1 : ntrans ) {
      colcir = col_trans
      segments(bZX_tmp[k]-seZX_tmp[k], bZY_tmp[k], bZX_tmp[k]+seZX_tmp[k], bZY_tmp[k],
               col=colcir, lwd=1)
      segments(bZX_tmp[k], bZY_tmp[k]-seZY_tmp[k], bZX_tmp[k], bZY_tmp[k]+seZY_tmp[k],
               col=colcir, lwd=1)
    }
  }
  
  # plot the axis
  # x axis
  devbuf = (xmax - xmin)/5
  if(xmax!=0 & xmin!=0) {
    numbuf = min(abs(xmin), abs(xmax))
    if( devbuf > numbuf ) devbuf = numbuf
  }
  numbuf = as.numeric()
  if( xmin < 0 ) numbuf = c(numbuf, -seq(0, abs(xmin), devbuf))
  if( xmax > 0 ) numbuf = c(numbuf, seq(0, xmax, devbuf))
  axis(1, at=numbuf, labels=round(numbuf,2), las=1, cex.axis=axis)
  xmid = (xmax+xmin)/2
  mtext("eQTL effect sizes", side=1, at=xmid, line=3, cex=cex_coeff)
  # y axis
  devbuf = (ymax - ymin)/5
  if(ymax!=0 & ymin!=0) {
    numbuf = min(abs(ymin), abs(ymax))
    if( devbuf > numbuf ) devbuf = numbuf
  }
  numbuf = as.numeric()
  if( ymin < 0 ) numbuf = c(numbuf, -seq(0, abs(ymin), devbuf))
  if( ymax > 0 ) numbuf = c(numbuf, seq(0,ymax,devbuf))
  axis(2, at=numbuf, labels=round(numbuf,3), las=1, cex.axis=axis)
  ymid = (ymax + ymin)/2
  mtext("GWAS effect sizes", side=2, at=ymid, line=4.5, cex=cex_coeff)
  
  mainstr1 = trait_name
  mainstr2 = substitute(paste(probeid, " (", italic(gene), ")", sep=""),
                        list(probeid=as.character(data$probeID),
                             gene=as.character(GeneID)))
  mtext(mainstr1, side=3, at=xmin, adj=0, line=2.5, cex=cex_coeff)
  mtext(mainstr2, side=3, at=xmin, adj=0, line=0.5, cex=cex_coeff)
  # Plot legend
  lstr = c("top cis-eQTL", "cis-eQTL")
  col_led = c(col_top, col_cis); pch_led = c(pch_top, pch_cis)
  if(ntrans>0) {
    lstr=c(lstr, "trans-eQTL"); col_led = c(col_led, col_trans)
    pch_led = c(pch_led, pch_trans)
  }
  
  if(bXY>0) {
    legend("topleft", lstr, bty="n", border="white", pch=pch_led, col=col_led, pt.bg=col_led, cex=axis)
  } else {
    legend("topright", lstr, bty="n", border="white", pch=pch_led, col=col_led, pt.bg=col_led, cex=axis)
  }
  
  # add the scale bar
  par(mar=c(5,1,5,4.5))
  pal=colorRampPalette(c(rgb(0, 0, 1),  rgb(0, 0, 0)))
  breaks <- seq(min(snpCorr^2), max(snpCorr^2),length.out=2000)
  image.scale(snpCorr^2, col=pal(length(breaks)-1), breaks=breaks, horiz=FALSE, xlab="", yaxt="n")
  dvd = (max(snpCorr^2) - min(snpCorr^2))/5
  pos = seq(min(snpCorr^2), max(snpCorr^2), dvd)
  axis(4, at=pos, label=sprintf("%.2f", pos), las=2)
  mtext(expression(italic(r)^2), side=4, line=3.5, las=2 )
  dev.off()
})

for(i in 1:length(nameall))try({
  filename=nameall[i]   
  SMRData = ReadSMRData(paste0(filename,".txt",sep=""))
  data=SMRData; smr_thresh=0.05/7536; heidi_thresh=0.05; plotWindow=1000; max_anno_probe=16;smr_thresh_plot=T;anno_selfdef=FALSE;probeNEARBY=SMRData$SMR[,"V1"];
  tiff(paste0(filename,".tif",sep=""),width = 800, height = 800)
  cex_coeff=3/4 * pointsize/15;
  if(length(smr_thresh)==0){
    print("ERROR: please specify the threshold of SMR test!");
    quit();
  }
  if(length(heidi_thresh)==0){
    print("ERROR: please specify the threshold of HEIDI test!");
    quit();
  }
  if(length(plotWindow)==0){
    print("ERROR: please specify the plot window size!");
    quit();
  }
  if(length(which(is.na(data$SMR[,3])))>0)
  {
    print("ERROR: Some probes' physical positon is missing!");
    quit();
  }
  idx=match(data$probeID,data$SMR[,1]);
  if(length(idx)==0){
    print("ERROR: Plot file is not generated correctly, can't find target probe!");
    quit();
  }
  if(length(smr_thresh_plot)==0){
    smr_thresh_plot=smr_thresh;
  }
  cis_start=data$SMR[idx,3]-plotWindow*1000;
  if(cis_start<0) cis_start=0
  cis_end=data$SMR[idx,3]+plotWindow*1000;
  idx=which(data$SMR[,3]>=cis_start & data$SMR[,3]<=cis_end)
  data$SMR=data$SMR[idx,]
  idx=match(data$GWAS[,1],data$SNP[,1])
  tmpsnpbp=data$SNP[idx,3]
  idx=which(tmpsnpbp>=cis_start &tmpsnpbp<=cis_end)
  data$GWAS=data$GWAS[idx,]
  idx=match(data$eQTL[,2],data$SNP[,1])
  tmpsnpbp=data$SNP[idx,3]
  idx=which(tmpsnpbp>=cis_start &tmpsnpbp<=cis_end)
  data$eQTL=data$eQTL[idx,]
  
  if(!is.null(data$Gene))
  {
    idx=which(data$Gene[,2]>=cis_start & data$Gene[,3]<=cis_end )
    data$Gene=data$Gene[idx,]
  }
  
  #start to plot
  smrindx = which(data$SMR[,8] <= smr_thresh_plot)
  #heidiindx = which((data$SMR[,8] <= smr_thresh_plot) & (data$SMR[,9] >= heidi_thresh_plot))
  smrprobes = NULL; heidiprobes = NULL;
  if(length(smrindx)>0) { smrprobes =  as.character(data$SMR[smrindx,1]) }
  #if(length(heidiindx)>0) { heidiprobes = as.character(data$SMR[heidiindx,1]) }
  
  smrindx_bonferr = which(data$SMR[,8] <= smr_thresh)
  heidiindx_strengent = which((data$SMR[,9] >= heidi_thresh))
  smrprobes_red = NA; heidiprobes_solid = NA;
  if(length(smrindx_bonferr)>0) { smrprobes_red =  as.character(data$SMR[smrindx_bonferr,1]) }
  if(length(heidiindx_strengent)>0) { heidiprobes_solid = as.character(data$SMR[heidiindx_strengent,1]) }
  
  if(length(probeNEARBY)>0)
  {
    idx=match(probeNEARBY,data$SMR[,1])
    idxx=which(is.na(idx))
    if(length(idxx)>0)
    {
      for(ii in 1:length(idxx)) {
        print(paste("WARNING: cann't find probe ",probeNEARBY[idxx[ii]], " in plot region.",sep=""))
      }
      probeNEARBY=probeNEARBY[-idxx]
    }
    
  }
  probePLOT=smrprobes #draw the eQTL of all the probes that passed smr_thresh_plot
  probePLOT=unique(c(data$probeID,probePLOT,probeNEARBY)) # draw the target probe anyway
  nprobePLOT = length(probePLOT)
  
  idx=which(is.na(data$GWAS[,2]) | is.na(data$GWAS[,3]))
  if(length(idx)>0) data$GWAS=data$GWAS[-idx,]
  pZY=-log10(pchisq((data$GWAS[,2]/data$GWAS[,3])^2,1,lower.tail=F))
  
  idx=match(data$probeID,data$SMR[,1]);
  if(length(idx)>0){
    chrPLOT = data$SMR[idx,2]
  }else{
    print("ERROR: Plot file is not generated correctly, please report this bug!");
    quit();
  }
  idx=which(is.na(data$SMR[,8]) )
  if(length(idx)>0) {
    probeINFO=data$SMR[-idx,];
  }else{
    probeINFO=data$SMR;
  }
  idx=which(is.na(probeINFO[,5]) | is.na(probeINFO[,6]));
  idx2=which(is.na(probeINFO[,3]));
  if(length(intersect(idx,idx2))>0)
  {
    print("ERROR: Some probes' physical positon is missing!");
    quit();
  }
  probeINFO[idx,5]=probeINFO[idx,3]-7500;
  probeINFO[idx,6]=probeINFO[idx,3]+7500;
  probeINFO[,8]=-log10(probeINFO[,8]);
  probeINFO[,3]=probeINFO[,3]/1e6;
  probeINFO[,5]=probeINFO[,5]/1e6;
  probeINFO[,6]=probeINFO[,6]/1e6;
  pXY=probeINFO[,8];
  yMAX = ceiling(max(c(pZY, pXY), na.rm=T)) + 1;
  if(is.null(data$Gene))
  {
    glist=cbind(probeINFO[,2],probeINFO[,5:6],as.character(probeINFO[,4]),probeINFO[,7]);
  } else {
    glist=data$Gene;
    glist[,2]=glist[,2]/1e6;
    glist[,3]=glist[,3]/1e6;
  }
  colnames(glist)=c("CHR", "GENESTART",  "GENEEND",   "GENE", "ORIENTATION");
  idx=which(is.na(glist[,2]) | is.na(glist[,3]));
  if(length(idx>0)) glist=glist[-idx,];
  generow = GeneRowNum(glist);
  num_row = max(as.numeric(generow$ROW));
  offset_map = ceiling(yMAX);
  offset_probe = yMAX / 2.5;
  num_probe = nprobePLOT
  offset_eqtl = ceiling(yMAX / 2.5) + 0.5;
  dev_axis = 0.1*yMAX;
  if(dev_axis<1.5) dev_axis = 1.5;
  yaxis.min = -offset_map - offset_eqtl*num_probe - dev_axis*(num_probe+1);
  yaxis.max = yMAX + ceiling(offset_probe) + 1;
  # scales of x-axis
  idx=match(data$GWAS[,1],data$SNP[,1]);
  gwasBP = as.numeric(data$SNP[idx,3])/1e6;
  #min.pos = min(gwasBP);
  #max.pos = max(gwasBP);
  min.pos = cis_start/1e6
  max.pos = cis_end/1e6
  start = min(as.numeric(glist[,2]));
  end = max(as.numeric(glist[,3]));
  bp = c(min.pos, max.pos, start, end);
  xmin = min(bp, na.rm=T) - 0.001;  xmax = max(bp, na.rm=T) +0.001;
  xmax=xmax+(xmax-xmin)*0.1 #extend
  ylab = expression(paste("-", log[10], "(", italic(P), " GWAS or SMR)", sep=""));
  xlab = paste("Chromosome", chrPLOT, "Mb");
  # plot GWAS p value
  par(mar=c(5,5,3,2), xpd=TRUE)
  plot(gwasBP, pZY, yaxt="n", bty="n", ylim=c(yaxis.min,yaxis.max),
       ylab="", xlab=xlab, cex.lab=lab, cex.axis=axis,cex=0.6,
       xlim=c(xmin, xmax), pch=20, col="gray68");
  
  # y1 axis
  devbuf1 = yMAX/4
  axis(2, at=seq(0,yMAX,devbuf1), labels=round(seq(0,yMAX,devbuf1),0), las=1, cex.axis=axis);
  mtext(ylab, side=2, line=3, at=(yMAX*2/3), cex=cex_coeff);
  eqtl.lab = expression(paste("-", log[10], "(", italic(P), " eQTL)", sep=""));
  axis.start = 0; axis.down = offset_eqtl + dev_axis;
  for( k in 1 : nprobePLOT ) {
    axis.start = axis.start - axis.down
    eqtlinfobuf = data$eQTL[which(data$eQTL[,1]==probePLOT[k]),]
    if(dim(eqtlinfobuf)[1]==0) next;
    pvalbuf=-log10(pchisq((eqtlinfobuf[,3]/eqtlinfobuf[,4])^2,1,lower.tail=F));
    pvalbuf[which(is.infinite(pvalbuf))]=1e-300;
    if(length(which(smrprobes_red==probePLOT[k]))==0) {
      col_eqtl = "navy"
    } else col_eqtl = "maroon"
    eqtl.min = 0; eqtl.max = ceiling(max(pvalbuf))
    eqtl.max =ceiling(eqtl.max *1.25) #extend
    pvalbuf = pvalbuf/eqtl.max * offset_eqtl + axis.start
    idx=match(eqtlinfobuf[,2],data$SNP[,1]);
    eqtlbp = as.numeric(data$SNP[idx,3])/1e6;
    probegene = unique(as.character(data$SMR[which(data$SMR[,1]==probePLOT[k]),4]))
    par(new=TRUE)
    pchbuf = 4;
    #if(k%%2==0) pchbuf = 20;
    plot(eqtlbp, pvalbuf, yaxt="n", bty="n", ylim=c(yaxis.min,yaxis.max), xaxt="n",
         ylab="", xlab="", cex=0.8, pch=pchbuf, col=col_eqtl, xlim=c(xmin, xmax))
    # annotate the eQTLs
    text(xmin, axis.start+offset_eqtl-dev_axis/2 , label=substitute(paste(probeid, " (",italic(geneid), ")", sep=""),list(probeid=probePLOT[k], geneid=probegene)),col="black", cex=1, adj=0)
    # axis
    devbuf1 = offset_eqtl/3; devbuf2 = eqtl.max/3
    axis(2, at=seq(axis.start,(axis.start+offset_eqtl),devbuf1),
         labels=round(seq(0,eqtl.max,devbuf2),0),
         las=1, cex.axis=axis)
    # add separator line
    segments(xmin, axis.start+offset_eqtl+dev_axis/2, xmax, axis.start+offset_eqtl+dev_axis/2,
             col="dim grey", lty="24", lwd=1)
  }
  #ypos = (axis.start - dev_axis)/2
  ypos = (axis.start - dev_axis)*2/3
  mtext(eqtl.lab, side=2, at=ypos, line=3, cex=cex_coeff)
  
  # plot p value of bTG
  # all the probes
  num_gene = dim(generow)[1]
  dist = offset_map/num_row
  for( k in 1 : num_row ) {
    generowbuf = generow[which(as.numeric(generow[,5])==k),]
    xstart = as.numeric(generowbuf[,3])
    xend = as.numeric(generowbuf[,4])
    snbuf = which(xend-xstart< 1e-3)
    if(length(snbuf)>0) {
      xstart[snbuf] = xstart[snbuf] - 0.0025
      xend[snbuf] = xend[snbuf] + 0.0025
    }
    xcenter = (xstart+xend)/2
    xcenter = spread.labs(xcenter, mindiff=0.01, maxiter=1000, min = xmin, max = xmax)
    num_genebuf = dim(generowbuf)[1]
    for( l in 1 : num_genebuf ) {
      ofs=0.3
      if(l%%2==0) ofs=-0.8
      m = num_row - k
      ypos = m*dist + yaxis.min
      code = 1
      if(generowbuf[l,2]=="+") code = 2;
      arrows(xstart[l], ypos, xend[l], ypos, code=code, length=0.07, ylim=c(yaxis.min,yaxis.max),
             col=colors()[75], lwd=1)
      movebuf = as.numeric(generowbuf[l,6])*genemove
      text(xcenter[l]+movebuf, ypos,label=substitute(italic(genename), list(genename=as.character(generowbuf[l,1]))), pos=3, offset=ofs, col="black", cex=0.9)
    }
  }
  
  # plot the probes
  probeINFO=probeINFO[order(probeINFO[,8],decreasing = TRUE),];
  nprobeINFO=dim(probeINFO)[1];
  if(nprobeINFO>max_anno_probe){
    probeINFO=probeINFO[c(1:max_anno_probe),]
    nprobeINFO=dim(probeINFO)[1];
  }
  if(anno_selfdef) probeINFO=probeINFO[order(probeINFO[2],probeINFO[3]),] ####20170217
  xcenter = as.numeric(probeINFO[,3])
  xcbuf = xcenter
  ####20170217####
  if(anno_selfdef)
  {
    reginlength=(xmax-(xmax-xmin)*0.15)-xmin
    leftspot=xmin+reginlength/20
    rightspot=(xmax-(xmax-xmin)*0.15)-reginlength/20
    itvl=(rightspot-leftspot)/dim(probeINFO)[1]
    if(dim(probeINFO)[1]==1) {
      xcenter=as.numeric(probeINFO[,3])
    } else {
      xcenter=leftspot+itvl/2
      for( k in 2:dim(probeINFO)[1]) xcenter=c(xcenter,leftspot+k*itvl)
    }
    
  } else {
    xcenter = spread.labs(xcenter[1:nprobeINFO], mindiff=0.08, maxiter=1000, min = xmin, max = xmax-1)
  }
  # adjust the line position
  
  adjflag = rep(0, nprobeINFO)
  if(nprobeINFO>1) {
    dbuf = c(0, xcbuf[1:(nprobeINFO-1)])
    mflag = as.numeric(abs(xcbuf[1:(nprobeINFO)] - dbuf) < 0.01)
    adjflag = as.numeric( mflag | c(mflag[2:nprobeINFO],0) )
  }
  
  for( k in 1 : nprobeINFO)  {
    hitflag=FALSE
    if(length(which(heidiprobes_solid==probeINFO[k,1]))>0 & length(which(smrprobes_red==probeINFO[k,1]))>0) {
      hitflag=TRUE
      colplot = "maroon"; colfont=2; pchbuf=23;
    } else if(length(which(smrprobes_red==probeINFO[k,1]))>0) {
      colplot = "maroon"; colfont=2; pchbuf=5
      #} else if (length(which(heidiprobes_solid==probeINFO[k,1]))>0) {
      #hitflag=TRUE
      # colplot = "navy"; colfont=1; pchbuf=23
    } else {
      colplot = "navy"; colfont=1; pchbuf=5
    }
    if( as.numeric(probeINFO[k,8]) < 0 ) {
      colplot = "black"; colfont=1;
    }
    # plot p value of bxy
    plot_probe(probeINFO, k, colplot, xmin, xmax, yaxis.min, yaxis.max,pchbuf,hitflag)
    # annotate the probes
    if(k<=max_anno_probe)
    {
      ypos = 1.02*yMAX
      strbuf =
        text(xcenter[k], ypos,
             labels=substitute(paste(probeid, " (", italic(genename), ")", sep=""),
                               list(probeid=as.character(probeINFO[k,1]),
                                    genename=as.character(probeINFO[k,4]))),
             ylim=c(yaxis.min, yaxis.max),
             srt=30, col=colplot, font=colfont, cex=1, adj=0)
      # plot the lines
      # 1st step
      xstart = xcbuf[k]
      ystart = as.numeric(probeINFO[k,8]); yend = yMAX*(1-1/20);
      if( nprobeINFO > 1 ) {
        if(adjflag[k]==1) {
          xstart = (xcbuf[k] + xcenter[k])/2
          segments(xcbuf[k], ystart, xstart, ystart, col=colplot, lwd=axis, lty=3)
        }
      }
      segments(xstart, ystart, xstart, yend, col=colplot, lwd=axis, lty=3)
      # 2nd step
      xend = xcenter[k]; ystart = yMAX*(1-1/20); yend = yMAX*1.01;
      segments(xstart, ystart, xend, yend, col=colplot, lwd=axis, lty=3)
    }
  }
  # plot the threshold
  # SMR threshold
  ybuf = -log10(as.numeric(smr_thresh)); dev_anno = yMAX/9;
  strbuf = paste("pSMR = ",smr_thresh, sep="")
  segments(xmin, ybuf, xmax, ybuf, col="maroon", lty=2, lwd=1);
  text(xmax, ybuf+dev_anno, labels=strbuf, adj=1, col="maroon", cex=axis,font=3);
  dev.off()
})
#####################################MVMR#########################################################
exposure_dat_mv<-mv_extract_exposures(c("ukb-b-19732","ieu-b-4841","ebi-a-GCST001212","ebi-a-GCST005217",
                                        "ebi-a-GCST006368","ebi-a-GCST005186","ieu-a-1","ebi-a-GCST005179","ebi-a-GCST005185"))
outcome_dat_mv<-extract_outcome_data(exposure_dat_mv$SNP,"ebi-a-GCST006867")
mvdat<-mv_harmonise_data(exposure_dat_mv,outcome_dat_mv,harmonise_strictness = 2)
res <- mv_multiple(mvdat,intercept = T)
result<-res$result
result
mv_residual(mvdat)
mv_ivw(mvdat, pval_threshold = 1)

df <- cbind(mvdat[["outcome_beta" ]],
            mvdat[["exposure_beta"]][,1],
            mvdat[["exposure_beta"]][,2],
            mvdat[["exposure_beta"]][,3],
            mvdat[["exposure_beta"]][,4],
            mvdat[["exposure_beta"]][,5],
            mvdat[["exposure_beta"]][,6],
            mvdat[["exposure_beta"]][,7],
            mvdat[["exposure_beta"]][,8],
            mvdat[["exposure_beta"]][,9],
            mvdat[["exposure_se"  ]][,1],
            mvdat[["exposure_se"  ]][,2],
            mvdat[["exposure_se"  ]][,3],
            mvdat[["exposure_se"  ]][,4],
            mvdat[["exposure_se"  ]][,5],
            mvdat[["exposure_se"  ]][,6],
            mvdat[["exposure_se"  ]][,7],
            mvdat[["exposure_se"  ]][,8],
            mvdat[["exposure_se"  ]][,9],
            mvdat[["outcome_se"   ]])
df <-data.frame(df)
library(rlang)
df <- df %>% set_names("outcome_beta"  
                       ,"exposure_beta1"
                       ,"exposure_beta2"
                       ,"exposure_beta3"
                       ,"exposure_beta4"
                       ,"exposure_beta5"
                       ,"exposure_beta6"
                       ,"exposure_beta7"
                       ,"exposure_beta8"
                       ,"exposure_beta9"
                       ,"exposure_se1"  
                       ,"exposure_se2"  
                       ,"exposure_se3" 
                       ,"exposure_se4"
                       ,"exposure_se5"
                       ,"exposure_se6"
                       ,"exposure_se7"
                       ,"exposure_se8"
                       ,"exposure_se9"
                       ,"outcome_se")
devtools::install_github("rondolab/MR-PRESSO")
library(MRPRESSO)
presso <- mr_presso(BetaOutcome = "outcome_beta",
                    BetaExposure = c("exposure_beta1"
                                     ,"exposure_beta2"
                                     ,"exposure_beta3"
                                     ,"exposure_beta4"
                                     ,"exposure_beta5"
                                     ,"exposure_beta6"
                                     ,"exposure_beta7"
                                     ,"exposure_beta8"
                                     ,"exposure_beta9"), 
                    SdOutcome ="outcome_se", 
                    SdExposure = c("exposure_se1"  
                                   ,"exposure_se2"  
                                   ,"exposure_se3"
                                   ,"exposure_se4"
                                   ,"exposure_se5"
                                   ,"exposure_se6"
                                   ,"exposure_se7"
                                   ,"exposure_se8"
                                   ,"exposure_se9"),
                    OUTLIERtest = TRUE, 
                    DISTORTIONtest = TRUE, 
                    data = df,
                    NbDistribution = 300, 
                    SignifThreshold = 0.05)
MRMVInputObject <- mr_mvinput(bx = as.matrix(df[,2:10]),
                              bxse = as.matrix(df[,11:19]),
                              by = df$outcome_beta, 
                              byse = df$outcome_se)

MRMVInputObject
mr_mvivw <- mr_mvivw(MRMVInputObject, 
                     model = "default",
                     correl = FALSE,
                     distribution = "normal",
                     alpha = 0.05)

MRMVObject
#egger方法
mr_mvegger<-mr_mvegger(
  MRMVInputObject,
  orientate = 1,
  correl = FALSE,
  distribution = "normal",
  alpha = 0.05)

MRMVObject
#median
MRMVObject<-mr_mvmedian(
  MRMVInputObject,
  distribution = "normal",
  alpha = 0.05,
  iterations = 1000,
  seed = 314159265
)

MRMVObject
result1 <- presso$`Main MR results`[10:18,c(1,2,3,4,6)]
result2 <- cbind(mr_mvivw@Model,mr_mvivw@Estimate,mr_mvivw@StdError,mr_mvivw@Pvalue)
result3 <- cbind(mr_mvegger@Model,mr_mvegger@Estimate,mr_mvegger@StdError.Est,mr_mvegger@Pvalue.Est)
result2 <- as.data.frame(result2)
result3 <- as.data.frame(result3)
result1$Exposure <- c("Proinsulin levels","HOMA-IR","Fasting blood insulin","Fasting blood glucose",
                      "Insulin levels adjusted for BMI","Body mass index","Adiponectin","HbA1c","Hypothyroidism")
result2$Exposure <- c("Proinsulin levels","HOMA-IR","Fasting blood insulin","Fasting blood glucose",
                      "Insulin levels adjusted for BMI","Body mass index","Adiponectin","HbA1c","Hypothyroidism")
result3$Exposure <- c("Proinsulin levels","HOMA-IR","Fasting blood insulin","Fasting blood glucose",
                      "Insulin levels adjusted for BMI","Body mass index","Adiponectin","HbA1c","Hypothyroidism")
colnames(result2)<-c("MR Analysis","Causal Estimate","Sd","P-value","Exposure")
colnames(result3)<-c("MR Analysis","Causal Estimate","Sd","P-value","Exposure")
result<-rbind(result1,result2,result3)
result$`Causal Estimate`<-as.numeric(result$`Causal Estimate`)
result$Sd<-as.numeric(result$Sd)
result$`P-value`<-as.numeric(result$`P-value`)
result$OR<-exp(result$`Causal Estimate`)
result$CL<-exp(result$`Causal Estimate`-1.96*result$Sd)
result$CU<-exp(result$`Causal Estimate`+1.96*result$Sd)
result$`OR(95%CI)`<-paste(sprintf("%0.2f", round(result$OR, digits = 2))," (",sprintf("%0.2f", round(result$CL, digits = 2)),", ",
                          sprintf("%0.2f", round(result$CU, digits = 2)),")",sep="")
result$`P-value`<-signif(result$`P-value`, 3)
write.table(result,"F:\\孟德尔随机化课题\\结果\\diabetes\\mvmr.csv",sep=",")

result <- presso$`Main MR results`[10:18,]
result$Exposure <- c("Proinsulin levels","HOMA-IR","Fasting blood insulin","Fasting blood glucose",
                     "Insulin levels adjusted for BMI","Body mass index","Adiponectin","HbA1c","Hypothyroidism")

result$OR<-exp(result$`Causal Estimate`)
result$CL<-exp(result$`Causal Estimate`-1.96*result$Sd)
result$CU<-exp(result$`Causal Estimate`+1.96*result$Sd)
result$`OR(95%CI)`<-paste(sprintf("%0.2f", round(result$OR, digits = 2))," (",sprintf("%0.2f", round(result$CL, digits = 2)),", ",
                          sprintf("%0.2f", round(result$CU, digits = 2)),")",sep="")
result$` `<- paste(rep(" ", nrow(result)), collapse = " ") 
result$`P-value`<-signif(result$`P-value`, 3)
library(forestploter)
library(forestplot)
library(gtable)
tm <- forest_theme(base_size = 12,  #文本的大小  
                   # Confidence interval point shape, line type/color/width  
                   ci_pch = 21,   #可信区间点的形状  
                   ci_col = "grey20",    #CI的颜色  
                   ci_fill = "blue",     #ci颜色填充  
                   ci_alpha = 1,        #ci透明度  
                   ci_lty = 1,            #CI的线型  
                   ci_lwd = 1.8,          #CI的线宽  
                   ci_Theight = 0.2, # Set an T end at the end of CI  ci的高度，默认是NULL  
                   # Reference line width/type/color   参考线默认的参数，中间的竖的虚线  
                   refline_lwd = 1,       #中间的竖的虚线  
                   refline_lty = "dashed",  
                   refline_col = "grey20",  
                   # Vertical line width/type/color  垂直线宽/类型/颜色   可以添加一条额外的垂直线，如果没有就不显示  
                   vertline_lwd = 1,              #可以添加一条额外的垂直线，如果没有就不显示  
                   vertline_lty = "dashed",  
                   vertline_col = "grey20",  
                   # Change summary color for filling and borders   更改填充和边框的摘要颜色  
                   summary_fill = "yellow",       #汇总部分大菱形的颜色  
                   summary_col = "#4575b4",  
                   # Footnote font size/face/color  脚注字体大小/字体/颜色  
                   footnote_cex = 0.6,  
                   footnote_fontface = "italic",  
                   footnote_col = "red")  
plot<- forest(result[,c(1,10,11,6)],  
              est = result$OR,       #效应值  
              lower = result$CL,     #可信区间下限  
              upper = result$CU,      #可信区间上限  
              sizes = result$Sd,  
              ci_column = 3,   #在那一列画森林图，要选空的那一列  
              ref_line = 1,  
              arrow_lab = c("Protective", "Risk"),  
              xlim = c(0, 5),  
              ticks_at = c(0, 1, 2, 5),theme = tm)
add_underline(plot, row = NULL, col = NULL, part = "header")

################PWAS###########################
library(data.table)
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_MTAG.txt',header = T)
colnames(df1) = c("SNP","CHR","BP","A1","A2","Freq","Z","P","N")
df1$CHR <- as.numeric(df1$CHR)
df1<-na.omit(df1)
fwrite(df1,'/data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt', row.names = F, quote = F, sep=" ")
df1 = fread('/data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_MTAG.txt',header = T)
colnames(df1) = c("SNP","CHR","BP","A1","A2","Freq","Z","P","N")
df1$CHR <- as.numeric(df1$CHR)
df1<-na.omit(df1)
fwrite(df1,'/data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt', row.names = F, quote = F, sep=" ")

cd /data/huanghui/gwas_py/coloc_code/PWAS
CHR=22
until [ $CHR -lt 1 ]
do
Rscript ./scripts/PWAS.assoc_test.R \
--sumstats /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt \
--weights ./PWAS_EA/Plasma_Protein_EA_hg19.pos \
--weights_dir ./PWAS_EA/Plasma_Protein_weights_EA/ \
--ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. \
--chr ${CHR} \
--force_model enet \
--out ./Results/Example_PWAS_by_chr/chr${CHR}.out
let CHR-=1
done

conflicts_prefer(base::rbind)
setwd("/data/huanghui/gwas_py/coloc_code/PWAS/")
library(dplyr)
library(readr)
results <- tibble()
for (chr in 1:22) {
  results <- rbind(results, read_tsv(paste0("./Results/Example_PWAS_by_chr/chr", chr, ".out")))
  # if(chr==6){
  #   results <- rbind(results, read_tsv(paste0("./Results/Example_PWAS_by_chr/chr6.out.MHC")))
  # }
}
write_tsv(results, "./Results/Example_PWAS_by_chr/PWAS_ukb-b-19732.out")

CHR=22
until [ $CHR -lt 1 ]
do
Rscript ./scripts/PWAS.assoc_test.R \
--sumstats /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt \
--weights ./PWAS_EA/Plasma_Protein_EA_hg19.pos \
--weights_dir ./PWAS_EA/Plasma_Protein_weights_EA/ \
--ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. \
--chr ${CHR} \
--force_model enet \
--out ./Results/Example_PWAS_by_chr/chr${CHR}.out
let CHR-=1
done

conflicts_prefer(base::rbind)
setwd("/data/huanghui/gwas_py/coloc_code/PWAS/")
library(dplyr)
library(readr)
results <- tibble()
for (chr in 1:22) {
  results <- rbind(results, read_tsv(paste0("./Results/Example_PWAS_by_chr/chr", chr, ".out")))
  # if(chr==6){
  #   results <- rbind(results, read_tsv(paste0("./Results/Example_PWAS_by_chr/chr6.out.MHC")))
  # }
}

write_tsv(results, "./Results/Example_PWAS_by_chr/PWAS_ebi-a-GCST006867.out")

result1 <- read_tsv("./Results/Example_PWAS_by_chr/PWAS_ebi-a-GCST006867.out")
result1$variable<-"Type 2 diabetes"
result2 <- read_tsv("./Results/Example_PWAS_by_chr/PWAS_ukb-b-19732.out")
result2$variable<-"Hypothyroidism"
result<-rbind(result1,result2)
result<-result[!is.na(result$PWAS.P),]
result<-result[result$PWAS.P<=0.05/1057,]
write.table(result, "/data/huanghui/mr/reproductive/thyroid-T2D/PWAS_t2d.csv",sep=",",quote = F,col.names = T,row.names = F)
#HSPA1A 6 ENSG00000204389 TIMP4 3 ENSG00000157150
################TWAS###########################
setwd("/data/huanghui/gwas_py/coloc_code/TWAS/GTExv7/WEIGHTS")  
list<-list.files("/data/huanghui/gwas_py/coloc_code/TWAS/GTExv7")
result<- "cd /data/huanghui/gwas_py/coloc_code/TWAS/GTExv7"
for(i in 1:length(list)){
  code<-paste0("tar jxvf ",list[i])
  result<-rbind(result,code)
}
write.table(result, "code.txt",sep=" ",quote = F,col.names = F,row.names = F)


list<-fread("/data/huanghui/gwas_py/coloc_code/PWAS/GTEx_V7_list/GTEx_V7_tissue_list.txt",header=F)
code<-NULL
for(i in 1:nrow(list))try({
a<-paste0(
"CHR=22 \
until [ $CHR -lt 1 ] \
do \
Rscript ./scripts/PWAS.assoc_test.R \\
--sumstats /data/huanghui/mr/reproductive/thyroid-T2D/ukb-b-19732_hess.txt \\
--weights /data/huanghui/gwas_py/coloc_code/TWAS/GTExv7/WEIGHTS/",list[i],".pos \\
--weights_dir /data/huanghui/gwas_py/coloc_code/TWAS/GTExv7/WEIGHTS/ \\
--ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. \\
--chr ${CHR} \\
--force_model enet \\
--out ./Results/TWAS.out/ukb-b-19732_",list[i],"_chr${CHR}.out \
let CHR-=1 \
done \
CHR=22 \
until [ $CHR -lt 1 ] \
do \
Rscript ./scripts/PWAS.assoc_test.R \\
--sumstats /data/huanghui/mr/reproductive/thyroid-T2D/ebi-a-GCST006867_hess.txt \\
--weights /data/huanghui/gwas_py/coloc_code/TWAS/GTExv7/WEIGHTS/",list[i],".pos \\
--weights_dir /data/huanghui/gwas_py/coloc_code/TWAS/GTExv7/WEIGHTS/ \\
--ref_ld_chr /data/huanghui/gwas_py/coloc_code/TWAS/LDREF/1000G.EUR. \\
--chr ${CHR} \\
--force_model enet \\
--out ./Results/TWAS.out/ebi-a-GCST006867_",list[i],"_chr${CHR}.out \
let CHR-=1 \
done")
code<-rbind(code,a)
})
writeLines(code, paste0("ALL.sh"))


conflicts_prefer(base::rbind)
conflicts_prefer(base::cbind)
setwd("/data/huanghui/gwas_py/coloc_code/PWAS/")
library(dplyr)
library(readr)
for (i in 1:nrow(list))try({
  results <- tibble()
for (chr in 1:22) {
  results <- rbind(results, read_tsv(paste0("./Results/TWAS.out/ukb-b-19732_",list[i],"_chr", chr, ".out")))
  # if(chr==6){
  #   results <- rbind(results, read_tsv(paste0("./Results/TWAS.out/ukb-b-19732_",list[i],"_chr6.out.MHC")))
  # }
}
  colnames(results)=c("PANEL","FILE","ID","CHR","P0","P1","HSQ","BEST.GWAS.ID","BEST.GWAS.Z","EQTL.ID","EQTL.R2",
                      "EQTL.Z","EQTL.GWAS.Z","NSNP","NWGT","MODEL","MODELCV.R2","MODELCV.PV","TWAS.Z","TWAS.P")
  write_tsv(results, paste0("./Results/TWAS.out/TWAS_ukb-b-19732/",list[i],".out"))
})

conflicts_prefer(base::rbind)
conflicts_prefer(base::cbind)
setwd("/data/huanghui/gwas_py/coloc_code/PWAS/")
library(dplyr)
library(readr)
for (i in 1:nrow(list))try({
  results <- tibble()
  for (chr in 1:22) try({
    results <- rbind(results, read_tsv(paste0("./Results/TWAS.out/ebi-a-GCST006867_",list[i],"_chr", chr, ".out")))
    # if(chr==6){
    #   results <- rbind(results, read_tsv(paste0("./Results/TWAS.out/ukb-b-19732_",list[i],"_chr6.out.MHC")))
    # }
  })
  colnames(results)=c("PANEL","FILE","ID","CHR","P0","P1","HSQ","BEST.GWAS.ID","BEST.GWAS.Z","EQTL.ID","EQTL.R2",
                      "EQTL.Z","EQTL.GWAS.Z","NSNP","NWGT","MODEL","MODELCV.R2","MODELCV.PV","TWAS.Z","TWAS.P")
  write_tsv(results, paste0("./Results/TWAS.out/TWAS_ebi-a-GCST006867/",list[i],".out"))
})

setwd("/data/huanghui/gwas_py/coloc_code/PWAS/Results/TWAS.out/TWAS_ukb-b-19732/")
library(dplyr)
library(readr)
results <- NULL
for (i in 1:nrow(list))try({
  result <- read_tsv(paste0(list[i],".out"))
  result$tissue <- list[i]
  results <- rbind(results,result)
})
results <- results[results$TWAS.P<=2.1e-07 & !is.na(results$TWAS.Z),]
write_tsv(results[,1:20], "/data/huanghui/mr/reproductive/thyroid-T2D/TWAS_H.txt")

setwd("/data/huanghui/gwas_py/coloc_code/PWAS/Results/TWAS.out/TWAS_ebi-a-GCST006867/")
library(dplyr)
library(readr)
results <- NULL
for (i in 1:nrow(list))try({
  result <- read_tsv(paste0(list[i],".out"))
  result$tissue <- list[i]
  results <- rbind(results,result)
})
results <- results[results$TWAS.P<=2.1e-07 & !is.na(results$TWAS.Z),]
write_tsv(results[,1:20], "/data/huanghui/mr/reproductive/thyroid-T2D/TWAS_T.txt")


cd /data/huanghui/gwas_py/coloc_code/PWAS
Rscript ./scripts/PWAS.conditional.R \
--PWAS ./Results/Example_PWAS_by_chr/PWAS_ebi-a-GCST006867.out \
--TWAS ./Results/TWAS.out/TWAS_ebi-a-GCST006867/ \
--tissue_list ./GTEx_V7_list/GTEx_V7_tissue_list.txt \
--imputed_P ./PWAS_EA/1000G_imputed_EA/1000G_imputed_Plasma_Protein.txt \
--imputed_T ./PWAS_EA/1000G_imputed_EA/1000G_imputed_FUSION/ \
--out ./Results/ConditionalAnalysis/ebi-a-GCST006867/


cd /data/huanghui/gwas_py/coloc_code/PWAS
Rscript ./scripts/PWAS.conditional.R \
--PWAS ./Results/Example_PWAS_by_chr/PWAS_ukb-b-19732.out \
--TWAS ./Results/TWAS.out/TWAS_ukb-b-19732/ \
--tissue_list ./GTEx_V7_list/GTEx_V7_tissue_list.txt \
--imputed_P ./PWAS_EA/1000G_imputed_EA/1000G_imputed_Plasma_Protein.txt \
--imputed_T ./PWAS_EA/1000G_imputed_EA/1000G_imputed_FUSION/ \
--out ./Results/ConditionalAnalysis/ukb-b-19732/

setwd("/data/huanghui/gwas_py/coloc_code/PWAS/Results/ConditionalAnalysis/ukb-b-19732/Table/")
library(dplyr)
library(readr)
results <- NULL
for (i in 1:nrow(list))try({
  result <- read_tsv(paste0(list[i],".txt"))
  result$tissue <- list[i]
  results <- rbind(results,result)
})
results$tissue<-results$tissue$V1
write_tsv(results, "/data/huanghui/mr/reproductive/thyroid-T2D/condition_H.txt")

setwd("/data/huanghui/gwas_py/coloc_code/PWAS/Results/ConditionalAnalysis/ebi-a-GCST006867/Table/")
library(dplyr)
library(readr)
results <- NULL
for (i in 1:nrow(list))try({
  result <- read_tsv(paste0(list[i],".txt"))
  result$tissue <- list[i]
  results <- rbind(results,result)
})
results$tissue<-results$tissue$V1
write_tsv(results, "/data/huanghui/mr/reproductive/thyroid-T2D/condition_T.txt")

################ Fig 4 ##############
# Urate (panel a)
disease <- "Hypothyroidism"
#####################
## data preparation
dat.pwas <- read_tsv(paste0("/data/huanghui/gwas_py/coloc_code/PWAS/Results/Example_PWAS_by_chr/PWAS_ukb-b-19732.out"))
dat.pwas <- dat.pwas[!(is.na(dat.pwas$PWAS.P)),]
dat.pwas <- dat.pwas[!(is.na(dat.pwas$P0)),]
dat.pwas <- dat.pwas
dat.pwas <- dat.pwas[,c("ID","CHR","P0","PWAS.P")]
colnames(dat.pwas) <- c("ID","CHR","BP","P")
dat.pwas$tissue <- rep("Plasma",nrow(dat.pwas))
dat.pwas <- dat.pwas[!(is.na(dat.pwas$P)),]
conflicts_prefer(base::rbind)
library(dplyr)
tissue_list <- readLines("/data/huanghui/gwas_py/coloc_code/PWAS/GTEx_V7_list/GTEx_V7_tissue_list.txt")
res <- tibble()
for(tissue in tissue_list){
  dat.twas <- read_tsv(paste0("/data/huanghui/gwas_py/coloc_code/PWAS/Results/TWAS.out/TWAS_ukb-b-19732/", tissue, ".out"))
  dat.twas <- dat.twas[!(is.na(dat.twas$TWAS.P)),]
  dat.twas$tissue <- rep(tissue,nrow(dat.twas))
  res <- rbind(res,dat.twas)
}

dat.twas <- res[,c("ID","CHR","P0","TWAS.P","tissue")]
colnames(dat.twas) <- c("ID","CHR","BP","P","tissue")
dat.twas <- dat.twas[!(is.na(dat.twas$P)),]
dat_all <- rbind(dat.pwas, dat.twas)

nCHR <- length(unique(dat_all$CHR))
dat_all$BPcum <- NA
s <- 0
nbp <- c()
for (i in unique(dat_all$CHR)){
  nbp[i] <- max(dat_all[dat_all$CHR == i,]$BP)
  dat_all$BPcum[dat_all$CHR == i] <- dat_all$BP[dat_all$CHR == i] + s
  s <- s + nbp[i]
}
dat_all$disease <- disease
dat_all_disease <- dat_all
###############################################################
###############################################################
###############################################################

# Gout (panel b)
disease <- "T2D"
#####################
## data preparation
dat.pwas <- read_tsv(paste0("/data/huanghui/gwas_py/coloc_code/PWAS/Results/Example_PWAS_by_chr/PWAS_ebi-a-GCST006867.out"))
dat.pwas <- dat.pwas[!(is.na(dat.pwas$PWAS.P)),]
dat.pwas <- dat.pwas[!(is.na(dat.pwas$P0)),]
dat.pwas <- dat.pwas
dat.pwas <- dat.pwas[,c("ID","CHR","P0","PWAS.P")]
colnames(dat.pwas) <- c("ID","CHR","BP","P")
dat.pwas$tissue <- rep("Plasma",nrow(dat.pwas))
dat.pwas <- dat.pwas[!(is.na(dat.pwas$P)),]

library(dplyr)
tissue_list <- readLines("/data/huanghui/gwas_py/coloc_code/PWAS/GTEx_V7_list/GTEx_V7_tissue_list.txt")
res <- tibble()
for(tissue in tissue_list){
  dat.twas <- read_tsv(paste0("/data/huanghui/gwas_py/coloc_code/PWAS/Results/TWAS.out/TWAS_ebi-a-GCST006867/", tissue, ".out"))
  dat.twas <- dat.twas[!(is.na(dat.twas$TWAS.P)),]
  dat.twas$tissue <- rep(tissue,nrow(dat.twas))
  res <- rbind(res,dat.twas)
}

dat.twas <- res[,c("ID","CHR","P0","TWAS.P","tissue")]
colnames(dat.twas) <- c("ID","CHR","BP","P","tissue")
dat.twas <- dat.twas[!(is.na(dat.twas$P)),]
dat_all <- rbind(dat.pwas, dat.twas)

nCHR <- length(unique(dat_all$CHR))
dat_all$BPcum <- NA
s <- 0
nbp <- c()
for (i in unique(dat_all$CHR)){
  nbp[i] <- max(dat_all[dat_all$CHR == i,]$BP)
  dat_all$BPcum[dat_all$CHR == i] <- dat_all$BP[dat_all$CHR == i] + s
  s <- s + nbp[i]
}
dat_all$disease <- disease

dat_all_disease <- rbind(dat_all_disease, dat_all)


## Fig 4

library(readr)
library(ggplot2)
library(ggpubr)
library(latex2exp)
#dat_all_disease <- read_tsv("Fig4.txt")
thres <- 0.05
My_Theme = theme(
  panel.background = element_blank(), 
  title = element_text(size = 7),
  text = element_text(size = 6)
  # axis.title.x = element_text(size = 10),
  # axis.text.x = element_text(size = 8),
  # axis.title.y = element_text(size = 10),
  # axis.text.y = element_text(size = 8),
  # legend.title = element_text(size = 10)
  # legend.text = element_text(size = 8)
)

###############################################################
###############################################################
###############################################################

# Urate (panel a)

disease <- "Hypothyroidism"

dat_all <- dat_all_disease[dat_all_disease$disease==disease,]

nCHR <- length(unique(dat_all$CHR))

axis.set <- dat_all %>% 
  group_by(CHR) %>% 
  summarize(center = (max(BPcum) + min(BPcum)) / 2)

#####################
## PWAS

dat <- dat_all[dat_all$tissue=="Plasma",]
p.pwas <- 3.7*10^(-5)

label <- c("FCRL3","AKR7A2","FAIM3","TIMP4","TLR3","DAPP1","IL7R","HAVCR2","MICA","RNASET2","TAPBP","CTSB","APOA4","ERBB3",
           "AGRP","STAT3","IRF3","IL2RB")
labels_df.pwas <- data.frame(label=label,
                             logP=-log10(dat$P[match(label,dat$ID)]),
                             BPcum=dat$BPcum[match(label,dat$ID)],
                             CHR=dat$CHR[match(label,dat$ID)])
labels_df.pwas <- labels_df.pwas[order(labels_df.pwas$BPcum),]

manhplot.pwas <- ggplot(dat, aes(x = BPcum, y = -log10(P), 
                                 color = as.factor(CHR), size = -log10(P))) +
  geom_point(alpha = 0.8, size=0.8) + 
  scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center,
                     limits = c(min(dat_all$BPcum),max(dat_all$BPcum))) +
  scale_y_continuous(expand = c(0,0), limits = c(0, 45 )) +
  scale_color_manual(values = rep(c("#4292c6", "#08306b"), nCHR)) +
  scale_size_continuous(range = c(0.5,3)) +
  geom_hline(yintercept = -log10(p.pwas),
             linetype='dashed', col="black", size=0.3) +
  guides(color = F) + 
  labs(x = NULL, 
       title = NULL) + 
  ylab( TeX("$-log_{10}(p)$") )+
  theme_minimal() +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 0, size = 5, vjust = 0.5),
    axis.text.y = element_text(angle = 0, size = 6, vjust = 0.5),
    axis.title = element_text(size=7),
    plot.title = element_text(size = 7, face = "bold"),
    plot.subtitle = element_text(size = 7)
  ) + 
  ggrepel::geom_label_repel(data = labels_df.pwas,
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            #ylim = c(5, 30),
                            nudge_y=0.2,
                            direction = "y",
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  ggrepel::geom_label_repel(data = labels_df.pwas[7,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            direction = "y",
                            ylim = c(20, 30),
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5)+
  ggrepel::geom_label_repel(data = labels_df.pwas[c(5,6,8:10),],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            ylim = c(6, 25),
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5)+
  My_Theme

ggsave(filename=paste0("Figure-TWAS.pdf"),
       plot=manhplot.pwas, device="pdf",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
ggsave(filename=paste0("Figure-TWAS.tif"),
       plot=manhplot.pwas, device="tiff",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
#####################
## TWAS

dat <- dat_all[dat_all$tissue!="Plasma",]
p.twas <- 2.1*10^(-7)

m <- rep(F,nrow(dat))
pos <- labels_df.pwas$BPcum
J <- length(pos)
for (i in 1:nrow(dat)) {
  j = 0
  while ( !(m[i]) & (j<J) ) {
    j=j+1
    if( abs(pos[j] - dat$BPcum[i]) < 500000)
      m[i] <- T
  }
}

gtex.colors <- read.table("/data/huanghui/mr/pregnancy/GDM-CVD/cross-trait/GTExColors.txt", 
                          sep = '\t', comment.char = '', stringsAsFactors = F)
a <- unlist(lapply(strsplit(dat$tissue, "_|-"), FUN = function(x){paste(x, collapse = "")}))
b <- unlist(lapply(strsplit(gtex.colors$V1, "-|\\(|\\)| "), FUN = function(x){paste(x, collapse = "")}))
dat$tissue <- gtex.colors$V1[match(a, b)]
dat$ID <- paste0(dat$ID,"\n(",dat$tissue,")")

myColors <- gtex.colors$V2
names(myColors) <- gtex.colors$V1

dat$tissue[!m & (dat$CHR %in% ((1:11)*2))] <- "black"
dat$tissue[!m & (dat$CHR %in% ((1:11)*2-1))] <- "grey"
myColors <- c(myColors,"#252525","#969696")
names(myColors)[length(myColors)-1] <- "black"
names(myColors)[length(myColors)] <- "grey"

dat$point_alpha <- 0
dat$point_alpha[m] <- 1

labels_df.twas <- tibble()
for (j in 1:J) {
  tmp <- dat[(dat$BPcum < pos[j] + 500000) & (dat$BPcum > pos[j] - 500000),]
  labels_df.twas <- rbind(labels_df.twas,tmp[which.min(tmp$P),])
}

labels_df.twas <- data.frame(label=labels_df.twas$ID,
                             logP=-log10(labels_df.twas$P),
                             BPcum=labels_df.twas$BPcum,
                             CHR=labels_df.twas$CHR)
labels_df.twas <- labels_df.twas[order(labels_df.twas$BPcum),]

dat <- rbind(dat[!m,],dat[m,])
dat <- dat[dat$P>10^(-195),]

set.seed(20221)
tmp1 <- which( (dat$tissue %in% c("grey","black")) & (dat$P > thres) )
tmp1 <- sample(tmp1, 10000)
tmp2 <- which(dat$P <= thres)
tmp3 <- which(!(dat$tissue %in% c("grey","black")))
dat <- dat[c(tmp1, tmp2, tmp3),]

manhplot.twas <- ggplot(dat, aes(x = BPcum, y = -log10(P), 
                                 color = as.factor(tissue), size = -log10(P))) +
  geom_point(aes(alpha = point_alpha), size=0.8) + 
  scale_alpha_continuous(range = c(0.3, 1)) +
  scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center,
                     limits = c(min(dat_all$BPcum),max(dat_all$BPcum))) +
  scale_y_reverse(limits=c(195, NA), expand=c(0,0))+
  scale_color_manual(name = "gtex.colors", values = myColors)+
  scale_size_continuous(range = c(0.5,3)) +
  geom_hline(yintercept = -log10(p.twas),
             linetype='dashed', col="black", size=0.3) +
  guides(color = F, alpha = F) + 
  labs(x = NULL, 
       title = NULL) + 
  ylab( TeX("$-log_{10}(p)$") )+
  theme_minimal() +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(angle = 0, size = 6, vjust = 0.5),
    axis.title = element_text(size=7),
    plot.title = element_text(size = 7, face = "bold"),
    plot.subtitle = element_text(size = 7)
  )+
  ggrepel::geom_label_repel(data = labels_df.twas,
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            nudge_x = -0.5*10^8,
                            nudge_y = -38,
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  ggrepel::geom_label_repel(data = labels_df.twas[2,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            ylim = c( -300,-60),
                            direction="y",
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  ggrepel::geom_label_repel(data = labels_df.twas[3,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            nudge_y = -50,
                            ylim = c( -205,-50),
                            xlim = c(labels_df.twas$BPcum[1], labels_df.twas$BPcum[4]+10^8),
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  ggrepel::geom_label_repel(data = labels_df.twas[4,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            nudge_y = -50,
                            ylim = c( -100,NA),
                            direction="y",
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  ggrepel::geom_label_repel(data = labels_df.twas[5:6,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            ylim = c( -300,-20),
                            xlim = c(labels_df.twas$BPcum[4]+0.3*10^8, labels_df.twas$BPcum[7]+0.3*10^8),
                            min.segment.length = 0, force = 2,
                            box.padding = 0.8) +
  ggrepel::geom_label_repel(data = labels_df.twas[7:10,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            nudge_y = -30,
                            nudge_x = 1.2*10^8,
                            xlim = c(labels_df.twas$BPcum[7]-0.3*10^8, labels_df.twas$BPcum[10]+5*10^8),
                            min.segment.length = 0, force = 2,
                            box.padding = 0.8) +
  My_Theme


p1 <- cowplot::plot_grid(manhplot.pwas, manhplot.twas, ncol=1, align="v")
ggsave(filename=paste0("Figure-TWAS1.tiff"),
       plot=manhplot.twas, device="tiff",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
library("svglite")
ggsave(filename=paste0("Figure-TWAS2.tiff"),
       plot=p1, device="tiff",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=600)

ggsave(filename=paste0("Figure-TWAS1.pdf"),
       plot=manhplot.twas, device="pdf",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
ggsave(filename=paste0("Figure-TWAS2.pdf"),
       plot=p1, device="pdf",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
###############################################################
###############################################################
###############################################################

# Gout (panel b)
disease <- "T2D"
dat_all <- dat_all_disease[dat_all_disease$disease==disease,]
nCHR <- length(unique(dat_all$CHR))

axis.set <- dat_all %>% 
  group_by(CHR) %>% 
  summarize(center = (max(BPcum) + min(BPcum)) / 2)

#####################
## PWAS
dat <- dat_all[dat_all$tissue=="Plasma",]
p.pwas <- 3.7*10^(-5)
label <- c("TIMP4","LRIG1","MANBA","HSPA1A","ADK","MANSC4","TYRO3","CTRB2","CYB5D2","NCAN")
labels_df.pwas <- data.frame(label=label,
                             logP=-log10(dat$P[match(label,dat$ID)]),
                             BPcum=dat$BPcum[match(label,dat$ID)],
                             CHR=dat$CHR[match(label,dat$ID)])
labels_df.pwas <- labels_df.pwas[order(labels_df.pwas$BPcum),]
manhplot.pwas <- ggplot(dat, aes(x = BPcum, y = -log10(P), 
                                 color = as.factor(CHR), size = -log10(P))) +
  geom_point(alpha = 0.8, size=0.8) + 
  scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center,
                     limits = c(min(dat_all$BPcum),max(dat_all$BPcum))) +
  #scale_y_continuous(expand = c(0,0), limits = c(0, 24)) +
  scale_color_manual(values = rep(c("#4292c6", "#08306b"), nCHR)) +
  scale_size_continuous(range = c(0.5,3)) +
  geom_hline(yintercept = -log10(p.pwas),
             linetype='dashed', col="black", size=0.3) +
  guides(color = F) + 
  labs(x = NULL,
       title = NULL) +
  ylab( TeX("$-log_{10}(p)$") )+
  theme_minimal() +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 0, size = 5, vjust = 0.5),
    axis.text.y = element_text(angle = 0, size = 6, vjust = 0.5),
    axis.title = element_text(size=7),
    plot.title = element_text(size = 7, face = "bold"),
    plot.subtitle = element_text(size = 7)
  ) + 
  ggrepel::geom_label_repel(data = labels_df.pwas,
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            #ylim = c(min(labels_df.pwas$logP), 30),
                            direction = "y", nudge_y=1,
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  ggrepel::geom_label_repel(data = labels_df.pwas[3,],
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            ylim = c(5, 20),
                            direction = "y", 
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5) +
  My_Theme

ggsave(filename=paste0("Figure-TWAS20.pdf"),
       plot=manhplot.pwas, device="pdf",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
#####################
## TWAS
dat <- dat_all[dat_all$tissue!="Plasma",]
p.twas <- 2.1*10^(-7)
ylim <- abs(floor(log10(min(dat$P)))) + 2 

m <- rep(F,nrow(dat))
pos <- labels_df.pwas$BPcum
J <- length(pos)
for (i in 1:nrow(dat)) {
  j = 0
  while ( !(m[i]) & (j<J) ) {
    j=j+1
    if( abs(pos[j] - dat$BPcum[i]) < 500000)
      m[i] <- T
  }
}

gtex.colors <- read.table("/data/huanghui/mr/pregnancy/GDM-CVD/cross-trait/GTExColors.txt", 
                          sep = '\t', comment.char = '', stringsAsFactors = F)
a <- unlist(lapply(strsplit(dat$tissue, "_|-"), FUN = function(x){paste(x, collapse = "")}))
b <- unlist(lapply(strsplit(gtex.colors$V1, "-|\\(|\\)| "), FUN = function(x){paste(x, collapse = "")}))
dat$tissue <- gtex.colors$V1[match(a, b)]
dat$ID <- paste0(dat$ID,"\n(",dat$tissue,")")

myColors <- gtex.colors$V2
names(myColors) <- gtex.colors$V1

dat$tissue[!m & (dat$CHR %in% ((1:11)*2))] <- "black"
dat$tissue[!m & (dat$CHR %in% ((1:11)*2-1))] <- "grey"
myColors <- c(myColors,"#252525","#969696")
names(myColors)[length(myColors)-1] <- "black"
names(myColors)[length(myColors)] <- "grey"

dat$point_alpha <- 0
dat$point_alpha[m] <- 1

labels_df.twas <- tibble()
for (j in 1:J) {
  tmp <- dat[(dat$BPcum < pos[j] + 500000) & (dat$BPcum > pos[j] - 500000),]
  labels_df.twas <- rbind(labels_df.twas,tmp[which.min(tmp$P),])
}

labels_df.twas <- data.frame(label=labels_df.twas$ID,
                             logP=-log10(labels_df.twas$P),
                             BPcum=labels_df.twas$BPcum,
                             CHR=labels_df.twas$CHR)
labels_df.twas <- labels_df.twas[order(labels_df.twas$BPcum),]

dat <- rbind(dat[!m,],dat[m,])

set.seed(20222)
tmp1 <- which( (dat$tissue %in% c("grey","black")) & (dat$P > thres) )
tmp1 <- sample(tmp1, 10000)
tmp2 <- which(dat$P <= thres)
tmp3 <- which(!(dat$tissue %in% c("grey","black")))
dat <- dat[c(tmp1, tmp2, tmp3),]

manhplot.twas <- ggplot(dat, aes(x = BPcum, y = -log10(P), 
                                 color = as.factor(tissue), size = -log10(P))) +
  geom_point(aes(alpha = point_alpha), size=0.8) + 
  scale_alpha_continuous(range = c(0.3, 1)) +
  scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center,
                     limits = c(min(dat_all$BPcum), max(dat_all$BPcum))) +
  scale_y_reverse()+
  scale_color_manual(name = "gtex.colors", values = myColors)+
  scale_size_continuous(range = c(0.5,3)) +
  geom_hline(yintercept = -log10(p.twas), 
             #limits = c(min(dat_all$BPcum), max(dat_all$BPcum)),
             linetype='dashed', col="black", size=0.3) +
  guides(color = F, alpha = F) + 
  labs(x = NULL, 
       title = NULL) + 
  ylab( TeX("$-log_{10}(p)$") )+
  theme_minimal() +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(angle = 0, size = 6, vjust = 0.5),
    axis.title = element_text(size=7),
    plot.title = element_text(size = 7, face = "bold"),
    plot.subtitle = element_text(size = 7)
  )+
  ggrepel::geom_label_repel(data = labels_df.twas,
                            aes(x = .data$BPcum,
                                y = .data$logP,
                                label = .data$label), col="black",
                            size = 1.5, segment.size = 0.2,
                            point.padding = 0.3, 
                            direction = "y",
                            #ylim = c(-130, -20),
                            min.segment.length = 0, force = 2,
                            box.padding = 0.5)+
  My_Theme


p2 <- cowplot::plot_grid(manhplot.pwas, manhplot.twas, ncol=1, align="v")

ggsave(filename=paste0("Figure-TWAS21.tiff"),
       plot=p2, device="tiff",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
###############################################################
###############################################################
###############################################################

## TWAS tissue color legends

tmp <- ggplot(dat[!(dat$tissue %in% c("black","grey")), ], aes(x = BPcum, y = -log10(P), 
                                                               color = as.factor(tissue))) +
  geom_point() + 
  scale_color_manual(name = "GTEx tissue in TWAS", values = myColors)+
  theme_minimal() +
  theme(
    legend.key.size = unit(2, "mm"),
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )+ 
  My_Theme+
  guides(color=guide_legend(ncol = 1))

p3 <- as_ggplot(get_legend(tmp))

ggsave(filename=paste0("Figure-TWAS22.tiff"),
       plot=p3, device="tiff",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)
###############################################################
###############################################################
###############################################################


p <- ggarrange(ggarrange(p1, p2,
                         nrow = 2, labels = c("a", "b"),
                         heights = c(0.55,0.45)),
               p3,
               ncol = 2, 
               labels = c(NA, NA),
               widths = c(0.78,0.22)
)

ggsave(filename=paste0("Figure-TWAS3.pdf"),
       plot=p, device="pdf",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)

ggsave(filename=paste0("Figure-TWAS3.tiff"),
       plot=p, device="tiff",
       path="/data/huanghui/mr/reproductive/thyroid-T2D/",
       width=180, height=120, units="mm", dpi=320)



  
  