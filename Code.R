####eQTLGen数据处理####
library(vroom)
library(dplyr)
library(TwoSampleMR)
library(VariantAnnotation)
library(gwasglue)
library(data.table)
data = vroom("2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",show_col_types = FALSE)
rt = vroom("2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz",show_col_types = FALSE)
data_rt=merge(data,rt,by="SNP")

# 计算eaf(效应等位基因频率)
data_rt$eaf <- with(data_rt, (allA_total*2 + allAB_total) / (2*(allA_total + allAB_total + allB_total)))
#计算beta(根据Z统计量和样本量计算)
data_rt$beta <- data_rt$Zscore / sqrt(2*data_rt$NrSamples * data_rt$eaf * (1 - data_rt$eaf))
# 计算se(标准误)
data_rt$se<- abs(data_rt$beta / data_rt$Zscore)

data_rt$eaf <- with(data_rt, (allB_total*2 + allAB_total) / (2*(allA_total + allAB_total + allB_total)))
#计算beta(根据Z统计量和样本量计算)
data_rt$beta <- data_rt$Zscore / sqrt(2*data_rt$NrSamples * data_rt$eaf * (1 - data_rt$eaf))
# 计算se(标准误)
data_rt$se<- abs(data_rt$beta / data_rt$Zscore)


data_rt2 <- data_rt %>%
  dplyr::select("SNP", "Pvalue", "SNPChr", "SNPPos",
                "AlleleB", "AlleleA",
                "GeneSymbol", "eaf",
                "beta", "se", "NrSamples")



data_rt3 <- data_rt2 %>%
  dplyr::rename(SNP = "SNP",
                CHR = "SNPChr",
                BP = "SNPPos",
                effect_allele = "AlleleB",
                other_allele = "AlleleA",
                pval.exposure = "Pvalue",
                EAF = "eaf",
                BETA = "beta",
                SE = "se",
                gene = "GeneSymbol",
                samplesize = "NrSamples")




# 关联性分析
data_rt4 = data_rt3 %>%
  dplyr::filter(pval.exposure < 5e-8)
exposure <-data_rt4
# 去除连锁不平衡 clump 分析
exposure <- clump_data(data_rt4, clump_r2 = 0.01, pop = "EUR", clump_kb = 500)

# 去除弱工具变量
expo_data_MR1$R2 <- (2 * expo_data_MR1$BETA^2 * expo_data_MR1$EAF * (1 - expo_data_MR1$EAF)) /
  (2 * expo_data_MR1$BETA^2 * expo_data_MR1$EAF * (1 - expo_data_MR1$EAF) +
     2 * expo_data_MR1$SE^2 * expo_data_MR1$samplesize * expo_data_MR1$EAF * (1 - expo_data_MR1$EAF))

expo_data_MR1$F <- expo_data_MR1$R2 * (expo_data_MR1$samplesize - 2) / (1 - expo_data_MR1$R2)

#expo_data_MR1$meanf <- mean(expo_data_MR1$F)
expo_data_MR1 <- expo_data_MR1[expo_data_MR1$F > 10, ]

exposure <- format_data(
  exposure,
  type = "exposure",
  phenotype_col = "gene",
  snp_col = "SNP",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  beta_col = "BETA",
  se_col = "SE",
  pval_col = "pval.exposure",
  eaf_col = "EAF", 
  chr_col = "CHR",
  pos_col = "BP",
)



outcome<-extract_outcome_data(
  snps = exposure$SNP,
  outcomes ='ebi-a-GCST90018789',
  proxies = FALSE,
  maf_threshold = 0.01)#snps：它是一串以rs开头的SNP ID
#outcomes：它是outcome在MR base中的ID；
#proxies：它表示是否使用代理SNP，默认值是TRUE，也即当一个SNP在outcome中找不到时可以使用与其存在强连锁不平衡的SNP信息来替代，我个人喜欢设置成FALSE。
#maf_threshold：它表示的是SNP在outcome中的最小等位基因频率，默认值是0.3，不过大样本GWAS可以适当调低，这里设置的是0.01。
#access_token：大陆用户必须设置成access_token=NULL。
outcome <- subset(outcome, SNP %in% exposure$SNP)


mydata <- harmonise_data(
  exposure_dat=exposure,
  outcome_dat=outcome,
  action= 2
  
)#将IV的效应等位基因（effect allele）对齐，
#第三个参数action最重要，一般我们推荐使用默认值action=2即可，当然也可以使用action=3，这时候就表示去除所有存在回文结构的SNP
#MR分析
res <- mr(mydata)
res
OR<-generate_odds_ratios(res)


target_genes = readClipboard() %>% unique()
exposure <- subset(exposure, exposure %in% target_genes)


mydata <- harmonise_data(
  exposure_dat=exposure,
  outcome_dat=outcome,
  action= 2
)#将IV的效应等位基因（effect allele）对齐，
#第三个参数action最重要，一般我们推荐使用默认值action=2即可，当然也可以使用action=3，这时候就表示去除所有存在回文结构的SNP

#MR分析
res <- mr(mydata)
OR<-generate_odds_ratios(res)

target_genes = readClipboard() %>% unique()
mydata <- subset(mydata, exposure %in% target_genes)
OR <- subset(OR, exposure %in% target_genes)
异质性检验
het <- mr_heterogeneity(mydata)
het
#这些IV之间存在很强的异质性（Q_pval远小于0.05），
#这时候我们需要剔除某些outcome的P值非常小的SNP，
#或者直接使用随机效应模型来估计MR效应量
随机效应模型
mr(mydata,method_list=c('mr_ivw_mre'))

多效性检验
pleio <- mr_pleiotropy_test(mydata)
pleio


target_genes = readClipboard() %>% unique()
mydata1 <- subset(mydata, exposure %in% target_genes)

#逐个剔除检验
single <- mr_leaveoneout(mydata1)
mr_leaveoneout_plot(single)

#散点图
mr_scatter_plot(res,mydata1)

#森林图
res_single <- mr_singlesnp(mydata1)
mr_forest_plot(res_single)

#漏斗图
mr_funnel_plot(res_single)

library(ggplot2)
# 定义你想要的 exposure 顺序（你自己设定的顺序）
ordered_exposure <- c("RASGRP4", "PFKM", "ASB8", "FAM110B", "USP47", "TPR", "B3GAT1", 
                      "ZFP37", "MTO1", "ATHL1", "UGDH", "CISD1", "SMC6", "POU5F1", 
                      "DIP2A", "FAM153B", "FBN2", "WIPI2", "SLC22A4", "SH3GLB2", 
                      "ACAD8", "ZNF25", "C2", "CASP4", "SLC35A1", "ACSM3")

# 设置 factor 顺序，并使用 rev() 来在图中保持正序
df$exposure <- factor(df$exposure, levels = rev(ordered_exposure))

# 画图
ggplot(df, aes(x = exposure, y = or, ymin = or_lci95, ymax = or_uci95)) +
  geom_pointrange() +
  coord_flip() +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  theme_minimal() +
  labs(title = "Forest plot of MR results",
       y = "Odds Ratio (OR)", x = "Exposure") +
  theme(axis.text.y = element_text(size = 10))

hetMR <- hetMR[rownames(data),]

library(MRPRESSO)
target_genes = readClipboard() %>% unique()
mydata1 <- subset(mydata, exposure %in% target_genes)
presso <-mr_presso(BetaOutcome = "beta.outcome",
                   BetaExposure = "beta.exposure",
                   SdOutcome = "se.outcome",
                   SdExposure = "se.exposure",
                   OUTLIERtest = TRUE,
                   DISTORTIONtest = TRUE,
                   data = mydata1,
                   NbDistribution = 1000,
                   SignifThreshold = 0.05)
presso <- as.data.frame(presso)

# 假设你的数据框叫 df，且已经读取好了
# 先定义你想要的排序顺序
desired_order <- c(
  "RASGRP4", "PFKM", "ASB8", "FAM110B", "USP47", "TPR", "B3GAT1", "ZFP37", "MTO1",
  "ATHL1", "UGDH", "CISD1", "SMC6", "POU5F1", "DIP2A", "FAM153B", "FBN2", "WIPI2",
  "SLC22A4", "SH3GLB2", "ACAD8", "ZNF25", "C2", "CASP4", "SLC35A1", "ACSM3"
)

# 将exposure列转换成因子并指定顺序
df$exposure <- factor(df$exposure, levels = desired_order, ordered = TRUE)

# 按照exposure和method排序
df_sorted <- df[order(df$exposure, df$method), ]

# 查看排序后的数据
head(df_sorted)
write.csv(df_sorted,file='F1.csv')

gene_order <- c("RASGRP4", "PFKM", "ASB8", "FAM110B", "USP47", "TPR", "B3GAT1", "ZFP37", "MTO1",
                "ATHL1", "UGDH", "CISD1", "SMC6", "POU5F1", "DIP2A", "FAM153B", "FBN2", "WIPI2",
                "SLC22A4", "SH3GLB2", "ACAD8", "ZNF25", "C2", "CASP4", "SLC35A1", "ACSM3")

# 把 exposure 列转换为因子，并按照 gene_order 设置因子水平
df$exposure <- factor(df$exposure, levels = gene_order)

# 根据因子顺序进行排序
df_sorted <- df[order(df$exposure), ]


write.csv(exposure,file='F.csv')
write.csv(outcome,file='outcome.csv')
write.csv(res,file='res.csv')
write.csv(OR,file='OR.csv')
write.csv(hetMR,file='hetMR.csv')
write.csv(pleio,file='pleio.csv')
write.csv(mydata,file='mydata.csv')
