# ===========================================================================
# AD_Analysis_Public.R
# Machine Learning-Driven Discovery of Immunometabolic Subtypes and
# Diagnostic Biomarkers in Alzheimer's Disease
# ===========================================================================
# This script performs a complete bioinformatics pipeline:
#   1. GEO data preprocessing & normalization (GSE33000, GSE44770, GSE106241)
#   2. Differential expression analysis (limma)
#   3. Weighted gene co-expression network analysis (WGCNA)
#   4. GO & KEGG functional enrichment
#   5. Machine learning feature selection (RF, LASSO, SVM-RFE)
#   6. Diagnostic nomogram construction & external validation
#   7. Immune cell infiltration analysis (CIBERSORT)
#   8. Consensus clustering for molecular subtyping
#   9. GSVA pathway analysis
#  10. CMap drug prediction
#  11. TF-Gene-miRNA regulatory network
#
# Required R version: >= 4.5.0
# Key packages: GEOquery, limma, WGCNA, clusterProfiler, randomForest,
#   glmnet, e1071, ConsensusClusterPlus, GSVA, rms, pROC, ggplot2, pheatmap
#
# Data: all raw input files are under ./data/ directory
# Run sections sequentially — each section writes intermediate files
# that downstream sections depend on.
# ===========================================================================

# ===========================================================================
# SECTION 1: GSE33000 Data Preprocessing & Normalization
# Dataset: 310 AD + 157 non-demented prefrontal cortex samples (GPL4372)
# ===========================================================================
####处理GSE33000-AD####
library(GEOquery)    
library(stringr)     
library(limma)       
library(tidyverse)
library(BiocManager)
library(dplyr)

setwd("./data")
setwd("AD-GSE33000")
gse_info <- getGEO("GSE33000", getGPL = FALSE)
pdata <- pData(gse_info[[1]])

target_samples <- rownames(pdata)[grep("Alzheimer's disease|non-demented", pdata$characteristics_ch2.3, ignore.case = TRUE)]

target_samples <- target_samples[!grepl("Huntington' disease", pdata[target_samples, ]$characteristics_ch2.3, ignore.case = TRUE)]

library(data.table)

GSE33000_raw_data <- read.delim("GSE33000_raw_data.txt")

raw_df <- GSE33000_raw_data

rownames(raw_df) <- raw_df$reporterID
expr_data <- raw_df[, 4:ncol(raw_df)] # 从第4列开始才是表达数据

sample_map <- pdata[, c("geo_accession", "title")] 

sample_map$formatted_title <- gsub(" ", "_", sample_map$title)

target_pools <- sample_map$formatted_title[sample_map$geo_accession %in% target_samples]

valid_cols <- intersect(colnames(expr_data), target_pools)

cat("成功匹配到的样本数量:", length(valid_cols), "\n")

if(length(valid_cols) == 0){
  stop("错误：列名匹配失败！请检查 pData 中的 title 列格式与 expr_data 的列名格式差异。")
}

final_matrix <- expr_data[, valid_cols]
final_matrix_intensity <-final_matrix
print(head(final_matrix_intensity))

mapping_df <- data.frame(
  GSM_ID = pdata$geo_accession,

  Pool_Num = str_extract(pdata$title, "[0-9]+") 
)

current_colnames <- colnames(final_matrix_intensity)

current_nums <- str_extract(current_colnames, "[0-9]+")

match_indices <- match(current_nums, mapping_df$Pool_Num)

new_colnames <- mapping_df$GSM_ID[match_indices]

if(any(is.na(new_colnames))) {
  warning("警告：有部分列名匹配失败，请检查 pData 的 title 格式！")

  print(current_colnames[is.na(new_colnames)])
} else {

  colnames(final_matrix_intensity) <- new_colnames
  cat("列名修改成功！现在是 GSM 编号了。\n")
}

my_matrix <- final_matrix_intensity 

cat("正在下载平台注释文件 GPL4372...\n")
gpl <- getGEO("GPL4372", destdir = ".")
gpl_table <- Table(gpl)

probe2symbol <- gpl_table %>% 
  select(ID, ORF) %>%
  filter(ORF != "") %>% 
  distinct(ID, .keep_all = TRUE)

valid_probes <- intersect(rownames(my_matrix), as.character(probe2symbol$ID))
my_matrix_filtered <- my_matrix[valid_probes, ]

match_indices <- match(rownames(my_matrix_filtered), as.character(probe2symbol$ID))
gene_symbols <- probe2symbol$ORF[match_indices]

cat("正在进行基因层面的合并 (avereps)... 这可能需要几秒钟\n")
gene_matrix <- avereps(my_matrix_filtered, ID = gene_symbols)

print(gene_matrix[1:5, 1:5])

max_na_percent <- 0.02

na_count <- rowSums(is.na(gene_matrix) | is.nan(gene_matrix))
na_freq <- na_count / ncol(gene_matrix)

keep_genes <- na_freq <= max_na_percent
gene_matrix_filtered <- gene_matrix[keep_genes, ]

cat("过滤前基因数:", nrow(gene_matrix), "\n")
cat("过滤后基因数:", nrow(gene_matrix_filtered), "\n")
cat("删除了缺失率过高的基因数:", nrow(gene_matrix) - nrow(gene_matrix_filtered), "\n")

library(impute)
imputed_obj <- impute.knn(gene_matrix_filtered, k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500)

gene_matrix <- imputed_obj$data

sum(is.na(gene_matrix)) # 结果应该为 0

dat <- as.data.frame(gene_matrix)
dat[1:4, 1:4]

dat = dat[rowMeans(dat) > 0.1,]

sum(is.infinite(gene_matrix))
range(dat)
dat = log2(dat + 1)  

boxplot(dat, outline=FALSE, notch=F, las=2)


dat = normalizeBetweenArrays(dat)

boxplot(dat, outline=FALSE, notch=F, las=2)

dev.off()

write.table(dat, file = "GSE33000.txt", sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)





#### SECTION 2: GSE44770 Data Preprocessing (Validation Cohort) ####
# Dataset: 129 AD + 101 NORMAL prefrontal cortex samples (GPL4372)
library(GEOquery)    
library(stringr)     
library(limma)       
library(tidyverse)
library(BiocManager)
library(dplyr)
setwd("./data")
setwd("AD-GSE44770")
gse_info <- getGEO("GSE44770", getGPL = FALSE)
pdata <- pData(gse_info[[1]])

group_info <- pdata[pdata$geo_accession, c("geo_accession", "characteristics_ch2")]
colnames(group_info) <- c("Sample_ID", "Group")

group_info$Group <- gsub("disease: A", "AD", group_info$Group)
group_info$Group <- gsub("disease: N", "NORMAL", group_info$Group)

group_info$Group <- factor(group_info$Group, levels = c("AD", "NORMAL"))
group_info <- group_info[order(group_info$Group), ]

write.csv(group_info, file = "分组文件.csv", row.names = FALSE, quote = FALSE)



target_samples <- rownames(pdata)
library(data.table)

GSE44770_raw_data <- read.delim("GSE44770_originalDataFile_PFC.txt")

raw_df <- GSE44770_raw_data

rownames(raw_df) <- raw_df$reporterID
expr_data <- raw_df[, 4:ncol(raw_df)] # 从第4列开始才是表达数据
expr_data <- expr_data[, 1:(ncol(expr_data) - 230)]

sample_map <- pdata[, c("geo_accession", "title")] 

clean_ids <- gsub("HBTRC_|_Pool", "", colnames(expr_data))

match_idx <- match(clean_ids, sample_map$title)

if (any(is.na(match_idx))) {
  warning("注意：部分列名匹配失败，请检查对照表！")
  print(colnames(expr_data)[is.na(match_idx)])
}

colnames(expr_data) <- sample_map$geo_accession[match_idx]

print(expr_data[1:5, 1:5])

my_matrix <- expr_data

cat("正在下载平台注释文件 GPL4372...\n")
gpl <- getGEO("GPL4372", destdir = ".")
gpl_table <- Table(gpl)

probe2symbol <- gpl_table %>% 
  select(ID, ORF) %>%
  filter(ORF != "") %>% 
  distinct(ID, .keep_all = TRUE)

valid_probes <- intersect(rownames(my_matrix), as.character(probe2symbol$ID))
my_matrix_filtered <- my_matrix[valid_probes, ]

match_indices <- match(rownames(my_matrix_filtered), as.character(probe2symbol$ID))
gene_symbols <- probe2symbol$ORF[match_indices]

cat("正在进行基因层面的合并 (avereps)... 这可能需要几秒钟\n")
gene_matrix <- avereps(my_matrix_filtered, ID = gene_symbols)

print(gene_matrix[1:5, 1:5])

max_na_percent <- 0.02

na_count <- rowSums(is.na(gene_matrix) | is.nan(gene_matrix))
na_freq <- na_count / ncol(gene_matrix)

keep_genes <- na_freq <= max_na_percent
gene_matrix_filtered <- gene_matrix[keep_genes, ]

cat("过滤前基因数:", nrow(gene_matrix), "\n")
cat("过滤后基因数:", nrow(gene_matrix_filtered), "\n")
cat("删除了缺失率过高的基因数:", nrow(gene_matrix) - nrow(gene_matrix_filtered), "\n")

library(impute)
imputed_obj <- impute.knn(gene_matrix_filtered, k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500)

gene_matrix <- imputed_obj$data

sum(is.na(gene_matrix)) # 结果应该为 0

dat <- as.data.frame(gene_matrix)
dat[1:4, 1:4]

dat = dat[rowMeans(dat) > 0.1,]

sum(is.infinite(gene_matrix))
range(dat)
dat = log2(dat + 1)  
 
boxplot(dat, outline=FALSE, notch=F, las=2)


dat = normalizeBetweenArrays(dat)

boxplot(dat, outline=FALSE, notch=F, las=2)

dev.off()

write.table(dat, file = "GSE44770_expression.csv", 
            sep = ",", 
            row.names = TRUE, 
            col.names = NA, 
            quote = FALSE)

#### SECTION 3: GSE106241 Data Preprocessing (Pathology Biomarker Cohort) ####
# Dataset: 55 AD samples with secretase & Abeta42 measurements (GPL24170)
library(GEOquery)
library(stringr)
library(limma)
library(tidyverse)
library(BiocManager)
library(dplyr)
library(impute)
setwd("./data")
setwd("AD-GSE106241")
gse_info <- getGEO(filename = "GSE106241_series_matrix.txt", getGPL = FALSE)
pdata <- pData(gse_info)
expr_data <- exprs(gse_info)

gpl <- getGEO("GPL24170", destdir = ".")
gpl_table <- Table(gpl)

id_col <- grep("id|probe", colnames(gpl_table), ignore.case = TRUE, value = TRUE)[1]
sym_col <- grep("symbol|gene_name|orf", colnames(gpl_table), ignore.case = TRUE, value = TRUE)[1]

probe2symbol <- gpl_table %>% 
  select(ID = all_of(id_col), ORF = all_of(sym_col)) %>%
  filter(ORF != "" & !is.na(ORF)) %>% 
  distinct(ID, .keep_all = TRUE)

valid_probes <- intersect(rownames(expr_data), as.character(probe2symbol$ID))
my_matrix_filtered <- expr_data[valid_probes, ]

match_indices <- match(rownames(my_matrix_filtered), as.character(probe2symbol$ID))
gene_symbols <- probe2symbol$ORF[match_indices]

gene_matrix <- avereps(my_matrix_filtered, ID = gene_symbols)

max_na_percent <- 0.02
na_count <- rowSums(is.na(gene_matrix) | is.nan(gene_matrix))
na_freq <- na_count / ncol(gene_matrix)

keep_genes <- na_freq <= max_na_percent
gene_matrix_filtered <- gene_matrix[keep_genes, ]

imputed_obj <- impute.knn(gene_matrix_filtered, k = 10, rowmax = 0.5, colmax = 0.8, maxp = 1500)
gene_matrix_clean <- imputed_obj$data

dat <- as.data.frame(gene_matrix_clean)
dat <- dat[rowMeans(dat) > 0.1, ]
dat <- log2(dat + 1)  
dat <- normalizeBetweenArrays(as.matrix(dat))
dat <- as.data.frame(dat)

core_genes <- c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP")
available_genes <- intersect(core_genes, rownames(dat))

core_expr <- t(dat[available_genes, ])
core_expr <- as.data.frame(core_expr)
core_expr$Sample <- rownames(core_expr)

alpha_col <- grep("^alpha secretase", colnames(pdata), ignore.case = TRUE, value = TRUE)[1]
beta_col  <- grep("^beta secretase", colnames(pdata), ignore.case = TRUE, value = TRUE)[1]
gamma_col <- grep("^gamma secretase", colnames(pdata), ignore.case = TRUE, value = TRUE)[1]
abeta_col <- grep("^amyloid-beta 42", colnames(pdata), ignore.case = TRUE, value = TRUE)[1]

pheno_clean <- pdata[, c("geo_accession", alpha_col, beta_col, gamma_col, abeta_col)]
colnames(pheno_clean) <- c("Sample", "Alpha_Secretase", "Beta_Secretase", "Gamma_Secretase", "Abeta42")

clean_numeric <- function(x) {
  as.numeric(str_extract(as.character(x), "[-+]?[0-9]*\\.?[0-9]+"))
}

pheno_clean <- pheno_clean %>%
  mutate(across(-Sample, clean_numeric)) %>%
  drop_na(Alpha_Secretase, Beta_Secretase, Gamma_Secretase, Abeta42)

final_data <- merge(core_expr, pheno_clean, by = "Sample", all.x = FALSE)

write.csv(final_data, file = "数据.csv", row.names = FALSE)

##### SECTION 4: Differential Expression Analysis (GSE33000) #####
# limma-based DEG analysis: |log2FC| > 0.5, P < 0.05
library(tidyverse)
library(limma)
setwd("./data")
setwd("AD-GSE33000")
setwd("DEG")
library(GEOquery)
library(dplyr)
library(stringr)

gset <- getGEO(filename = "GSE33000-AD.txt.gz", getGPL = F)

pdata <- pData(gset)

group_info <- pdata %>%
  dplyr::select(geo_accession, title, characteristics_ch2.3) %>%
  mutate(Group = case_when(
    str_detect(title, "_AD_") | str_detect(characteristics_ch2.3, "Alzheimer's") ~ "AD",
    
    str_detect(title, "Control") | str_detect(characteristics_ch2.3, "non-demented") ~ "NORMAL",
    
    TRUE ~ "Other"
  )) %>%

  dplyr::select(Sample_ID = geo_accession, Group)

print(table(group_info$Group))

group_info <- group_info[group_info$Group != "Other", ]

write.csv(group_info, "GSE33000_group.csv", row.names = FALSE)

exp <- read.table("GSE33000.txt", 
                  header = TRUE,        # 告诉 R 第一行是样本名
                  row.names = 1,        # 告诉 R 第一列是基因名（作为行名）
                  sep = "\t",           # 指定分隔符（txt通常是制表符，如果是csv用 sep=","）
                  check.names = FALSE,  # 关键：保持样本名原样（防止 TCGA-01 变成 TCGA.01）
                  quote = "")           # 关键：禁用引号识别（防止特殊字符导致读取错误）

head(exp)
range(exp)

fen<-group_info
identical(colnames(exp),rownames(fen))
group_list <- factor(fen$Group,levels = c("NORMAL","AD"))#此处一定要把AD组放在前面，得到的LogFC>1,则代表在实验组高表达
design <- model.matrix(~group_list)
con <- lmFit(exp,design)
con2 <- eBayes(con)
DEG1 <- topTable(con2, coef = 2, number = Inf)
DEG2 = na.omit(DEG1) 


write.csv(DEG2,"差异分析结果（新）.csv")
#筛选差异基因
logFC_cut = 0.5
p_cut = 0.05

type1 = (DEG2$P.Value < p_cut)&(DEG2$logFC < -logFC_cut)
type2 = (DEG2$P.Value < p_cut)&(DEG2$logFC > logFC_cut)

DEG2$type = ifelse(type1,"Down",ifelse(type2,"Up","NOT"))

head(DEG2)

write.csv(DEG2,"差异分析标注（新）.csv")

##绘制火山图(带标记基因)
library(ggplot2)
library(ggrepel) 
library(dplyr)

DEG2$symbol <- rownames(DEG2)

top_up <- DEG2 %>%
  filter(type == "Up") %>%              
  arrange(desc(abs(logFC))) %>%        
  slice_head(n = 20)                    

top_down <- DEG2 %>%
  filter(type == "Down") %>%            
  arrange(desc(abs(logFC))) %>%        
  slice_head(n = 20)                    
top_genes <- rbind(top_up, top_down)
top_genes$symbol <- rownames(top_genes)

ggplot(DEG2, aes(x = logFC, y = -log10(P.Value), color = type)) +

  geom_point(aes(size = -log10(P.Value)), alpha = 0.7) +

  scale_color_manual(values = c("Up" = "#B31B21",    
                                "Down" = "#14517C",  
                                "NOT" = "grey")) +   

  geom_vline(xintercept = c(-logFC_cut, logFC_cut), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed", color = "black") +
 
  geom_text_repel(data = top_genes, 
                  aes(label = symbol), 
                  max.overlaps = Inf,  # 允许尽可能多的标签重叠（强制显示）
                  box.padding = 0.5,
                  show.legend = FALSE, # 标签不显示图例
                  color = "black") +   # 标签文字颜色
  
  scale_size_continuous(range = c(1, 4)) +
  scale_x_continuous(breaks = unique(c(seq(-5, 5, 1), 0, -logFC_cut, logFC_cut))) + 

  labs(x = "log2 Fold Change", y = "-log10(P-value)") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        legend.position = "right")
dev.off()
##热图绘制
#install.packages("pheatmap")此为画图所需包
library(pheatmap)

a <- filter(DEG2,type == 'Up')
b <- filter(DEG2,type == 'Down')
c <- rbind(a,b)
d <- rownames(c)
exp_diff <- exp[d,]
group_info <- read.csv("GSE33000_group.csv", stringsAsFactors = FALSE)

group_info$Group <- factor(group_info$Group, levels = c("NORMAL", "AD"))
group_info <- group_info %>% arrange(Group)

sorted_samples <- group_info$Sample_ID

DEG2$symbol <- rownames(DEG2)
top_up <- DEG2 %>% 
  filter(type == "Up") %>% 
  arrange(desc(abs(logFC))) %>% 
  head(20) %>% 
  pull(symbol)

top_down <- DEG2 %>% 
  filter(type == "Down") %>% 
  arrange(desc(abs(logFC))) %>% 
  head(20) %>% 
  pull(symbol)

top_genes <- c(top_up, top_down)

heatmap_data <- exp[top_genes, sorted_samples]

annotation_col <- data.frame(Group = group_info$Group)

rownames(annotation_col) <- group_info$Sample_ID

ann_colors <- list(
  Group = c(NORMAL = "#0073C2",  # 蓝色
            AD = "#EFC000")      # 黄色
)

pheatmap(heatmap_data,
         scale = "row",            # 按行标准化 (Z-score)
         cluster_rows = FALSE,     # 不聚类行，保持 Up 在前，Down 在后的顺序
         cluster_cols = FALSE,     # 不聚类列，保持我们手动排好的 Normal -> AD 顺序
         annotation_col = annotation_col, # 添加分组条
         annotation_colors = ann_colors,  # 设置分组条颜色
         show_colnames = FALSE,    # 不显示样本名
         show_rownames = TRUE,     # 显示基因名
         fontsize_row = 8,         # 基因名字体大小
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100), # 红蓝配色
         border_color = NA,        # 去掉边框
         main = "Top 20 Up and Down DEGs"
)
dev.off()



#### SECTION 5: Weighted Gene Co-expression Network Analysis (WGCNA) ####
# Soft threshold = 6; min module size = 65; merge cut height = 0.25
#BiocManager::install("impute")
setwd("./data")
setwd("AD-GSE33000")
setwd("WGCNA")
library(WGCNA)
datExpr0 <- read.table("GSE33000.txt", 
                       header = TRUE,        # 告诉 R 第一行是样本名
                       row.names = 1,        # 告诉 R 第一列是基因名（作为行名）
                       sep = "\t",           # 指定分隔符（txt通常是制表符，如果是csv用 sep=","）
                       check.names = FALSE,  # 关键：保持样本名原样（防止 TCGA-01 变成 TCGA.01）
                       quote = "")           
datExpr0 = as.data.frame(t(datExpr0))
datExpr0[1:4,1:4]
dim(datExpr0)

gsg = goodSamplesGenes(datExpr0, verbose = 3)

gsg$allOK 
# 返回TRUE则继续
if (!gsg$allOK){
  # 把含有缺失值的基因或样本打印出来
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datExpr0)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(datExpr0)[!gsg$goodSamples], collapse = ", ")));
  datExpr0 = datExpr0[gsg$goodSamples, gsg$goodGenes]
}


##样本过滤
sampleTree = hclust(dist(datExpr0), method = "average")

pdf(file = "聚类树-WGCNA.pdf", width = 10, height = 8)
par(cex = 0.6)
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)
dev.off()

datExpr = datExpr0
datTraits = read.csv("GSE33000_group-WGCNA.csv", row.names = 1)



sampleTree2 = hclust(dist(datExpr), method = "average")

traitColors = numbers2colors(datTraits, signed = FALSE)

pdf(file = "样本表现-WGCNA.pdf", width = 10, height = 8)
plotDendroAndColors(sampleTree2, traitColors,
                    groupLabels = names(datTraits),
                    main = "Sample dendrogram and trait heatmap")
dev.off()

##下面是正式的WGCNA分析

powers = c(1:10, seq(from = 12, to=30, by=2))

sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

sft$powerEstimat


cex1 = 0.85 
pdf(file = "软阈值的选择-WGCNA.pdf", width = 10, height = 5)
par(mfrow = c(1,2))
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",
     ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")
abline(h=cex1,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()


power = 6
power

net = blockwiseModules(datExpr, power = power,
                       TOMType = "unsigned", 
                       minModuleSize = 65, #minModuleSize(最小模块大小) 默认30，参数设置最小模块的基因数，值越小，小的模块就会被保留下来
                       reassignThreshold = 0, 
                       mergeCutHeight = 0.25,#mergeCutHeight（合并切割高度） 默认0.25，设置合并相似性模块的距离，值越小，就越不容易被合并，保留下来的模块就越多。
                       deepSplit = 2 ,#deepSplit 默认2，调整划分模块的敏感度，值越大，越敏感，得到的模块就越多
                       numericLabels = TRUE,
                       pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase = "testTOM",
                       verbose = 3)

table(net$colors)

mergedColors = labels2colors(net$colors)
pdf(file = "聚类趋势-WGCNA.pdf", width = 10, height = 5)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()

moduleLabels = net$colors
moduleColors = labels2colors(net$colors)
MEs = net$MEs
geneTree = net$dendrograms[[1]]
gm = data.frame(net$colors)
gm$color = moduleColors
head(gm)

genes = split(rownames(gm),gm$color)
save(genes,file = "genes.Rdata")

nGenes = ncol(datExpr)
nSamples = nrow(datExpr)
MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs = orderMEs(MEs0)
moduleTraitCor = cor(MEs, datTraits, use = "p")
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)

#热图
pdf(file = "相关性热图-WGCNA.pdf", width = 8, height = 8)

textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                   signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(6, 8.5, 3, 3))

labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(datTraits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed (50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))

dev.off()

text <- unique(moduleColors)
for (i  in 1:length(text)) {
  y=t(assign(paste(text[i],"expr",sep = "."),datExpr[moduleColors==text[i]]))
  write.csv(y,paste(text[i],"csv",sep = "."),quote = F)
}

#GS与MM
modNames = substring(names(MEs), 3)
geneModuleMembership = as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
names(geneModuleMembership) = paste("MM", modNames, sep="")
names(MMPvalue) = paste("p.MM", modNames, sep="")
traitData = datTraits 
i = 2 #替换自己想要的表型列
module = "turquoise"##替换自己的样本颜色
assign(colnames(traitData)[i],traitData[i])
instrait = eval(parse(text = colnames(traitData)[i]))
geneTraitSignificance = as.data.frame(cor(datExpr, instrait, use = "p"))
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", names(instrait), sep="")
names(GSPvalue) = paste("p.GS.", names(instrait), sep="")
pdf(file = paste0("模块相关性散点图-WGCNA-turquoise.pdf"), width = 5, height = 5)
column = match(module, modNames) #找到目标模块所在列
moduleGenes = moduleColors==module #找到模块基因所在行
par(mfrow = c(1,1))
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
dev.off()


genes_in_module <- colnames(datExpr)[moduleGenes]  
MM_values <- abs(geneModuleMembership[moduleGenes, column]) 
GS_values <- abs(geneTraitSignificance[moduleGenes, 1])   

GeneInfo_df <- data.frame(
  GeneID = genes_in_module,
  MM = MM_values,
  GS = GS_values
)


Selected_Genes_df <- subset(GeneInfo_df, GS > 0.4 & MM > 0.8)

print(paste("筛选前的基因数量:", nrow(GeneInfo_df)))
print(paste("筛选后的基因数量:", nrow(Selected_Genes_df)))



Selected_Genes_sorted <- Selected_Genes_df[order(Selected_Genes_df$MM, decreasing = TRUE), ]

traitData = datTraits 
i = 2 #替换自己想要的表型列
module = "black"##替换自己的样本颜色
assign(colnames(traitData)[i],traitData[i])
instrait = eval(parse(text = colnames(traitData)[i]))
geneTraitSignificance = as.data.frame(cor(datExpr, instrait, use = "p"))
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples))
names(geneTraitSignificance) = paste("GS.", names(instrait), sep="")
names(GSPvalue) = paste("p.GS.", names(instrait), sep="")
pdf(file = paste0("模块相关性散点图-WGCNA-black.pdf"), width = 5, height = 5)
column = match(module, modNames) #找到目标模块所在列
moduleGenes = moduleColors==module #找到模块基因所在行
par(mfrow = c(1,1))
verboseScatterplot(abs(geneModuleMembership[moduleGenes, column]),
                   abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", module, "module"),
                   ylab = "Gene significance",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)
dev.off()

genes_in_module <- colnames(datExpr)[moduleGenes]   
MM_values <- abs(geneModuleMembership[moduleGenes, column]) 
GS_values <- abs(geneTraitSignificance[moduleGenes, 1])     


GeneInfo_df <- data.frame(
  GeneID = genes_in_module,
  MM = MM_values,
  GS = GS_values
)

Selected_Genes_df <- subset(GeneInfo_df, GS > 0.4 & MM > 0.8)
write.csv(Selected_Genes_df, file = "selected gene black.csv", row.names = FALSE, quote = FALSE)

#### SECTION 6: Venn Diagram — DEGs vs WGCNA Hub Genes ####

setwd("./data")
setwd("AD-GSE33000")
setwd("韦恩图")
library(tidyverse)
library(ggvenn)
library(eulerr)
library(scales)
library(dplyr)  

data <- read.csv("输入数据DEG_WGCNA.csv", header = TRUE)

deg_down_genes <- unique(data$DEGs[data$DEGs!= ""])
wgcna_genes <- unique(data$WGCNA[data$WGCNA!= ""])

gene_sets <- list(
  'DEGs' = deg_down_genes,
  'WGCNA' = wgcna_genes
)

intersection_genes <- intersect(gene_sets$'DEGs', gene_sets$'WGCNA')
intersection_genes
write.csv(data.frame(Intersection_Genes = intersection_genes), "交集基因DEG&WGCNA.csv", row.names = FALSE)

classic_colors <- c("#B31B21", "#14517C") # 经典红色与蓝色

p_venn <- ggvenn(
  gene_sets,
  show_elements = FALSE,      # 不在图中显示具体基因名
  show_percentage = FALSE,    # 不显示百分比
  fill_color = classic_colors, # 设置红蓝填充色
  stroke_color = "white",     # 描边设为白色，更清爽
  set_name_color = classic_colors, # 集合名称颜色与填充色一致
  text_color = "black",       # 数字颜色
  text_size = 6               # 调整数字大小
)
print(p_venn)
ggsave("交集基因_DEG&WGCNA", p_venn, width = 6, height = 6)
dev.off()
#### SECTION 7: GO & KEGG Functional Enrichment Analysis ####
# clusterProfiler with BH correction; GO (BP+CC+MF) + KEGG pathways
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
setwd("./data")
setwd("AD-GSE33000")
setwd("GO&KEGG富集分析")

gene_df <- read.csv("交集基因DEG&WGCNA.csv", stringsAsFactors = FALSE)

gene_symbols <- gene_df$Intersection_Genes

gene_ids <- bitr(gene_symbols, 
                 fromType = "SYMBOL", 
                 toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)


entrez_list <- gene_ids$ENTREZID

#  GO 富集分析 (Gene Ontology)

go_result <- enrichGO(gene          = entrez_list,
                      OrgDb         = org.Hs.eg.db,
                      ont           = "ALL",  # ALL表示同时分析 BP(生物过程), CC(细胞组分), MF(分子功能)
                      pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05,
                      qvalueCutoff  = 0.2,
                      readable      = TRUE)   # 极度重要：把数字ID变回英文SYMBOL，让你看得懂


write.csv(as.data.frame(go_result), "GO富集分析结果表.csv", row.names = FALSE)

pdf("GO富集分析气泡图.pdf", width = 9, height = 12)
dotplot(go_result, showCategory = 10, split = "ONTOLOGY", label_format = 40) + 
  facet_grid(ONTOLOGY ~ ., scale = "free", space = "free") +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 9, lineheight = 0.8), # 调小一点点字号，紧凑行距
    strip.text.y = element_text(size = 10, face = "bold")   # 右侧 BP/CC/MF 标签加粗
  )
dev.off()

#  KEGG 通路富集分析
kegg_result <- enrichKEGG(gene          = entrez_list,
                          organism      = 'hsa', # hsa 代表人类 (Homo sapiens)
                          pAdjustMethod = "BH",
                          pvalueCutoff  = 0.05,
                          qvalueCutoff  = 0.2)

kegg_result <- setReadable(kegg_result, OrgDb = org.Hs.eg.db, keyType="ENTREZID")

write.csv(as.data.frame(kegg_result), "KEGG富集分析结果表.csv", row.names = FALSE)

pdf("KEGG富集分析气泡图.pdf", width = 8, height = 6)
dotplot(kegg_result, showCategory = 15, title = "KEGG Pathway Enrichment") +
  theme_bw()
dev.off()

#### SECTION 8: Machine Learning — Random Forest, LASSO, SVM-RFE ####
# Three complementary algorithms for robust feature selection
##RF(随机森林)
#install.packages("rlang", dependencies = TRUE)
#install.packages("ggplot2")
setwd("./data")
setwd("AD-GSE33000")
setwd("机器学习")
setwd("RF算法")  

library(randomForest)
library(limma)
library(ggpubr)
library(ggplot2)
library(ggsci)

set.seed(12345)

source_data <- read.csv("GSE33000_表达矩阵.csv", row.names = 1, check.names = FALSE)
gene_list_df <- read.csv("核心基因集.csv", header = FALSE, stringsAsFactors = FALSE)
target_genes <- gene_list_df[, 1]

valid_genes <- target_genes[target_genes %in% colnames(source_data)]

if(length(valid_genes) < length(target_genes)){
  missing <- setdiff(target_genes, colnames(source_data))
  cat("警告：以下基因在源文件中未找到：\n")
  print(missing)
}

final_matrix <- source_data[, valid_genes]
write.csv(final_matrix, "表达矩阵.csv", quote = FALSE)

data <- read.csv("表达矩阵.csv", row.names = 1)
genelist <- read.csv("分类信息.csv", row.names = 1)
group <- as.character(genelist$type)

rf = randomForest(as.factor(group)~., data=data, ntree=500)

pdf(file="随机森林图.pdf", width=6, height=6)
plot(rf, main="Random forest", lwd=2)
dev.off()

optionTrees = which.min(rf$err.rate[,1])
optionTrees

rf2 = randomForest(as.factor(group)~., data=data, ntree=optionTrees)
plot(rf2, main="Random forest", lwd=2)
dev.off()

importance = importance(x=rf2)
importance = as.data.frame(importance)
importance$size = rownames(importance)
importance = importance[,c(2,1)]
names(importance) = c("Gene","importance")

af = importance[order(importance$importance, decreasing = T),]
af = af[1:27,]

p1 = ggplot(af, aes(x=reorder(Gene, importance), y=importance, fill=importance)) +  
  geom_bar(stat="identity", width=0.7) +  
  coord_flip() +  
  scale_fill_gradient(low=ggsci::pal_npg()(2)[1], high=ggsci::pal_npg()(2)[2]) +  
  labs(x="Gene", y="Importance", title="Top 27 Genes by Importance") +  
  theme_bw() +  
  theme(axis.text.x=element_text(angle=0, hjust=1), 
        axis.text.y=element_text(size=12),
        plot.title=element_text(hjust=0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  

pdf(file="重要性基因1.pdf", width=6, height=8)
print(p1)
dev.off()

p2 = ggdotchart(af, x = "Gene", y = "importance",
                color = "importance", 
                sorting = "descending",                        
                add = "segments",                              
                add.params = list(color = "lightgray", size = 2), 
                dot.size = 6,                        
                font.label = list(color = "white", size = 9,
                                  vjust = 0.5),                
                ggtheme = theme_bw(),                
                rotate=TRUE)

p3 = p2 + geom_hline(yintercept = 0, linetype = 2, color = "lightgray") +
  gradient_color(palette = c(ggsci::pal_npg()(2)[2], ggsci::pal_npg()(2)[1])) 

pdf(file="重要性基因2.pdf", width=6, height=8)
print(p3)
dev.off()

rfGenes = importance[order(importance[,"importance"], decreasing = TRUE),]
write.csv(rfGenes, "基因特征.csv")
##LASSO
setwd("./data")
setwd("AD-GSE33000")
setwd("机器学习")
setwd("LASSO算法")
library(tidyverse)    
library(broom)
library(glmnet)

x<-read.csv("表达矩阵.csv",row.names = 1)
y<-read.csv("分类文件.csv",row.names = 1)

x=as.matrix(x)
y=as.matrix(y)

set.seed(12345)


cvfit=cv.glmnet(x,y,type.measure = "mse",nfolds = 5,alpha=1)

plot(cvfit)

cvfit$lambda.min

c(cvfit$lambda.min, cvfit$lambda.1se)

lasso<-glmnet(x,y,family="binomial",alpha=1,nlambda = 100)#family="binomial" 适用于二元离散因变量（binary）

plot(lasso,xvar="lambda",label=F) #lambda参数

coef <- coef(lasso, s = cvfit$lambda.min)

index <- which(coef != 0)
actCoef <- coef[index]

lassoGene=row.names(coef)[index]
geneCoef=cbind(Gene=lassoGene, Coef=actCoef)

write.csv(geneCoef,"核心基因系数.csv")

##SVM-PFE
setwd("./data")
setwd("AD-GSE33000")
setwd("机器学习")
setwd("SVM算法")
##安装相应的包
#install("glmnet")
#install("VennDiagram")
#install("e1071")
#install("caret")
#install("randomForest")
#BiocManager::install("sigFeature")
library(tidyverse)
library(glmnet)
source('msvmRFE.R')   
library(VennDiagram)
library(sigFeature)
library(e1071)
library(caret)
library(randomForest)
library(caret) # 辅助包
# 读取数据
input <- read.csv("处理后数据.csv", row.names = 1)

input$Type <- as.factor(input$Type)

set.seed(12345)

nfold = 10
nrows = nrow(input)

folds = rep(1:nfold, len=nrows)[sample(nrows)]
folds = lapply(1:nfold, function(x) which(folds == x))

results = lapply(folds, svmRFE.wrap, input, k=10, halve.above=100)

library(parallel)
library(e1071)

if(!require(pbapply)) install.packages("pbapply")
library(pbapply)

no_cores <- detectCores() - 1
cat("正在启动并行计算，使用核心数:", no_cores, "\n")

cl <- makeCluster(no_cores)

clusterEvalQ(cl, library(e1071)) 
clusterExport(cl, varlist = c("input", "results", "FeatSweep.wrap"))

pboptions(type = "timer", char = "=")

cat("开始特征扫描 (Feature Sweep)... 请观察下方的进度条:\n")

st <- system.time({
  featsweep = pblapply(X = 1:50, 
                       FUN = FeatSweep.wrap, 
                       results = results, 
                       input = input, 
                       cl = cl) # <--- 关键：在这里指定集群，它就会自动并行
})

stopCluster(cl)

cat("\n计算完成！总耗时:", st[3], "秒。\n")

save(featsweep,file = "result.RData")
load("result.RData")

no.info = min(prop.table(table(input[,1])))
errors = sapply(featsweep, function(x) ifelse(is.null(x), NA, x$error))

PlotErrors(errors, no.info=no.info) 
 
Plotaccuracy(1-errors,no.info=no.info) 

which.min(errors)

top.features <- WriteFeatures(results, input, save=FALSE)

top<-top.features[1:which.min(errors), "FeatureName"]

write.csv(top,"筛选的核心基因.csv")


#### SECTION 9: Venn Diagram — SVM vs LASSO vs RF Intersection ####
# Identifies 8 consensus genes; reduced to 6 after VIF/correlation filtering
setwd("./data")
setwd("AD-GSE33000")
setwd("韦恩图")
library(tidyverse)
library(ggvenn)
library(ggplot2)
library(grid)

raw_data <- read.csv("输入数据SVM_LASSO_RF.csv", 
                     stringsAsFactors = FALSE, 
                     na.strings = c("", "NA"))

gene_sets <- list(
  SVM   = unique(na.omit(raw_data$SVM)),
  LASSO = unique(na.omit(raw_data$LASSO)),
  RF    = unique(na.omit(raw_data$RF))
)

common_genes <- Reduce(intersect, gene_sets)

if(length(common_genes) > 15) {
  intersect_label <- paste(c(common_genes[1:15], "..."), collapse = "\n")
} else {
  intersect_label <- paste(common_genes, collapse = "\n")
}

write.csv(data.frame(Intersect_Genes = common_genes), 
          "三种算法交集基因.csv", row.names = FALSE)

npg_colors <- c("#B31B21", "#14517C", "#00A087")

p_venn <- ggvenn(
  gene_sets, 
  fill_color = npg_colors,        # 填充颜色
  stroke_size = 0.5,              # 边框线条粗细
  stroke_color = "white",         # 边框颜色(白色更干净)
  fill_alpha = 0.4,               # 透明度(0.4比较通透)
  show_percentage = FALSE,        # 不显示百分比
  show_elements = FALSE,          # 不显示具体元素(我们要手动加在中间)
  set_name_color = npg_colors,    # 【关键】标签颜色与圆圈颜色一致
  set_name_size = 6,              # 标签字体大小
  text_size = 4,                  # 韦恩图内部数字大小
  label_sep = "\n"
) + 

  ggtitle("Intersection of Candidate Biomarkers") +

  annotate(geom = "text", 
           x = 0, y = 0,          # 坐标0,0通常是三圆交界中心
           label = intersect_label, 
           color = "black",       # 基因名字用黑色，对比度最高
           size = 3.5,            # 基因名字体大小
           fontface = "bold.italic", # 粗斜体符合基因名规范
           lineheight = 0.9) +    # 行间距

  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", margin = margin(b = 20)),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )


print(p_venn)

ggsave("韦恩图SVM_LASSO_RF.pdf", p_venn, width = 6, height = 6)
dev.off()



#### SECTION 10: ROC Curve Analysis (Training + Validation) ####
# AUC evaluation for 6 core diagnostic genes in GSE33000 and GSE44770
#测试集GSE33000
setwd("./data")
setwd("AD-GSE33000")
setwd("ROC曲线及相关性分析")

library(pROC)    

rt=read.csv("输入文件（多基因）.csv",row.names = 1)  

y=colnames(rt)[1]

bioCol=c("red","blue","green","yellow")
if(ncol(rt)>4){
  bioCol=rainbow(ncol(rt))}

pdf("ROC(多基因).pdf",width=5,height=5)

roc1=roc(rt[,y], as.vector(rt[,2]))
aucText=c( paste0(colnames(rt)[2],", AUC=",sprintf("%0.3f",auc(roc1))) )
plot(roc1, col=bioCol[1])

for(i in 3:ncol(rt)){
  roc1=roc(rt[,y], as.vector(rt[,i]))
  lines(roc1, col=bioCol[i-1])
  aucText=c(aucText, paste0(colnames(rt)[i],", AUC=",sprintf("%0.3f",auc(roc1))) )
}

legend("bottomright", aucText,lwd=2,bty="n",col=bioCol[1:(ncol(rt)-1)])

dev.off()


#验证集GSE44770
setwd("./data")
setwd("AD-GSE44770")
setwd("ROC曲线")

library(pROC)    

rt=read.csv("输入文件（多基因）.csv",row.names = 1)  

y=colnames(rt)[1]

bioCol=c("red","blue","green","yellow")
if(ncol(rt)>4){
  bioCol=rainbow(ncol(rt))}

pdf("ROC(多基因).pdf",width=5,height=5)

roc1=roc(rt[,y], as.vector(rt[,2]))
aucText=c( paste0(colnames(rt)[2],", AUC=",sprintf("%0.3f",auc(roc1))) )
plot(roc1, col=bioCol[1])

for(i in 3:ncol(rt)){
  roc1=roc(rt[,y], as.vector(rt[,i]))
  lines(roc1, col=bioCol[i-1])
  aucText=c(aucText, paste0(colnames(rt)[i],", AUC=",sprintf("%0.3f",auc(roc1))) )
}

legend("bottomright", aucText,lwd=2,bty="n",col=bioCol[1:(ncol(rt)-1)])
dev.off()




#### SECTION 11: Correlation & VIF Analysis (Collinearity Check) ####
# Removes C1QTNF4 and SVOP due to VIF > 3 or high correlation with other genes
setwd("./data")
setwd("AD-GSE33000")
setwd("ROC曲线及相关性分析")
#install.packages(c("car", "corrplot", "ggplot2", "dplyr"))
library(car)        # 用于计算 VIF 的核心包
library(corrplot)   # 用于画相关性热图
library(ggplot2)
library(dplyr)
df <- read.csv("输入文件（多基因）.csv", stringsAsFactors = FALSE)

str(df)

df$Group_Binary <- ifelse(df$Group == "AD", 1, 0)
table(df$Group, df$Group_Binary)

gene_data <- df[, c("RPS27P4", "DUX4", "NPC2","PPM1H","RELA","VIP","C1QTNF4","SVOP")]

cor_matrix <- cor(gene_data, method = "pearson")
print(round(cor_matrix, 8))

corrplot(cor_matrix, method = "number", type = "upper", 
         tl.col = "black", tl.srt = 45, 
         title = "Gene Expression Correlation", mar=c(0,0,1,0))
dev.off()

full_model <- glm(Group_Binary ~ RPS27P4 + DUX4 + NPC2 + PPM1H + RELA + VIP + C1QTNF4 + SVOP, data = df, family = binomial())

vif_values <- vif(full_model)
print(vif_values)

vif_output <- data.frame(
  Gene = names(vif_values),
  VIF_Value = as.numeric(vif_values),
  stringsAsFactors = FALSE
)

vif_output <- vif_output[order(vif_output$VIF_Value, decreasing = TRUE), ]

write.csv(vif_output, file = "VIF值.csv", row.names = FALSE, quote = FALSE)

#### SECTION 12: Diagnostic Nomogram Construction (GSE33000 Training Set) ####
# Logistic regression model with 6 core genes: RPS27P4, DUX4, NPC2, PPM1H, RELA, VIP
#install.packages("rms") 
#install.packages("rmda")
#install.packages("Hmisc")
#install.packages("glmnet")
#install.packages("pROC")
#install.packages("ggsci")
library(rms)
library(pROC)
library(RColorBrewer)
setwd("./data")
setwd("AD-GSE33000")
setwd("模型构建及验证")

rt <- read.csv("输入文件.csv", row.names = 1)
ddist <- datadist(rt)
options(datadist="ddist")

lrmModel <- lrm(Type ~ RPS27P4 + DUX4 + NPC2 + PPM1H + RELA + VIP, data=rt, x=T, y=T)
nomoRisk <- predict(lrmModel, type="fitted")
outTab1 <- cbind(rt, Nomogram=nomoRisk)
write.table(rbind(id=colnames(outTab1), outTab1), file="模型评分.txt", sep="\t", quote=F, col.names=F)

pdf("诺莫图.pdf", width=10, height=7)
nomo <- nomogram(lrmModel, fun=plogis,
                 fun.at=c(0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99),
                 lp=F, funlabel="Risk of AD")
plot(nomo, xfrac=.25, cex.axis=0.7, cex.var=0.9, col.grid=gray(0.9), lmgp=0.2)
dev.off()

pdf("校准曲线.pdf", width=6, height=6)
set.seed(123)
cali <- calibrate(lrmModel, method="boot", B=1000)

plot(0, 0, xlim=c(0,1), ylim=c(0,1), 
     xlab="Predicted Probability", ylab="Observed Probability", 
     type="n", axes=FALSE)
axis(1, at=seq(0,1,0.2))
axis(2, at=seq(0,1,0.2))
box()

abline(0, 1, col = "red", lty = 2, lwd = 2)

x_col <- if("predy" %in% colnames(cali)) "predy" else "pred"
lines(cali[,x_col], cali[,"calibrated.orig"], col="black", lwd=2, lty=3)
lines(cali[,x_col], cali[,"calibrated.corrected"], col="#33CC33", lwd=2, lty=1)

scat1d(nomoRisk, frac=0.02, side=1, col="gray")

cindex_val <- rcorrcens(Type ~ predict(lrmModel), data=rt)
text(0, 1, sprintf("C-index: %.3f", cindex_val[,"C"]), adj=c(0, 1), font=2, cex=1.1)

legend("bottomright", 
       legend = c("Apparent", "Ideal", "Bias-corrected"), 
       col = c("black", "red", "#33CC33"), 
       lty = c(3, 2, 1), 
       lwd = 2, bty = "n", cex = 0.9, y.intersp = 1.2)
dev.off()

pdf("ROC曲线.pdf", width=6, height=6)
vars_to_plot <- c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP", "Nomogram")
my_cols <- brewer.pal(max(3, length(vars_to_plot)), "Set1")
aucText <- c()

for(i in 1:length(vars_to_plot)){
  x <- vars_to_plot[i]
  roc_obj <- roc(outTab1$Type, as.numeric(outTab1[,x]), 
                 levels=c(0,1), direction="auto", quiet=TRUE)
  
  if(i==1){
    plot(roc_obj, print.auc=F, col=my_cols[i], legacy.axes=T, 
         main="ROC Analysis", lwd=2.5, grid=TRUE)
  } else {
    plot(roc_obj, print.auc=F, col=my_cols[i], legacy.axes=T, add=TRUE, lwd=2.5)
  }
  aucText <- c(aucText, paste0(x, " (AUC = ", sprintf("%.3f", roc_obj$auc), ")"))
}

legend("bottomright", legend=aucText, col=my_cols[1:length(vars_to_plot)], 
       lwd=2.5, bty="n", cex=0.8)
dev.off()
pdf("DCA临床决策曲线.pdf", width=6, height=6)

pt <- seq(0.01, 0.99, by=0.01)
N <- nrow(outTab1)
event_rate <- sum(outTab1$Type == 1) / N

nb_model <- sapply(pt, function(p) {
  tp <- sum(outTab1$Nomogram >= p & outTab1$Type == 1)
  fp <- sum(outTab1$Nomogram >= p & outTab1$Type == 0)
  (tp / N) - (fp / N) * (p / (1 - p))
})

nb_all <- event_rate - (1 - event_rate) * (pt / (1 - pt))
nb_none <- rep(0, length(pt))

y_min <- -0.05
y_max <- max(nb_model, event_rate, na.rm=TRUE) + 0.05

nb_all[nb_all < y_min] <- NA
nb_model[nb_model < y_min] <- NA

plot(0, 0, xlim=c(0, 1), ylim=c(y_min, y_max), 
     type="n", axes=FALSE,
     xlab="Threshold Probability", ylab="Net Benefit", 
     main="")
axis(1, at=seq(0, 1, 0.2))
axis(2)
box()

lines(pt, nb_none, col="black", lwd=2, lty=1)
lines(pt, nb_all, col="#808080", lwd=2, lty=2)
lines(pt, nb_model, col="#E64B35", lwd=3, lty=1)

legend("topright", 
       legend = c("Test", "All", "None"), 
       col = c("#E64B35", "#808080", "black"), 
       lty = c(1, 2, 1), 
       lwd = c(3, 2, 2), bty = "n", cex = 1.0, y.intersp=1.2)

dev.off()
## SECTION 13: External Validation with GSE44770 ##
# Nomogram validation: calibration curve, ROC, and DCA on independent cohort
setwd("./data")
setwd("AD-GSE44770")
setwd("模型验证")
library(rms)
library(pROC)
library(RColorBrewer)
train_file <- "训练集.csv"
val_file <- "验证集.csv" 

rt_train <- read.csv(train_file, row.names = 1, stringsAsFactors = FALSE)
rt_val <- read.csv(val_file, row.names = 1, stringsAsFactors = FALSE)

if("Group" %in% colnames(rt_train) & !"Type" %in% colnames(rt_train)){
  rt_train$Type <- ifelse(rt_train$Group == "AD", 1, 0)
}
if("Group" %in% colnames(rt_val) & !"Type" %in% colnames(rt_val)){
  rt_val$Type <- ifelse(rt_val$Group == "AD", 1, 0)
}

ddist_train <- datadist(rt_train)
options(datadist="ddist_train")
lrmModel <- lrm(Type ~ RPS27P4 + DUX4 + NPC2 + PPM1H + RELA + VIP, 
                data = rt_train, x = TRUE, y = TRUE)

rt_val$lp <- predict(lrmModel, newdata = rt_val, type = "lp")

rt_val$Model_Score <- predict(lrmModel, newdata = rt_val, type = "fitted")

ddist_val <- datadist(rt_val)
options(datadist="ddist_val")
val_eval_model <- lrm(Type ~ lp, data = rt_val, x = TRUE, y = TRUE)

set.seed(123)
cal_val <- calibrate(val_eval_model, method = "boot", B = 1000)

pdf("验证集_校准曲线.pdf", width = 6, height = 6)

cal_mat <- as.matrix(unclass(cal_val))
plot_df <- as.data.frame(cal_mat)

plot_df <- plot_df[order(plot_df$predy), ]

plot(0, 0, type = "n", 
     xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Predicted Probability", 
     ylab = "Observed Probability",
     main = "")

abline(0, 1, col = "red", lty = 2, lwd = 2)

lines(plot_df$predy, plot_df$calibrated.orig, col = "black", lwd = 2.5, lty = 3)

lines(plot_df$predy, plot_df$calibrated.corrected, col = "#33CC33", lwd = 2.5, lty = 1)

val_cindex <- roc(rt_val$Type, rt_val$Model_Score, quiet = TRUE)$auc
text(0.05, 0.95, sprintf("C-index: %.3f", val_cindex), adj = c(0, 1), font = 2, cex = 1.1)

legend("bottomright", 
       legend = c("Apparent", "Bias-corrected", "Ideal"), 
       col = c("black", "#33CC33", "red"), 
       lty = c(3, 1, 2), 
       lwd = 2.5, bty = "n", cex = 1.0)

dev.off()

pdf("验证集_ROC曲线.pdf", width = 6, height = 6)

vars_to_plot <- c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP", "Model_Score")
my_cols <- brewer.pal(max(3, length(vars_to_plot)), "Set1")
aucText <- c()

for(i in 1:length(vars_to_plot)){
  x <- vars_to_plot[i]
  roc_obj <- roc(rt_val$Type, as.numeric(rt_val[, x]), 
                 levels = c(0, 1), direction = "auto", quiet = TRUE)
  
  if(i == 1){
    plot(roc_obj, print.auc = FALSE, col = my_cols[i], legacy.axes = TRUE, 
         main = "ROC Analysis (Validation)", lwd = 2.5, grid = TRUE)
  } else {
    plot(roc_obj, print.auc = FALSE, col = my_cols[i], legacy.axes = TRUE, add = TRUE, lwd = 2.5)
  }

  legend_name <- ifelse(x == "Model_Score", "Nomogram", x)
  aucText <- c(aucText, paste0(legend_name, " (AUC = ", sprintf("%.3f", roc_obj$auc), ")"))
}

legend("bottomright", legend = aucText, col = my_cols[1:length(vars_to_plot)], 
       lwd = 2.5, bty = "n", cex = 0.8)

dev.off()
pdf("验证集_DCA临床决策曲线.pdf", width=6, height=6)

pt <- seq(0.01, 0.99, by=0.01)
N <- nrow(rt_val)
event_rate <- sum(rt_val$Type == 1) / N

nb_model <- sapply(pt, function(p) {
  tp <- sum(rt_val$Model_Score >= p & rt_val$Type == 1)
  fp <- sum(rt_val$Model_Score >= p & rt_val$Type == 0)
  (tp / N) - (fp / N) * (p / (1 - p))
})

nb_all <- event_rate - (1 - event_rate) * (pt / (1 - pt))
nb_none <- rep(0, length(pt))

y_min <- -0.05
y_max <- max(c(nb_model, event_rate), na.rm=TRUE) + 0.05

nb_all[nb_all < y_min] <- NA
nb_model[nb_model < y_min] <- NA

plot(0, 0, xlim=c(0, 1), ylim=c(y_min, y_max), 
     type="n", axes=FALSE,
     xlab="Threshold Probability", ylab="Net Benefit", 
     main="")
axis(1, at=seq(0, 1, 0.2))
axis(2)
box()

lines(pt, nb_none, col="black", lwd=2, lty=1)
lines(pt, nb_all, col="#808080", lwd=2, lty=2)
lines(pt, nb_model, col="#E64B35", lwd=3, lty=1)

legend("topright", 
       legend = c("Nomogram", "Treat All", "Treat None"), 
       col = c("#E64B35", "#808080", "black"), 
       lty = c(1, 2, 1), 
       lwd = c(3, 2, 2), bty = "n", cex = 1.0, y.intersp=1.2)

dev.off()

#### SECTION 14: Violin Plots — Gene Expression Patterns ####
# Wilcoxon test; generates multi-gene violin plots for training & validation sets
##训练集-GSE33000
#install.packages("pcutils") 
library(pcutils)
library(ggstatsplot)
library(PMCMRplus) 
library(ggplot2) 
library(cowplot) 
setwd("./data")
setwd("AD-GSE33000")
setwd("小提琴图")
set.seed(12345)

data <- read.csv("输入文件.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

group_col <- "Type"  

genes_to_plot <- setdiff(colnames(data), group_col)
cat("准备绘制小提琴图的基因有：\n", paste(genes_to_plot, collapse=", "), "\n")

chosen_mode <- 4

plist <- list()

for (i in 1:length(genes_to_plot)) {
  current_gene <- genes_to_plot[i]

  test_res <- wilcox.test(data[, current_gene] ~ data[, group_col])
  exact_pval <- test_res$p.value

  p_label <- sprintf("Wilcoxon, p = %.2e", exact_pval)

  p <- group_box(tab = data[current_gene], 
                 group = group_col, 
                 metadata = data, 
                 mode = chosen_mode, 
                 p_value1 = FALSE) + 
    ggtitle(current_gene, subtitle = p_label) + 

    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) + 
    
    theme_classic() + 
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 11, color = "black"), # 设置副标题居中、斜体
      axis.title.x = element_blank()      
    )

  plist[[i]] <- p
}

pdf("多基因小提琴图合并-训练集.pdf", width = 12, height = 8)
plot_grid(plotlist = plist, ncol = 3)
dev.off()
plot_grid(plotlist = plist, ncol = 3)
##验证集-GSE44770
library(pcutils)
library(ggstatsplot)
library(PMCMRplus) 
library(ggplot2) 
library(cowplot) 
setwd("./data")
setwd("AD-GSE44770")
setwd("小提琴图")
set.seed(12345)

data <- read.csv("输入文件.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

group_col <- "Type"  

genes_to_plot <- setdiff(colnames(data), group_col)
cat("准备绘制小提琴图的基因有：\n", paste(genes_to_plot, collapse=", "), "\n")

chosen_mode <- 4

plist <- list() 

for (i in 1:length(genes_to_plot)) {
  current_gene <- genes_to_plot[i]

  test_res <- wilcox.test(data[, current_gene] ~ data[, group_col])
  exact_pval <- test_res$p.value

  p_label <- sprintf("Wilcoxon, p = %.2e", exact_pval)

  p <- group_box(tab = data[current_gene], 
                 group = group_col, 
                 metadata = data, 
                 mode = chosen_mode, 
                 p_value1 = FALSE) +  # 【修改点1】关闭默认的、会重叠的 P 值标注

    ggtitle(current_gene, subtitle = p_label) + 

    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) + 
    
    theme_classic() + 
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 11, color = "black"), # 设置副标题居中、斜体
      axis.title.x = element_blank()      
    )

  plist[[i]] <- p
}

pdf("多基因小提琴图合并-验证集.pdf", width = 12, height = 8)
plot_grid(plotlist = plist, ncol = 3)
dev.off()
plot_grid(plotlist = plist, ncol = 3)


#### SECTION 15: Immune Cell Infiltration (CIBERSORT) ####
# 22 immune cell types; LM22 signature matrix; 1000 permutations
library(limma)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(pheatmap)
library(RColorBrewer)
library(corrplot)
library(parallel)
library(e1071)
setwd("./data")
setwd("AD-GSE33000")
setwd("免疫浸润分析")
source("CIBERSORT.R")
expr <- read.csv("表达矩阵.csv", row.names = 1, check.names = FALSE)
group_info <- read.csv("分组.csv", row.names = 1, check.names = FALSE)
lm22_matrix <- read.table("LM22.txt", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

group_col_name <- "Group"  

test_genes <- c("VIP", "RELA", "GAPDH", "CD8A", "ACTB", "EBF")
if (any(colnames(expr) %in% test_genes) || any(grepl("^[A-Z][A-Z0-9]+$", head(colnames(expr), 10)))) {
  expr <- t(expr)
}

expr_mat <- as.matrix(expr)
expr_norm <- normalizeBetweenArrays(expr_mat)
expr_norm_df <- as.data.frame(expr_norm)
result_matrix <- CIBERSORT(sig_matrix = lm22_matrix, 
                           mixture_file = expr_norm_df, 
                           perm = 1000, QN = FALSE, absolute = FALSE) 
write.csv(result_matrix, "CIBERSORT_原始计算结果.csv")
imm_data <- as.data.frame(result_matrix[, 1:22])

plot_data <- merge(imm_data, group_info, by="row.names")
colnames(plot_data)[1] <- "Sample"

cell_order <- colnames(imm_data)
plot_data_long <- gather(plot_data, key = "CellType", value = "Proportion", 
                         -Sample, -all_of(group_col_name))
plot_data_long$CellType <- factor(plot_data_long$CellType, levels = cell_order)

plot_data <- plot_data[order(plot_data[[group_col_name]]), ]
ordered_samples <- plot_data$Sample
plot_data_long$Sample <- factor(plot_data_long$Sample, levels = ordered_samples)
# 【图 1】免疫细胞相关性热图 (加入零方差过滤、hclust聚类、高级配色)
valid_cells <- apply(imm_data, 2, sd) > 0    
imm_data_clean_cor <- imm_data[, valid_cells]
cor_mat <- cor(imm_data_clean_cor)
col_pal <- colorRampPalette(c("#053061", "#FFFFFF", "#67001F"))(200) # 高级蓝白红

pdf("图1_免疫细胞内部相关性图.pdf", width=9, height=9)
corrplot(cor_mat, 
         order = "hclust", 
         type = "upper", 
         col = col_pal, 
         method = "color",
         tl.pos = "lt",      # 标签位置：左侧和顶部，避免挤在对角线
         tl.col = "black",   # 标签颜色：纯黑，更具学术质感
         tl.cex = 0.8,       # 标签大小：稍微缩小，适应长文本
         tl.srt = 45)        # 顶部标签倾斜角：45度，彻底防止重叠
dev.off()
# 【图 2】高低组免疫细胞浸润差异箱线图 (锁定坐标轴顺序)
pdf("图2_AD与NORMAL免疫浸润差异箱线图.pdf", width=12, height=6)
p_box <- ggboxplot(plot_data_long, x = "CellType", y = "Proportion",
                   fill = group_col_name, palette = c("#B31B21", "#14517C"), outlier.shape = NA) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "bold")) +
  stat_compare_means(aes(group = !!sym(group_col_name)), label = "p.signif", 
                     method = "wilcox.test", hide.ns = TRUE) +
  labs(x = "", y = "Relative Fraction", title = "Immune Cell Infiltration in AD vs NORMAL")
print(p_box)
dev.off()
# 【图 3】全样本免疫细胞堆积比例图 (加入分组裂变、剔除底部杂乱样本名)
colour_22 <- c(brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"), brewer.pal(12, "Set3"))[1:22]

pdf("图3_全样本免疫细胞堆积图.pdf", width=12, height=6)
p_bar <- ggplot(plot_data_long, aes(x = Sample, y = Proportion, fill = CellType)) +
  geom_bar(position = "fill", stat = "identity", width = 1) +
  facet_grid(paste0("~", group_col_name), scales = "free_x", space = "free_x") + # 核心分组代码
  scale_fill_manual(values = colour_22) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = "Samples grouped by Disease Status", y = "Relative Percent", fill = "Cell Type") +
  theme_bw() +
  theme(axis.text.x = element_blank(),  # 彻底干掉底部杂乱的样本名
        axis.ticks.x = element_blank(),
        strip.text = element_text(size = 12, face = "bold"), # 顶部AD/NORMAL标签加粗
        panel.spacing = unit(0.1, "lines")) # 缩小组间缝隙
print(p_bar)
dev.off()
# 【图 4】免疫丰度聚类热图 (加入 Z-score 截断提亮、强制分组去顶树)
keep_cells <- apply(imm_data[ordered_samples, ], 2, sum) > 0
imm_data_clean <- t(imm_data[ordered_samples, keep_cells])
cal_z_score <- function(x){ (x - mean(x)) / sd(x) }
imm_data_z <- t(apply(imm_data_clean, 1, cal_z_score))
imm_data_z[imm_data_z > 2] <- 2    # 极高值截断为 2
imm_data_z[imm_data_z < -2] <- -2  # 极低值截断为 -2

annotation_col <- data.frame(Group = group_info[ordered_samples, group_col_name])
rownames(annotation_col) <- ordered_samples
ann_colors <- list(Group = c(AD = "#ED5462", NORMAL = "#81D5B0"))

pdf("图4_免疫细胞丰度聚类热图.pdf", width=10, height=7)
pheatmap(imm_data_z, 
         scale = "none",              # 上面已经手动计算过Z-score了
         cluster_cols = FALSE,        # 关闭列聚类，强制按AD/NORMAL分组顺序排列
         cluster_rows = TRUE,         # 保留行（细胞）聚类
         show_colnames = FALSE,       # 不显示杂乱的样本名
         annotation_col = annotation_col, 
         annotation_colors = ann_colors,
         color = colorRampPalette(c("#053061", "white", "#67001F"))(50), # 极强对比度配色
         main = "Immune Cell Abundance Heatmap (Z-score [-2, 2])")
dev.off()

#### SECTION 16: Butterfly Plot — Gene-Immune Cell Correlation ####
# linkET package; Pearson correlation between 6 core genes and 22 immune cells=
#install.packages("devtools")
#devtools::install_github("Hy4m/linkET", force = TRUE)
library(linkET)
library(dplyr)
library(ggplot2)
library(RColorBrewer)

setwd("./data")
setwd("AD-GSE33000")
setwd("蝴蝶图")

imm_raw <- read.csv("CIBERSORT_原始计算结果.csv", row.names = 1, check.names = FALSE)
gene_raw <- read.csv("核心基因.csv", row.names = 1, check.names = FALSE)

common_samples <- intersect(rownames(imm_raw), rownames(gene_raw))

imm_data <- imm_raw[common_samples, 1:22]
gene_data <- gene_raw[common_samples, c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP")]

valid_cells <- apply(imm_data, 2, sd) > 0
imm_data_clean <- imm_data[, valid_cells]

cor_res <- data.frame(from = character(), to = character(), r = numeric(), p = numeric(), stringsAsFactors = FALSE)

for(g in colnames(gene_data)) {
  for(c in colnames(imm_data_clean)) {
    test <- cor.test(gene_data[[g]], imm_data_clean[[c]], method = "pearson")
    cor_res <- rbind(cor_res, data.frame(
      from = g, 
      to = c, 
      r = as.numeric(test$estimate), 
      p = as.numeric(test$p.value)
    ))
  }
}

link_data <- cor_res %>%
  filter(p < 0.05) %>%
  mutate(
    cor_sign = ifelse(r > 0, "Positive", "Negative"),
    rd = cut(abs(r), breaks = c(-Inf, 0.2, 0.4, Inf), labels = c("< 0.2", "0.2 - 0.4", ">= 0.4"))
  )

pdf("核心基因相关性蝴蝶图.pdf", width = 14, height = 10)

imm_cor <- correlate(imm_data_clean)

p_butterfly <- qcorrplot(imm_cor, type = "lower", diag = FALSE) +
  geom_square() +
  geom_couple(
    aes(colour = cor_sign, size = rd), 
    data = link_data, 
    curvature = nice_curvature() 
  ) +
  scale_fill_gradientn(
    colours = RColorBrewer::brewer.pal(11, "RdBu"),
    name = "Pearson's r\n(Immune Cells)"
  ) +
  scale_colour_manual(
    values = c("Positive" = "#D95F02", "Negative" = "#1B9E77"),
    name = "Correlation\n(Gene vs Cell)"
  ) + 
  scale_size_manual(
    values = c("< 0.2" = 0.8, "0.2 - 0.4" = 1.5, ">= 0.4" = 2.5),
    name = "Pearson's |r|"
  ) +
  guides(
    size = guide_legend(override.aes = list(colour = "grey35"), order = 2),
    colour = guide_legend(override.aes = list(size = 3), order = 1),
    fill = guide_colorbar(order = 3)
  ) +
  theme(
    text = element_text(size = 14) 
  )

print(p_butterfly)
dev.off()
#### SECTION 17: Consensus Clustering for Molecular Subtyping ####
# PAM algorithm; k=2 subtypes identified from 310 AD samples via 6 core genes
# 加载必要的 R 包 (如果没有请先行安装)
#library(BiocManager)
#BiocManager::install("ConsensusClusterPlus")
library(ConsensusClusterPlus)
library(limma)
setwd("./data")
setwd("AD-GSE33000")
setwd("CC聚类分型")
# 读取数据与预处理
cat(">>> [1/3] 正在读取并准备核心基因表达数据...\n")
data <- read.csv("输入文件.csv", row.names = 1, check.names = FALSE)
data <- as.matrix(data)
maxK <- 9
result <- ConsensusClusterPlus(
  d = data, 
  maxK = maxK, 
  reps = 1000,            
  pItem = 0.8,            
  pFeature = 1,           
  clusterAlg = "pam",     # 极其稳健的 pam 算法
  distance = "euclidean", 
  title = ".",            
  innerLinkage = "complete", 
  plot = "pdf",           
  seed = 123              
)

# 计算聚类一致性 (CLC) 和样品一致性 (IC)
icl <- calcICL(
  result, 
  title = ".",            # 同样直接保存在当前目录
  plot = "pdf"            
)

Num <- 2      
cluster_vector <- result[[Num]][["consensusClass"]]


cluster_df <- data.frame(
  Sample = names(cluster_vector),
  Cluster = paste0("Cluster_", cluster_vector) # 结果形如 Cluster_1, Cluster_2
)

write.csv(cluster_df, "最终_核心基因亚型分类.csv", row.names = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

cluster_info <- read.csv("最终_核心基因亚型分类.csv", row.names = 1, check.names = FALSE)

imm_raw <- read.csv("CIBERSORT_原始计算结果.csv", row.names = 1, check.names = FALSE)

imm_data <- imm_raw[, 1:22]
plot_data <- merge(imm_data, cluster_info, by = "row.names")
colnames(plot_data)[1] <- "Sample"

cell_order <- colnames(imm_data)
plot_data_long <- gather(plot_data, key = "CellType", value = "Proportion", -Sample, -Cluster)
plot_data_long$CellType <- factor(plot_data_long$CellType, levels = cell_order)

pdf("亚型间免疫浸润差异箱线图.pdf", width = 12, height = 6)

p_box <- ggboxplot(plot_data_long, x = "CellType", y = "Proportion",
                   fill = "Cluster", 
                   palette = c("#B31B21", "#14517C"), # 采用经典的学术蓝黄配色
                   outlier.shape = NA) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "bold")) +
  stat_compare_means(aes(group = Cluster), label = "p.signif", 
                     method = "wilcox.test", hide.ns = TRUE) +
  labs(x = "", y = "Relative Fraction", title = "Immune Cell Infiltration: Cluster 1 vs Cluster 2")

print(p_box)
dev.off()


#### SECTION 18: GSVA Pathway Enrichment (Subtype Comparison) ####
# MSigDB Hallmark gene sets (h.all.v2026.1.Hs.symbols); limma for differential pathways
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

packages_bioc <- c("GSVA", "GSEABase", "limma")
for (pkg in packages_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

packages_cran <- c("pheatmap")
for (pkg in packages_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(GSVA)
library(GSEABase)
library(limma)
library(pheatmap)
setwd("./data")
setwd("AD-GSE33000")
setwd("GSVA分析")
expr_full <- read.csv("表达矩阵.csv", row.names = 1, check.names = FALSE)
cluster_info <- read.csv("最终_核心基因亚型分类.csv", row.names = 1, check.names = FALSE)

if (sum(rownames(expr_full) %in% rownames(cluster_info)) > 10) {
  expr_full <- t(expr_full)
}

common_samples <- intersect(colnames(expr_full), rownames(cluster_info))
expr_mat <- as.matrix(expr_full[, common_samples])
cluster_info <- cluster_info[common_samples, , drop = FALSE]

cluster_info <- cluster_info[order(cluster_info$Cluster), , drop = FALSE]
expr_mat <- expr_mat[, rownames(cluster_info)]

gene_sets <- getGmt("h.all.v2026.1.Hs.symbols.gmt")
gsva_par <- gsvaParam(exprData = expr_mat, geneSets = gene_sets, kcdf = "Gaussian")
gsva_matrix <- gsva(gsva_par, verbose = FALSE)

group_list <- factor(cluster_info$Cluster)
design <- model.matrix(~0 + group_list)
colnames(design) <- levels(group_list)
fit <- lmFit(gsva_matrix, design)

contrast.matrix <- makeContrasts(Cluster_1 - Cluster_2, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

diff_pathways <- topTable(fit2, coef = 1, number = Inf)
sig_pathways <- rownames(diff_pathways[diff_pathways$P.Value < 0.05, ])

if(length(sig_pathways) == 0){
  stop("极其遗憾，在 P < 0.05 标准下没有找到显著差异通路，请检查数据。")
}
cat(paste0("成功发现 ", length(sig_pathways), " 条显著差异通路！\n"))

plot_matrix <- gsva_matrix[sig_pathways, ]

rownames(plot_matrix) <- gsub("^HALLMARK_", "", rownames(plot_matrix))
rownames(plot_matrix) <- gsub("_", " ", rownames(plot_matrix))

annotation_col <- data.frame(Subtype = cluster_info$Cluster)
rownames(annotation_col) <- rownames(cluster_info)
ann_colors <- list(Subtype = c(Cluster_1 = "#00AFBB", Cluster_2 = "#E7B800"))

pdf("亚型间GSVA差异通路热图.pdf", width = 10, height = 8)
pheatmap(plot_matrix,
         scale = "row",              
         cluster_cols = FALSE,       
         cluster_rows = TRUE,        
         show_colnames = FALSE,      
         fontsize_row = 9,           
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         color = colorRampPalette(c("#14517C", "white", "#B31B21"))(50),
         main = "GSVA Enrichment: Cluster 1 vs Cluster 2")
dev.off()

packages_plot <- c("ggplot2", "ggpubr", "tidyr")
for (pkg in packages_plot) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}
#小提琴图
library(pcutils)
library(ggstatsplot)
library(PMCMRplus) 
library(ggplot2) 
library(cowplot) 
setwd("./data")
setwd("AD-GSE33000")
setwd("小提琴图")
set.seed(12345)

expr_data <- read.csv("核心基因表达矩阵.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)
meta_data <- read.csv("最终_核心基因亚型分类.csv", check.names = FALSE, stringsAsFactors = FALSE, header = TRUE)

data <- merge(expr_data, meta_data, by = "Sample")

group_col <- "Cluster"  
genes_to_plot <- c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP")

chosen_mode <- 4
plist <- list()

for (i in 1:length(genes_to_plot)) {
  current_gene <- genes_to_plot[i]
  
  test_res <- wilcox.test(data[, current_gene] ~ data[, group_col])
  exact_pval <- test_res$p.value
  
  p_label <- sprintf("Wilcoxon, p = %.2e", exact_pval)
  
  p <- group_box(tab = data[current_gene], 
                 group = group_col, 
                 metadata = data, 
                 mode = chosen_mode, 
                 p_value1 = FALSE) + 
    ggtitle(current_gene, subtitle = p_label) + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) + 
    theme_classic() + 
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 11, color = "black"), 
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 12, face = "bold", color = "black"),
      axis.text.y = element_text(size = 11, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.6)
    )
  
  plist[[i]] <- p
}

pdf("亚型间核心基因表达差异小提琴图.pdf", width = 12, height = 8)
plot_grid(plotlist = plist, ncol = 3)
dev.off()
#### SECTION 19: Gene-Pathology Biomarker Correlation (GSE106241) ####
# Spearman correlation: 6 core genes vs alpha/beta/gamma-secretase, Abeta42
library(ggplot2)
library(ggpubr)
library(dplyr)
setwd("./data")
setwd("AD-GSE106241")
data <- read.csv("数据.csv")

core_genes <- c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP")
genes_in_data <- intersect(core_genes, colnames(data))
patho_metrics <- c("Alpha_Secretase", "Beta_Secretase", "Gamma_Secretase", "Abeta42")

for (gene in genes_in_data) {
  for (metric in patho_metrics) {
    
    plot_data <- data %>%
      select(all_of(c(gene, metric))) %>%
      na.omit()
    
    p <- ggscatter(plot_data, x = gene, y = metric,
                   add = "reg.line",
                   conf.int = TRUE,
                   add.params = list(color = "#B31B21", fill = "#F39B7F", size = 1),
                   color = "black",  
                   shape = 21, size = 2.5, fill = "#14517C",
                   xlab = paste(gene, "Expression (log2)"),
                   ylab = metric,
                   title = paste("Correlation:", gene, "vs", metric)) +
      stat_cor(method = "spearman", 
               label.x.npc = "left", label.y.npc = "top", 
               size = 4.5, color = "black") +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        axis.title = element_text(face = "bold", size = 12),
        axis.text = element_text(color = "black", size = 11),
        axis.line = element_line(color = "black", linewidth = 0.6),
        axis.ticks = element_line(color = "black")
      )
    
    file_name <- paste0(gene, "&", metric, "相关性分析.pdf")
    
    ggsave(filename = file_name, plot = p, width = 5, height = 4.5, device = "pdf")
  }
}


#### SECTION 20: CMap Drug Prediction ####
# XSum algorithm; top 150 DEGs per subtype submitted to Connectivity Map;
# Dinaciclib (Subtype 1) & Clebopride (Subtype 2) identified as top candidates
library(limma)
library(dplyr)
setwd("./data")
setwd("AD-GSE33000")
setwd("cmap药物靶点预测")
expr <- read.csv("表达矩阵.csv", row.names = 1, check.names = FALSE)
expr <- t(expr)

meta <- read.csv("亚型分类.csv")

common_samples <- intersect(colnames(expr), meta$Sample)
expr <- expr[, common_samples]
meta <- meta[match(common_samples, meta$Sample), ]

meta$Group <- factor(meta$Group, levels = c("NORMAL", "Cluster_1", "Cluster_2"))

design <- model.matrix(~ 0 + meta$Group)
colnames(design) <- levels(meta$Group)

fit <- lmFit(expr, design)

contrast.matrix <- makeContrasts(
  C1_vs_Normal = Cluster_1 - NORMAL,
  C2_vs_Normal = Cluster_2 - NORMAL,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

get_top150_genes <- function(fit_obj, coef_name) {
  res <- topTable(fit_obj, coef = coef_name, number = Inf, sort.by = "P")
  
  up_genes <- rownames(res)[res$logFC > 0]
  down_genes <- rownames(res)[res$logFC < 0]
  
  up_top150 <- head(up_genes, 150)
  down_top150 <- head(down_genes, 150)
  
  length(up_top150) <- 150
  length(down_top150) <- 150
  
  df <- data.frame(
    Up_Genes = up_top150,
    Down_Genes = down_top150,
    stringsAsFactors = FALSE
  )
  
  return(df)
}

df_c1 <- get_top150_genes(fit2, "C1_vs_Normal")
df_c2 <- get_top150_genes(fit2, "C2_vs_Normal")

write.csv(df_c1, "Cluster_1_vs_NORMAL_Top150.csv", row.names = FALSE, na = "")
write.csv(df_c2, "Cluster_2_vs_NORMAL_Top150.csv", row.names = FALSE, na = "")

library(dplyr)
library(ggplot2)
# Cluster 1 分析与可视化
gct_file1 <- "cluster1.gct"
gct_data1 <- read.delim(gct_file1, skip = 2, header = TRUE, stringsAsFactors = FALSE)

gct_data1 <- gct_data1[gct_data1$id != "desc", ]

all_drugs1 <- gct_data1 %>%
  filter(pert_type == "trt_cp") %>%
  mutate(norm_cs = as.numeric(norm_cs)) %>%
  group_by(pert_iname) %>%
  summarise(CMap_Score = min(norm_cs, na.rm = TRUE)) %>%
  arrange(CMap_Score)

# 导出前 50 个药物的 CSV
top_50_1 <- all_drugs1 %>% slice_head(n = 50)
write.csv(top_50_1, "cluster1_Top50_drugs.csv", row.names = FALSE)

# 截取前 10 用于画图
top_10_1 <- all_drugs1 %>% slice_head(n = 10)
min1 <- min(top_10_1$CMap_Score)
max1 <- max(top_10_1$CMap_Score)

pdf("cluster1_潜在靶向药物预测.pdf", width = 6.5, height = 5.5)

p1 <- ggplot(top_10_1, aes(x = reorder(pert_iname, CMap_Score), y = CMap_Score, fill = CMap_Score)) +
  geom_bar(stat = "identity", width = 0.65, color = "black", linewidth = 0.4) +
  scale_fill_gradient(low = "#14517C", high = "#34B8CB") +
  coord_cartesian(ylim = c(min1 - 0.15, max1 + 0.1)) +
  theme_classic() +
  labs(x = "Potential Therapeutic Drugs", 
       y = "Normalized CMap Score",
       title = "Potential Therapeutic Drugs") +
  geom_text(aes(label = sprintf("%.3f", CMap_Score)), 
            vjust = 1.5, color = "black", size = 4, fontface = "bold") +
  theme(
    axis.text.x = element_text(angle = -90, vjust = 0.5, hjust = 0, size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.title.x = element_blank(), # 避免与旋转的药物名字冲突
    axis.title.y = element_text(size = 13, face = "bold", margin = margin(r = 12)),
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold", margin = margin(b = 15)),
    axis.ticks.x = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6),
    legend.position = "none"
  )

print(p1)
dev.off()
# Cluster 2 分析与可视化
gct_file2 <- "cluster2.gct"
gct_data2 <- read.delim(gct_file2, skip = 2, header = TRUE, stringsAsFactors = FALSE)

gct_data2 <- gct_data2[gct_data2$id != "desc", ]

all_drugs2 <- gct_data2 %>%
  filter(pert_type == "trt_cp") %>%
  mutate(norm_cs = as.numeric(norm_cs)) %>%
  group_by(pert_iname) %>%
  summarise(CMap_Score = min(norm_cs, na.rm = TRUE)) %>%
  arrange(CMap_Score)

# 导出前 50 个药物的 CSV
top_50_2 <- all_drugs2 %>% slice_head(n = 50)
write.csv(top_50_2, "cluster2_Top50_drugs.csv", row.names = FALSE)

# 截取前 10 用于画图
top_10_2 <- all_drugs2 %>% slice_head(n = 10)
min2 <- min(top_10_2$CMap_Score)
max2 <- max(top_10_2$CMap_Score)

pdf("cluster2_潜在靶向药物预测.pdf", width = 6.5, height = 5.5)

p2 <- ggplot(top_10_2, aes(x = reorder(pert_iname, CMap_Score), y = CMap_Score, fill = CMap_Score)) +
  geom_bar(stat = "identity", width = 0.65, color = "black", linewidth = 0.4) +
  scale_fill_gradient( low = "#14517C", high = "#34B8CB") +
  coord_cartesian(ylim = c(min2 - 0.15, max2 + 0.1)) +
  theme_classic() +
  labs(x = "Potential Therapeutic Drugs", 
       y = "Normalized CMap Score",
       title = "Potential Therapeutic Drugs") +
  geom_text(aes(label = sprintf("%.3f", CMap_Score)), 
            vjust = 1.5, color = "black", size = 4, fontface = "bold") +
  theme(
    axis.text.x = element_text(angle = -90, vjust = 0.5, hjust = 0, size = 11, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.title.x = element_blank(), # 避免与旋转的药物名字冲突
    axis.title.y = element_text(size = 13, face = "bold", margin = margin(r = 12)),
    plot.title = element_text(hjust = 0.5, size = 15, face = "bold", margin = margin(b = 15)),
    axis.ticks.x = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6),
    legend.position = "none"
  )

print(p2)
dev.off()
#### SECTION 21: TF-Gene-miRNA Regulatory Network ####
# NetworkAnalyst data: ChEA3 (TF-Gene) and TarBase v9.0 (miRNA-Gene) interactions
if (!requireNamespace("jsonlite", quietly = TRUE)) install.packages("jsonlite")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(jsonlite)
library(dplyr)
setwd("./data")
setwd("TF-Gene-miRNA网络")
json0 <- fromJSON("networkanalyst_0.json")
nodes0 <- json0$elements$nodes$data
edges0 <- json0$elements$edges$data

edges0_clean <- edges0 %>%
  left_join(nodes0 %>% select(id, SourceName = name), by = c("source" = "id")) %>%
  left_join(nodes0 %>% select(id, TargetName = name), by = c("target" = "id")) %>%
  select(Source = SourceName, Target = TargetName) %>%
  mutate(Interaction = "TF-Gene")

json1 <- fromJSON("networkanalyst_1.json")
nodes1 <- json1$elements$nodes$data
edges1 <- json1$elements$edges$data

edges1_clean <- edges1 %>%
  left_join(nodes1 %>% select(id, SourceName = name), by = c("source" = "id")) %>%
  left_join(nodes1 %>% select(id, TargetName = name), by = c("target" = "id")) %>%
  select(Source = SourceName, Target = TargetName) %>%
  mutate(Interaction = "miRNA-Gene")

all_edges <- bind_rows(edges0_clean, edges1_clean)

node_degree <- data.frame(name = c(all_edges$Source, all_edges$Target)) %>%
  count(name, name = "Degree")

core_genes <- c("RPS27P4", "DUX4", "NPC2", "PPM1H", "RELA", "VIP")

node_info <- node_degree %>%
  mutate(Type = case_when(
    name %in% core_genes ~ "Core Gene",
    grepl("hsa-", name) ~ "miRNA",
    TRUE ~ "TF"
  )) %>%
  filter(Degree >= 2)

final_edges <- all_edges %>%
  filter(Source %in% node_info$name & Target %in% node_info$name)

write.csv(final_edges, "Cytoscape_Edge_Table.csv", row.names = FALSE, quote = FALSE)
write.csv(node_info, "Cytoscape_Node_Table.csv", row.names = FALSE, quote = FALSE)



#### SECTION 22: R Package Version Report ####
# Outputs version table for reproducibility
# 定义你代码中用到的所有重要核心包
my_packages <- c(
  "GEOquery", "limma", "impute", "WGCNA", "ConsensusClusterPlus",
  "clusterProfiler", "org.Hs.eg.db", "GSVA", "randomForest", "glmnet", 
  "e1071", "sigFeature", "rms", "pROC", "ggplot2", "pheatmap", "linkET", "ggpubr"
)

# 提取并打印版本号
pkg_versions <- sapply(my_packages, function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    as.character(packageVersion(pkg))
  } else {
    "Not Installed / Error"
  }
})

# 生成漂亮的表格输出
version_table <- data.frame(Package = names(pkg_versions), Version = pkg_versions, row.names = NULL)
print(version_table)
 write.csv(version_table, "R_Package_version_table.csv", row.names = FALSE)

