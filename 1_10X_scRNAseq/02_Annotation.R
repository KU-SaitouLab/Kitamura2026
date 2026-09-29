# R version 4.3.1 (2023-06-16)
# data.table_1.14.8
# gplots_3.2.0
# gridExtra_2.3
# knitr_1.43
# Matrix_1.6-1
# patchwork_1.1.3
# pheatmap_1.0.12
# plotly_4.10.2
# RColorBrewer_1.1.3
# scales_1.2.1 
# scater_1.28.0 
# Seurat_4.3.0.1
# SeuratWrappers_0.3.1
# tidyverse_2.0.0
# viridis_0.6.4
# RECODE https://github.com/yusuke-imoto-lab/RECODE

## import files 
## in vivo female germ cells at 11W (Mizuta et al., 2020)
## in vivo female germ cells at 7wpf, 9wpf, 10wpf, 13wpf, and 16wpf (Chitiashvili et al., 2020)

seu1<-readRDS("vivo_1.rds")
seu2<-readRDS("3_batch_correct.rds")
seu3<-readRDS("vivo_2.rds")

## combine vivo and vitro germ data

seu2<-subset(seu2,seurat_clusters%in%c("2","7")==FALSE) #subtract "iPSC clusters"
seurat<-merge(seu1,c(seu2,seu3))

sample<-c("11W","7wpf","9wpf","10wpf","13wpf","16wpf",
          "1390G3526_ag77", "1390G3526_ag119", "NCLCN261_ag75", "NCLCN261_ag121","NCLCN261_ag19W","NCLCN12_ag19W","XCL4_ag91")

## merge data using recode

nUMI<-seurat$nCount_RNA
nGene<-seurat$nFeature_RNA
data<-seurat[["RNA"]]@counts %>% as.matrix() %>% t()

screcode <- reticulate::import(module="screcode.screcode")
recode<-screcode$RECODE()
data_scRECODE <- recode$fit_transform(data)
rownames(data_scRECODE)<-colnames(seurat)
colnames(data_scRECODE)<-rownames(seurat)

seurat[["RNA"]]@counts<-data_scRECODE %>% t() %>% Matrix(sparse=TRUE)
seurat$nCount_RNA<-nUMI
seurat$nFeature_RNA<-nGene

## normalization

seurat<-NormalizeData(seurat,normalization.method = "LogNormalize", scale.factor=100000)

## fast MNN

n_hvg <- 2000
pcs <-50

seurat <- FindVariableFeatures(seurat, selection.method = "vst", nfeatures = n_hvg)

seurat <- SplitObject(seurat, split.by = "sample")

seurat <- RunFastMNN(object.list = seurat,
                   merge.order=list(list("7wpf","9wpf","10wpf","11W","13wpf","16wpf"),
                   list("1390G3526_ag77","NCLCN261_ag75","XCL4_ag91","1390G3526_ag119","NCLCN261_ag121","NCLCN12_ag19W","NCLCN261_ag19W")),
                   features=n_hvg, d=100)

seurat <- FindNeighbors(seurat,reduction = "mnn",dims=1:pcs)

seurat <- FindClusters(seurat,resolution=1.0)

## sub-cluster the clusters 8 and 10

seurat@meta.data$cluster<-seurat@meta.data$RNA_snn_res.1 %>% as.character()

a1 <- c("8","10")
s<-subset(seurat,RNA_snn_res.1%in%a1)
s<-FindNeighbors(s,reduction="mnn",dims=1:pcs)
s<-FindClusters(s,resolution=1.2) 

seurat$cluster[colnames(s)]<-paste0("17.",s$RNA_snn_res.1.2)

seurat$cluster_sd <-seurat$cluster

use.switch<-function(x)
{
  lapply(x,function(y){
    switch(y,
           "6"="M1",
           "1"="M2",
           "3"="M3",
           "0"="M4",
           "4"="M5",
           "2"="M6",
           "5"="M7",
           "7"="M8",
           "13"="M9",
           "11"="PL1",
           "9"="PL2",
           "14"="PL3",
           "17.0"="L1",
           "17.1"="L1",
           "17.2"="L1",
           "17.3"="L1",
           "17.4"="L1",
           "12"="L2",
           "17.6"="L3",
           "17.5"="L4",
           "17.7"="ZP",
           "16"="D",
           "15"="U",
           y
    )
  }) %>% unlist()
}

seurat$cluster_sd <-seurat$cluster_sd %>% 
  as.character() %>% 
  use.switch() %>% 
  factor(levels=c(paste0("M",1:9),paste0("PL",1:3),paste0("L",1:4),"ZP","D","U"))
  
seurat$cluster_sd2<-as.character(seurat$cluster_sd) %>%
  gsub("[0-9]","",.) %>% 
  factor(levels=c("iPS","M","PL","L","ZP","D","U"))
  
Idents(seurat)<-seurat$cluster_sd

seurat$cluster_sub <- seurat$cluster
seurat$cluster <- seurat$cluster_sd
seurat$cluster2 <- seurat$cluster_sd2

seurat$cluster_sd <- NULL
seurat$cluster_sd2 <- NULL

use.switch<-function(x)
{
  lapply(x,function(y){
    switch(y,
           "11W"="vivo1",
           "7wpf"="vivo2",
           "9wpf"="vivo2",
           "10wpf"="vivo2",
           "13wpf"="vivo2",
           "16wpf"="vivo2",
           "1390G3526_ag77"="G526",
           "1390G3526_ag119"="G526",
           "NCLCN261_ag75"="N261",
           "NCLCN261_ag121"="N261",
           "NCLCN261_ag19W"="N261",
           "NCLCN12_ag19W"="N012",
           "XCL4_ag91"="X253",
           y
    )
  }) %>% unlist()
}
seurat$sample2<-as.character(seurat$sample) %>% 
  use.switch() %>% 
  factor(levels=c("vivo1","vivo2","G526","N261","N012","X253"))
  
saveRDS(seurat, file = "germ_recode.rds")

## cell cycle annotation (as described in Mizuta et al., 2022)

S <- c("MSH2","CDCA7","POLA1","CDC45","PRIM1","GINS2","CENPU","PCNA","GMNN","SLBP","RRM2","CLSPN","FEN1","HELLS","NASP","RAD51",
       "CDC6","RFC2","TIPIN","UBR7","EXO1","DTL","RRM1","CHAF1B","DSCC1","TYMS","UNG","WDR76","MCM4","MCM6","UHRF1","RAD51AP1",
       "E2F8","BLM","POLD3","ATAD2","USP1","POLR1B","MRPL36","MCM7","MCM5", "CCNE2")
G2M <- c("HMGB2","CDK1","NUSAP1","UBE2C","BIRC5","TPX2","TOP2A","NDC80","CKS2","NUF2","CKS1B","MKI67","TMPO","CENPF","TACC3","FAM64A","SMC4",
         "CCNB2","CKAP2L","CKAP2","AURKB","BUB1","KIF11","ANP32E","TUBB4B","GTSE1","KIF20B","HJURP","CDCA3","CDC20","TTK","CDC25C",
         "KIF2C","RANGAP1","NCAPD2","DLGAP5","CDCA2","CDCA8","ECT2","KIF23","HMMR","AURKA","PSRC1","ANLN","LBR","CKAP5","CENPE","CTCF","NEK2",
         "G2E3","GAS2L3","CBX5","CENPA","JPT1","PIMREG")
Meiosis <- c("AGO4", "ATM", "SYCP1", "TOPBP1", "MYBL1", "MRE11", "MAEL", "CCDC36", "MSH4", "MEIOB", "C11orf80", "DMC1", 
             "M1AP", "DDX4", "REC8", "CCNE2", "MSH5", "MOV10L1", "BTBD18", "TEX11", "SUN1", "SPO11", "RNF212", "DMRTC2", "MEIOC", "UBB", "HFM1", 
             "CNTD1", "TDRD9", "UBR2", "RMI1", "TEX12", "CPEB1", "MEI1", "CEP63", "CCDC155", "SYCE2", "ANKRD31",  "SYCE1", "BRCA2", "C14orf39", 
             "TEX15", "CCNB1IP1",  "MCMDC2", "SYCE3", "PRDM9", "RAD21L", "HORMAD11")

cellcycle<-data.frame(gene=c(S,G2M,Meiosis),
                      stage=c(rep("S",length(S)),rep("G2M",length(G2M)),rep("Meiotic prophase I",length(Meiosis))))
fun<-function(x){
  unique(x) %>% 
    length()
}

a<-cellcycle[cellcycle$gene%in%cellcycle$gene[duplicated(cellcycle$gene)],] %>% 
  arrange(gene) %>% 
  group_by(gene) %>% 
  summarise(freq=fun(stage)) %>% 
  filter(freq>1)

cellcycle<-filter(cellcycle,duplicated(gene)==F) %>% 
  filter(gene%in%a$gene==FALSE) %>% 
  filter(gene%in%rownames(seurat))

CellCycleScoring. <- function(
    object,
    s.features,
    g2m.features,
    meiosis.features,
    ctrl = NULL,
    set.ident = FALSE,
    ...
){
  name <- 'Cell.Cycle'
  features <- list('S' = s.features, 'G2M' = g2m.features, 'Meiosis' = meiosis.features)
  if (is.null(x = ctrl)) {
    ctrl <- min(vapply(X = features, FUN = length, FUN.VALUE = numeric(length = 1)))
  }
  object.cc <- AddModuleScore(
    object = object,
    features = features,
    name = name,
    ctrl = ctrl,
    ...
  )
  cc.columns <- grep(pattern = name, x = colnames(x = object.cc[[]]), value = TRUE)
  cc.scores <- object.cc[[cc.columns]]
  rm(object.cc)
  # CheckGC()
  assignments <- apply(
    X = cc.scores,
    MARGIN = 1,
    FUN = function(scores, null = 'G1') {
      if (all(scores < 0)) {
        return(null)
      } else {
        if (length(which(x = scores == max(scores))) > 1) {
          return('Undecided')
        } else {
          return(names(features)[which(x = scores == max(scores))])
        }
      }
    }
  )
  cc.scores <- merge(x = cc.scores, y = data.frame(assignments), by = 0)
  colnames(x = cc.scores) <- c('rownames', paste0(names(features),".Score"), 'Phase')
  rownames(x = cc.scores) <- cc.scores$rownames
  cc.scores <- cc.scores[, c(paste0(names(features),".Score"), 'Phase')]
  object[[colnames(x = cc.scores)]] <- cc.scores
  if (set.ident) {
    object[['old.ident']] <- Idents(object = object)
    Idents(object = object) <- 'Phase'
  }
  return(object)
}

filtered_cellcycle<-cellcycle
seurat <- CellCycleScoring.(seurat, 
                            s.features = filtered_cellcycle$gene[filtered_cellcycle$stage%in%c("S")],
                            g2m.features = filtered_cellcycle$gene[filtered_cellcycle$stage%in%c("G2M")],
                            meiosis.features = filtered_cellcycle$gene[filtered_cellcycle$stage%in%c("Meiotic prophase I")])
seurat$Phase<-factor(seurat$Phase,
                     levels=c("G1","S","G2M","Meiosis"),
                     labels=c("G1","S","G2M","Meiotic prophase I"))

cellcycle_pal<-c("#1F77B4", "#FF7F0E", "#2CA02C","red") %>% 
  setNames(.,c("G1","S","G2M","Meiotic prophase I"))

DimPlot(seurat,group.by="Phase",reduction="umap", pt.size = 0.3)+
  scale_color_manual(values=cellcycle_pal)

saveRDS(seurat, file = "germ_recode.rds")


## merge recode(-) data with "iPSC" clusters

seu1<-readRDS("vivo_1.rds")
seu2<-readRDS("3_batch_correct.rds")
seu3<-readRDS("vivo_2.rds")

seurat<-NormalizeData(seurat, normalization.method = "LogNormalize", scale.factor = 100000)

saveRDS(seurat, file = "germ_iPSC_worecode.rds")
