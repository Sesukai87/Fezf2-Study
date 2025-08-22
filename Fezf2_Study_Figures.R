library(Seurat)
library(scCustomize)
library(harmony)
library(ggplot2)
library(viridis)
library(hrbrthemes)

#Harmony Integration 
merged <- readRDS("~/merged_fez_study")
merged <- NormalizeData(merged)
merged <- FindVariableFeatures(merged)
merged <- ScaleData(merged)
merged <- ScaleData(merged)
merged <- RunPCA(merged)
merged <- RunHarmony(merged, group.by.vars = "SampleID", verbose = FALSE)
ElbowPlot(merged, ndims = 50, reduction = "harmony")
merged <- RunUMAP(merged, dims = 1:20, reduction = "harmony")
merged <- FindNeighbors(merged, dims = 1:20, reduction = "harmony")
merged <- FindClusters(merged)
merged <- SetIdent(merged, value = "seurat_clusters")


#Identify Clusters
merged <- RenameIdents(merged, `28` = "Microglia", `17` = "CRN", `8` = "IN-LGE", `18` = "IPC-EN", `13` = "IPC-EN", `15` = "Prog-Hem", `25` = "Prog-Glia", `23` = "Prog-IN", `20` = "Prog-EN", `22` = "RBC", `36` = "RBC", `12` = "Vascular_Fibro", `32` = "NC", `11` = "IPC-EN", `7` = "Prog-EN", `11` = "IPC-EN", `14` = "Prog-EN", `0` = "Prog-EN", `19` = "Prog-EN", `6` = "Prog-EN", `4` = "Prog-EN", `5` = "Prog-EN", `31` = "Prog-EN", `16` = "Prog-EN", `24` = "Prog-EN", `3` = "EN-NB-CP", `2` = "EN-CP", `1` = "EN-CP", `33` = "EN-CP", `21` = "EN-PP", `10` = "EN-PP", `35` = "Unknown", `29` = "EN-HPT", `9` = "EN-PP", `30` = "EN-PP", `27` = "IPC-EN", `34` = "IPC-EN", `26` = "EN-PP")
##Modules
Glutamatergic_neuron_markers <- c("NEUROD2", "NEUROD6", "SLC17A7", "SLC17A6", "TBR1", "EOMES", "RBFOX3")
GABAergic_neuron_markers <- c("GAD2", "GAD1", "SLC32A1", "DLX6-AS1", "DLX1", "DLX2", "DLX5", "DLX6", "ARX", "NRXN3")
CRN_markers <- c("RELN", "EBF3", "LHX5", "LHX1", "TP73", "SLC17A6", "TBR1", "MAB21L1", "CALB2", "CXCR4", "PCSK1N")
ET_markers <- c("FEZF2", "CRYM", "LMO7", "BCL11B")  
L6CT_markers <- c("FOXP2", "TLE4", "ZFPM2")          
L6b_markers <- c("NXPH4" , "CTGF", "NR4A2", "ST18", "FBXW7")
IT_markers <- c("SATB2", "CUX2", "POU3F1", "SMAD3", "RORB", "CUX1", "POU3F2", "POU3F3", "NECAB1")
IPC_EN_markers <- c("EOMES", "NEUROD4", "NEUROG2", "PPP1R17", "NEUROD1", "NHLH1")
CGE_markers <- c("ADARB2", "CALB2", "VIP", "CCK", "HTR3A", "NR2F1", "NR2F2")
LGE_markers <- c("MEIS2", "ISL1", "EBF1", "SP8", "SIX3", "PBX3", "TSHZ1", "ZNF503")
MGE_markers <- c("LHX6", "LHX8", "NKX2-1", "SST", "PVALB")


merged2 <- JoinLayers(merged)
merged2 <- AddModuleScore(merged2,
                          features = list(Glutamatergic_neuron_markers),
                          name="Glutamatergic_neuron")
merged$Glutamatergic_neuron_score <- merged2$Glutamatergic_neuron1
merged2 <- AddModuleScore(merged2,
                          features = list(GABAergic_neuron_markers),
                          name="GABAergic_neuron")
merged$GABAergic_neuron_score <- merged2$GABAergic_neuron1
merged2 <- AddModuleScore(merged2,
                          features = list(GABAergic_neuron_markers),
                          name="GABAergic_neuron")
merged$GABAergic_neuron_score <- merged2$GABAergic_neuron1

merged2 <- AddModuleScore(merged2,
                          features = list(ET_markers),
                          name="ET")
merged$ET_neuron_score <- merged2$ET1

merged2 <- AddModuleScore(merged2,
                          features = list(L6CT_markers),
                          name="L6CT")
merged$L6CT_neuron_score <- merged2$L6CT1

merged2 <- AddModuleScore(merged2,
                          features = list(L6b_markers),
                          name="L6b")
merged$L6b_neuron_score <- merged2$L6b1

merged2 <- AddModuleScore(merged2,
                          features = list(IT_markers),
                          name="IT")
merged$IT_neuron_score <- merged2$IT1

merged2 <- AddModuleScore(merged2,
                          features = list(IPC_EN_markers),
                          name="IPC")
merged$IPC_EN_score <- merged2$IPC1

merged2 <- AddModuleScore(merged2,
                          features = list(CGE_markers),
                          name="CGE")
merged$CGE_score <- merged2$CGE1

merged2 <- AddModuleScore(merged2,
                          features = list(LGE_markers),
                          name="LGE")
merged$LGE_score <- merged2$LGE1

merged2 <- AddModuleScore(merged2,
                          features = list(MGE_markers),
                          name="MGE")
merged$MGE_score <- merged2$MGE1


#Identify Consensus Clusters Based on Module Scores
Celltype <- as.character(Idents(merged))
In <- as.character(merged$GABAergic_neuron_score)
Ex <- as.character(merged$Glutamatergic_neuron_score)
IP <- as.character(merged$IPC_EN_score)
ET <- as.character(merged$ET_neuron_score)
IT <- as.character(merged$IT_neuron_score)
MGE <- as.character(merged$MGE_score)
LGE <- as.character(merged$LGE_score)
names(Celltype) <- colnames(merged)
names(In) <- colnames(merged)
names(Ex) <- colnames(merged)
names(IP) <- colnames(merged)
names(ET) <- colnames(merged)
names(IT) <- colnames(merged)
names(MGE) <- colnames(merged)
names(LGE) <- colnames(merged)
consensusClusterLabels <- Celltype
consensusClusterLabels[names(which(Celltype == "EN-PP" & In > 0.25 & Ex < 0.25))] <- "IN-LGE"
consensusClusterLabels[names(which(Celltype == "IPC-EN" & In > 0.75 & Ex < 0.25 & IP < 0.25))] <- "IN-LGE"
consensusClusterLabels[names(which(Celltype == "IPC-EN" & In > 0.75 & Ex < 0.25 & IP > 0.25))] <- "Prog-IN"
consensusClusterLabels[names(which(consensusClusterLabels == "IN-LGE" & MGE > 0 & LGE <= 0))] <- "IN-MGE"
consensusClusterLabels[names(which(Celltype == "EN-CP" & IP > 0.5))] <- "EN-NB-CP"
consensusClusterLabels[names(which(Celltype == "EN-PP" & IP > 0.5))] <- "EN-NB-PP"
consensusClusterLabels[names(which(Celltype == "EN-CP" & ET > 1.0 & IT < 0.75))] <- "EN-CP-ET"
consensusClusterLabels[names(which(Celltype == "EN-CP" & ET < 1.0 & IT > 0.75))] <- "EN-CP-IT"
merged$Consensus_type <- consensusClusterLabels


#Dimplot and Featureplots
custom_colors <- DiscretePalette_scCustomize(n = 21, palette = "varibow") 
DimPlot_scCustom(merged, group.by = "Sample_Group", pt.size = 1, colors_use = c("red", "blue", "cyan", "orange", "green", "black"))
DimPlot_scCustom(merged, group.by = "Consensus_type", pt.size = 1, colors_use = custom_colors)
FeaturePlot_scCustom(merged, pt.size = 1, features = c("VIM", "SOX2-OT", "EOMES", "TBR1", "RBFOX3", "SLC17A6", "LHX5", "FEZF2"))

#Remove Non-Neural/Dataset-Specfic Clusters
merged2 <- subset(merged2, Consensus_type != "IN-MGE" & Consensus_type != "Microglia" & Consensus_type != "EN-HPT" & Consensus_type != "NC" & Consensus_type != "Prog-Glia" & Consensus_type != "Prog-IN" & Consensus_type != "RBC"& Consensus_type != "Vascular_Fibro", Consensus_type != "Unknown", Consensus_type != "EN-CP-ET" & Consensus_type != "EN-CP-IT")



#Correlation Heatmap
merged2 <- SetIdent(merged2, value = "SampleID")
merged2 <- RenameIdents(merged2, `BRC2006` = "GW10-12-Fetal", `BRC2061` = "GW8.9-Fetal", `BRC2114` = "GW8.9-Fetal", `BRC2191` = "GW8.9-Fetal", `new_minus_18a` = "3W-IPSC-Der-minus", `new_minus_18a12` = "3W-IPSC-Der-minus", `new_plus_18a` = "3W-IPSC-Der-plus", `new_plus_18a12` = "3W-IPSC-Der-plus", `old_plus_18a12_1` = "3W-IPSC-Der-plus", `old_plus_18a12_2` = "3W-IPSC-Der-plus", `XDD:348` = "GW7-7.5-Fetal", `XDD:351` = "GW14-16-Fetal", `XDD:385` = "GW14-16-Fetal", `XDD:400` = "GW7-7.5-Fetal", `XHU:292` = "GW10-12-Fetal", `XHU:297` = "GW10-12-Fetal", `XHU:307` = "GW10-12-Fetal")
merged2$PB_Group2 <- Idents(merged2)
EN_NB_PP <- subset(merged2, Consensus_type == "EN-NB-PP")
df1 <- data.frame(PB_Group=EN_NB_PP$PB_Group2)
df1$barcode <- rownames(df1)
df1 <- df1 %>% group_by(PB_Group) %>% slice_sample(n=7) #one group has only 7 cells 
merged3 <- subset(merged2, Consensus_type != "EN-NB-PP")
merged3$DS_Group <- paste(merged3$PB_Group2, merged3$Consensus_type)
df2 <- data.frame(PB_Group=merged3$DS_Group)
df2$barcode <- rownames(df2)
df2 <- df2 %>% group_by(PB_Group) %>% slice_sample(n=25) #  sample with 25 cells of each group
c <- c(df1$barcode, df2$barcode)
Downsampled <- subset(merged2, cells = c)
gc()
Downsampled <- NormalizeData(Downsampled)
Downsampled <- FindVariableFeatures(Downsampled)
pseudobulk = AggregateExpression(Downsampled,assays="RNA", return.seurat=T, group.by=c("PB_Group2"))
pseudobulk <- subset(pseudobulk, features = VariableFeatures(Downsampled))
colnames(pseudobulk) <- c("GW10-12-Fetal", "GW8.9-Fetal", "3W-IPSC-Der-minus", "3W-IPSC-Der-plus", "GW7-7.5-Fetal", "GW14-16-Fetal")
df <- as.data.frame(pseudobulk@assays$RNA@layers$data)
colnames(df) <- colnames(pseudobulk)
rownames(df) <- rownames(pseudobulk)
df <- df[c("3W-IPSC-Der-minus", "3W-IPSC-Der-plus", "GW7-7.5-Fetal", "GW8.9-Fetal", "GW10-12-Fetal", "GW14-16-Fetal")]
cor_df <- round(cor(df), 2)
melted_cor <- melt(cor_df)
ggplot(data = melted_cor, aes(x=Var1, y=Var2, fill=value)) + 
  geom_tile() +
  geom_text(aes(Var2, Var1, label = value), size = 5) +
  scale_fill_gradient2(low = "blue", high = "red",
                       limit = c(0,1), name="Correlation") +
  theme(axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        panel.background = element_blank())+RotatedAxis()+theme(axis.text.x=element_text(size=20),axis.text.y=element_text(size=20)) 


#Proportion Barchart
#data <- as.data.frame(table(merged2$PB_Group2, merged2$Consensus_type))
data <- as.data.table(merged2@meta.data)
data$PB_Group2 <- forcats::fct_relevel(data$PB_Group2, "3W-IPSC-Der-minus", "3W-IPSC-Der-plus", "GW7-7.5-Fetal", "GW8.9-Fetal", "GW10-12-Fetal", "GW14-16-Fetal")
data2 <- data[, .(n = .N), keyby = .(PB_Group, Consensus_type)][, freq := prop.table(n), by = "PB_Group"][]
data2 <- as.data.frame(data2)
ggplot(data2, aes(fill=Consensus_type, y=freq, x=Consensus_type)) + 
  geom_bar(position="dodge", stat="identity") +
  scale_fill_viridis(discrete = T, option = "E") +
  ggtitle("Cell Subtype Proportion Per Sample Type") +
  facet_wrap(~PB_Group, nrow = 5, ncol = 4) +
  theme_ipsum() +
  theme(legend.position="none") +
  xlab("") +RotatedAxis()+theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=15)) 