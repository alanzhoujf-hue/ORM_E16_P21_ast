#ordinal regression for all E16 to P21 astrocytes
library(Seurat)
library(dplyr)
library(harmony)
library(Matrix)
library(scico)
library(dplyr)
library(ggplot2)
library(bmrm)
library(wesanderson)
library(RColorBrewer)
library(ComplexHeatmap)
library(SingleCellExperiment)

my36colors <- c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
                '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
                '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
                '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
                '#712820', '#DCC1DD', '#CCE0F5', '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
                '#968175'
)

subset8 <- readRDS("/Users/zhouji/Desktop/Ast_dev/datasets/subset_8_dims15_subsetted_metamodified_wtihmonocle3peudotime.rds")
table(subset8$ages)
E16_P4 <- subset(subset8, subset=ages %in% c("E16", "E17", "E18", "P1", "P4", "P7"))
table(E16_P4$ages)
P7_14_21_adult <- readRDS("/Volumes/RICHI 4/Alan drive/P7 to adult scRNAseq integration/P7_14_21_adult.rds")

table(P7_14_21_adult$id)

P7_14_21 <- subset(P7_14_21_adult, subset=id %in% c("P14_query", "P21"))

E16_P21 <- merge(x=E16_P4, y=P7_14_21)
E16_P21 <- NormalizeData(E16_P21) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=T)

table(E16_P21$ages)
id <- E16_P21@meta.data$id 
a <-as.data.frame(id)
table(a$id)
a$age <- E16_P21@meta.data$age
table(a$age)

for (i in 1:length(a$id)) {
  if (a$id[i] %in% c("P14_query")) {
    a$age[i] <- "P14"
  } else if (a$id[i] %in% "P21") {
    a$age[i] <- "P21"
  } else {
    a$age[i] <- a$age[i]
  }
}

table(a$age)

E16_P21@meta.data$age_merge <- a$age

table(E16_P21$age_merge)

Idents(E16_P21) <- "age_merge"

Idents(E16_P21)

table(E16_P21$orig.ident)

E16_P21 <- RunHarmony(E16_P21, group.by.vars = "orig.ident", lambda = 0.1)

#E16_P21 <- RunUMAP(E16_P21, reduction = "harmony", dims = 1:30, min.dist = 0.6, return.model = T)

E16_P21 <- RunUMAP(E16_P21, reduction = "harmony", dims = 1:20, min.dist = 0.6, return.model = F)
#E16_P21 <- RunUMAP(E16_P21, reduction = "harmony", dims = 1:15, min.dist = 0.6, return.model = F)


DimPlot(E16_P21, reduction = "umap", label=T, label.size = 2, group.by = "age_merge")

E16_P21 <- FindNeighbors(E16_P21, reduction = "harmony", dims = 1:15)

E16_P21 <- FindClusters(object = E16_P21, res=0.5)

DimPlot(E16_P21, reduction = "umap", label=T, label.size = 2, group.by = "age_merge")
DimPlot(E16_P21, reduction = "umap", label=T, label.size = 2, group.by = "seurat_clusters")


FeaturePlot(E16_P21,reduction = "umap", features = c("Egfr"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

FeaturePlot(E16_P21,reduction = "umap", features = c("Olig2"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

FeaturePlot(E16_P21,reduction = "umap", features = c("Serpinf1"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)



FeaturePlot(E16_P21,reduction = "umap", features = c("Slc7a10"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

FeaturePlot(E16_P21,reduction = "umap", features = c("Gfap"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

FeaturePlot(E16_P21,reduction = "umap", features = c("Igfbp2", "Grm5", "Slc6a11", "Gfap"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

FeaturePlot(E16_P21,reduction = "umap", features = c("Sfrp1"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

FeaturePlot(E16_P21,reduction = "umap", features = c("S100a6", "Igfbp5", "Serpinf1"), cols = c("lightgrey","red3"),
            pt.size = 0.1, label = T, label.size = 2)

saveRDS(E16_P21, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21.rds")

#label transfer from P7 to E16_P21
#P7 <- readRDS("/Users/zhouji/Desktop/Ast_dev/datasets/P7_tips.rds")
#table(P7$ident.type)
#DefaultAssay(P7) <- "RNA"

#anchors <- FindTransferAnchors(reference = P7, query = E16_P21,
                                   #recompute.residuals=F, dims = 1:30, k.anchor = 100)

table(subset8_E16_P7$ident.type)
E16_P21 <- readRDS("/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21.rds")
subset8 <- readRDS("/Users/zhouji/Desktop/Ast_dev/datasets/subset_8_dims15_subsetted_metamodified_wtihmonocle3peudotime.rds")
table(subset8$ages)
subset8_E16_P7 <- subset(subset8, subset = ages %in% c("E16", "E17", "E18", "P1", "P4", "P7"))
DefaultAssay(subset8_E16_P7) <- "RNA"
DefaultAssay(E16_P21) <- "RNA"
rm(E16_P4, P7_14_21, P7_14_21_adult, subset8)

anchors_2 <- FindTransferAnchors(reference = subset8_E16_P7, query = E16_P21,
                               recompute.residuals=F, dims = 1:30, k.anchor = 100)

#predictions_cluster <- TransferData(anchorset = anchors, refdata = P7$ident.type, dims = 1:30)
table(subset8_E16_P7$ident.type)
#merge pro_e pro_l im_ast

ident.type <- as.data.frame(subset8_E16_P7$ident.type)
for (i in 1:length(ident.type$`subset8_E16_P7$ident.type`)) {
  if (ident.type$`subset8_E16_P7$ident.type`[i] %in% c("im_ast", "pro_e", "pro_l")) {
    ident.type$ident.type.merge[i] <- "im_ast"
  } else {
    ident.type$ident.type.merge[i] <- ident.type$`subset8_E16_P7$ident.type`[i]
  }
}

table(ident.type$ident.type.merge)

subset8_E16_P7@meta.data$ident.type.merge <- ident.type$ident.type.merge

predictions_ident.type <- TransferData(anchorset = anchors_2, refdata = subset8_E16_P7$ident.type.merge, dims = 1:30)


subtype <- P7@meta.data$ident.type 
a <-as.data.frame(subtype)
table(a$subtype)


for (i in 1:length(a$subtype)) {
  if (a$subtype[i] %in% c("L1_Ast", "LL_Ast", "UL_Ast_1")) {
    a$lineage[i] <- "Olig2_lin"
  } else if (a$subtype[i] %in% c("UL_Ast_2", "WM_Ast")) {
    a$lineage[i] <- "S100a11_lin"
  } else {
    a$lineage[i] <- a$subtype[i]
  }
}

table(a$lineage)
P7@meta.data$lineage <- a$lineage

predictions_cluster_lineage <- TransferData(anchorset = anchors, refdata = P7$lineage, dims = 1:30)

E16_P21 <- AddMetaData(E16_P21, metadata = predictions_cluster)

E16_P21 <- AddMetaData(E16_P21, metadata = predictions_cluster_lineage)

E16_P21 <- AddMetaData(E16_P21, metadata = predictions_ident.type)


DimPlot(E16_P21, reduction="umap", group.by = "predicted.id", pt.size = 0.2, cols = my36colors)



table(E16_P21$predicted.id, E16_P21$age_merge)

# Define the levels for the factor
levels_order <- c("E16", "E17", "E18", "P1", "P4", "P7", "P14", "P21")

# Create a factor with the specified levels
categories <- factor(c("E16", "E18", "P1", "P7", "P21", "P4", "E17", "P14"),
                     levels = levels_order)

# Create shades of a single color (e.g., blue)
shades <- colorRampPalette(c("lightblue", "blue"))(length(levels_order))

# Plot each level with its corresponding shade
plot(1:length(levels_order), rep(1, length(levels_order)), pch = 19, 
     col = shades, cex = 3, xlab = "Category", ylab = "", 
     xaxt = "n", main = "Factor Levels with Different Shades")
axis(1, at = 1:length(levels_order), labels = levels_order)

# Add legend
legend("topright", legend = levels_order, fill = shades, title = "Categories")

E16_P21$age_merge <- factor(
  E16_P21$age_merge,
  levels = c("E16", "E17", "E18", "P1", "P4", "P7", "P14", "P21")
)

shades <- colorRampPalette(c("lightblue", "mediumblue", "darkblue"))(length(levels(E16_P21$age_merge)))

custom_shades <- c(
  "E16" = "lightblue",
  "E17" = "skyblue",
  "E18" = "deepskyblue",
  "P1" = "dodgerblue",
  "P4" = "blue",
  "P7" = "royalblue",
  "P14" = "mediumblue",
  "P21" = "darkblue"
)


DimPlot(E16_P21, reduction="umap", group.by = "age_merge", pt.size = 0.2, cols = custom_shades)

DimPlot(E16_P21, reduction="umap", group.by = "predicted.id", pt.size = 0.2, cols = custom_shades)

saveRDS(E16_P21, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_predicted.id.rds")
rm(subset8_E16_P7)

#-------------model for whole dataset 400 genes-------
x <- t(as.matrix(E16_P21@assays$RNA@counts))

y <- factor(E16_P21$age_merge, levels=c("E16","E17","E18","P1","P4","P7","P14","P21"))

ngenes <- 200

#Adjust so the training is around 60-80 iteration (ncall=)
LAMBDA <- 10e-3

#functions
ordModel <- function(X,y,...) {
  C <- costMatrix(y)
  C <- C / tabulate(y)[col(C)] / tabulate(y)
  C <- C/max(C)
  ordinalRegressionLoss(X,y,C=C)
}


feature.selected.logistic <- function(x.trn,y.trn,x.tst=x.trn,n=25,keep=NULL,LAMBDA,cv_genelist=NULL,...) {
  if (is.null(cv_genelist)) {
    x.trn <- x.trn+1
    x.trn.norm <- log2(x.trn/rowSums(x.trn))
    # x.trn.norm <- x.trn/rowSums(x.trn)/1e4
    # x.trn.norm <- log2(x.trn.norm+1e9)
    w <- nrbm(ordModel(x.trn.norm,y.trn),LAMBDA=LAMBDA)
    dir.create("Models")
    saveRDS(w, file="Models/General_model.rds")
    rk <- pmin(rank(+w,ties.method="first"),rank(-w,ties.method="first"))
    rk[colnames(x.trn) %in% keep] <- 0
    names(w) <- colnames(x.trn)
    
    for(ng in n){
      print(ng)
      x.trn.reduced <- x.trn[,rk<=ng]
      x.trn.reduced <- x.trn.reduced+1
      x.trn.reduced.norm <- log2(x.trn.reduced/rowSums(x.trn.reduced))
      w.reduced <- nrbm(ordinalRegressionLoss(x.trn.reduced.norm,y.trn),LAMBDA=LAMBDA*0.1)
      names(w.reduced) <- colnames(x.trn.reduced)
      
      saveRDS(w.reduced, file=paste0("Models/Pruned_model_",ng,"_genes.rds"))
      
      x.tst.reduced <- x.tst[,rk<=ng]
      x.tst.reduced <- x.tst.reduced+1
      x.tst.reduced.norm <- log2(x.tst.reduced/rowSums(x.tst.reduced))
      
      if(ng==n[1]){
        p <- predict(w.reduced,x.tst.reduced.norm)
      }
      attr(p,paste0("w.",ng)) <- w.reduced
      attr(p,paste0("pred.",ng)) <- as.vector(predict(w.reduced,x.tst.reduced.norm))
    }
    attr(p,"w.global") <- w
    
  }else{
    for(gen in cv_genelist){
      ngen=length(gen)/2
      x.trn.reduced <- x.trn[,gen]
      x.trn.reduced <- x.trn.reduced+1
      x.trn.reduced.norm <- log2(x.trn.reduced/rowSums(x.trn.reduced))
      w.reduced <- nrbm(ordinalRegressionLoss(x.trn.reduced.norm,y.trn),LAMBDA=LAMBDA*0.1)
      names(w.reduced) <- colnames(x.trn.reduced)
      
      x.tst.reduced <- x.tst[,gen]
      x.tst.reduced <- x.tst.reduced+1
      x.tst.reduced.norm <- log2(x.tst.reduced/rowSums(x.tst.reduced))
      
      if(setequal(gen, genelist[[1]])){
        p <- predict(w.reduced,x.tst.reduced.norm)
      }
      attr(p,paste0("w.",ngen)) <- w.reduced
      attr(p,paste0("pred.",ngen)) <- as.vector(predict(w.reduced,x.tst.reduced.norm))
    }
  }
  p
}


y0 <- feature.selected.logistic(x,y,LAMBDA=LAMBDA,n=ngenes)

plot(sort(attr(y0,"w.200")))

genelist <- lapply(ngenes, function(i) names(attr(y0, paste0("w.",i))))

#cross validation
set.seed(333)
folds <- balanced.cv.fold(y,10)

p <- lapply(levels(folds),function(g) {
  trn <- x[folds!=g,]
  y1 <- feature.selected.logistic(trn,y[folds!=g],x,LAMBDA=LAMBDA,cv_genelist = genelist)
  p1 <- lapply(ngenes, function(i){
    as.vector(attr(y1, paste0("pred.",i)))
  })
  p1 <- do.call(cbind,p1)
  colnames(p1) <- paste0(ngenes,"_genes")
  p1[folds!=g,] <- NA
  p1
})

p2 <- lapply(ngenes, function(i){
  n <- lapply(p, function(j) j[,paste0(i,"_genes")])
  n <- simplify2array(n)
  n <- rowMeans(n,na.rm=TRUE)
})

p2 <- simplify2array(p2)
colnames(p2) <- paste0("cv_",ngenes,"_genes")
p2



ngene <- 200

E16_P21$CrossVal <- p2[,paste0("cv_",ngene,"_genes")]

ggplot(E16_P21@meta.data, aes(factor(age_merge, levels=c("E16","E17","E18","P1","P4","P7","P14","P21")), CrossVal, fill=age_merge))+geom_violin()

gene.weights_E16_P21 <- data.frame(gene=names(attr(y0, paste0("w.",ngene))), w=as.vector(attr(y0, paste0("w.",ngene))))

write.csv(gene.weights_E16_P21, "/Volumes/RICHI 4/Alan drive/E16 to P21 ast/gene.weights_E16_P21.csv")


FeaturePlot(E16_P21, 
            reduction = "umap", 
            features = c("CrossVal"), 
            pt.size = 0.1, 
            label = TRUE, 
            label.size = 2) +
  scale_color_viridis_c(option = "plasma")



DefaultAssay(E16_P21)
E16_P21 <- NormalizeData(E16_P21)

FeaturePlot(E16_P21,reduction = "umap", features = c("Cntnap2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q10", max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c("Gria2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q10", max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c( "Meis2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q40")

FeaturePlot(E16_P21,reduction = "umap", features = c("Dhcr7"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q10", max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c("Gabbr2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c("Olig2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, max.cutoff = "q95")


saveRDS(E16_P21, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_pseudotime.rds")
E16_P21 <- readRDS("/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_pseudotime.rds")

#-------------plot genes along pseudotime----------
Olig2 <- FetchData(object = E16_P21, vars = c("Olig2", "CrossVal", "predicted.id"))

Gria2 <- FetchData(object = E16_P21, vars = c("Gria2", "CrossVal", "predicted.id"))

Cntnap2 <- FetchData(object = E16_P21, vars = c("Cntnap2", "CrossVal", "predicted.id"))

age <- FetchData(object = E16_P21, vars = c("Gria2","age_merge", "CrossVal", "predicted.id"))

ggplot(age, aes(x = CrossVal, y = Gria2, color = age_merge)) +
  geom_point() +
  geom_smooth(method = "loess", se = TRUE, color = "red") +
  theme_minimal() +
  labs(title = "Gria2 vs CrossVal", x = "CrossVal", y = "Gria2")



gene_common <- read.csv("/Users/zhouji/Desktop/common_all.csv", row.names = 1, header = T)

library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(plyr)
library(dplyr)
library(seriation)
library(scales)
library(doMC)
library(edgeR)


df <- GetAssayData(E16_P21, slot = 'data', assay='RNA')
df <- df[gene_common$gene,]
pd <- E16_P21$CrossVal
pd <- pd[names(pd)%in%colnames(df)]
df <- df[,order(pd)]
pd <- pd[order(pd)]
df <- df[rowSums(df)>20,]   ### Only for normal RNA object
df <- log2(edgeR::cpm(df)+1)   ### Log normalize  ####
mat <- adply(df, 1, function(x){
  return(rescale(predict(mgcv::gam(formula = x ~ s(as.numeric(pd), bs = "cs"),method = "REML")),to=c(0,1)))
}, .parallel = TRUE,.id=NULL)

row.names(mat) <- row.names(df)
mat <- mat[!is.na(rowSums(mat)),]
mat <- mat[,!is.na(colSums(mat))]

bin.matrix.rows <- function(m, bin.size) {
  splitv <- rep(1:round((ncol(m)/bin.size)), each=bin.size)
  splitv <- append(splitv, rep(NA,ncol(m)-length(splitv)))
  bmat <- t(apply(m,1, function(x) {unlist(lapply(split(x,splitv), mean))}))
  cnames <- round(unlist(lapply(split(as.integer(colnames(m)), splitv),median)))
  colnames(bmat) <- cnames
  bmat
}

mat2 <- bin.matrix.rows(mat,bin.size = 1)

indx <- max.col(mat2)
mat <- mat[order(indx),]


RNA_cluster_colors <- c('#4D9DE0','#E15554','#E1BC29','#3BB273','#7768AE','#046865')
RNA_cluster_colors <- c('#F6511D','#FFB400','#00A6ED','#054A91','#0A8754','#7D6F86',"#E5D2DD", "#53A85F", "#F1BB72", "#F3B1A0", "#D6E7A3", "#57C3F3", '#3BB273')

my36colors

Idents(E16_P21) <- "age_merge"


drawheatmap <- function(mat,object,features,cols,cluster_cols,anno.size,width,height){
  
  ra = rowAnnotation(foo = anno_mark(at = which(row.names(mat)%in%(features)), labels = row.names(mat)[which(row.names(mat)%in%unique(c(features)))],labels_gp = gpar(fontsize = anno.size)))
  col.list <- cluster_cols
  names(col.list) <- levels(object)
  idents_indx <- Idents(object)
  idents_indx <- idents_indx[match(colnames(mat),names(idents_indx))]
  
  ha = HeatmapAnnotation(cluster = idents_indx ,col = list(cluster=col.list),show_legend = T,show_annotation_name=F,annotation_legend_param=list(cluster=list(direction='vertical')))
  
  #pdf("~/Figure1G.pdf",height=height,width=width)
  hm <- Heatmap(mat, name = "Pseudotime",cluster_rows = T,cluster_columns = F,show_column_names = F,show_row_names = F,use_raster = F, right_annotation = ra,col = cols,top_annotation = ha,
                heatmap_legend_param=list(labels = c(0,100),at=c(0,1), direction = "vertical",title='% Max',legend_height = unit(height/6, "inch")))
  draw(hm, merge_legends=T, ht_gap = unit(height/2, "inch")) 
  #dev.off()
}

custom_shades <- c(
  "E16" = "lightblue",
  "E17" = "skyblue",
  "E18" = "deepskyblue",
  "P1" = "dodgerblue",
  "P4" = "blue",
  "P7" = "royalblue",
  "P14" = "mediumblue",
  "P21" = "darkblue"
)

drawheatmap(mat=mat,object=E16_P21,
            features=gene_common$gene,
            anno.size=12,
            cols=rev(brewer.pal(n = 9, name = "RdYlBu")),
            cluster_cols=custom_shades,width=8,height=10)




#--------make wave clusters on core genes--------
E16_P21_e <- SummarizedExperiment(assays = E16_P21@assays$RNA@data, colData = E16_P21@meta.data)
# e <- SummarizedExperiment(assays = L5ET@assays$SCT@data, colData = L5ET@meta.data)
# e <- e[rowSums(assay(e)>0)>ncol(e)*0.05,] #30k to 10k genes

#select var.genes

length(E16_P21@assays$RNA@var.features)



mcols(E16_P21_e)$is_variable_gene <- rownames(E16_P21_e) %in% E16_P21@assays$RNA@var.features
mcols(E16_P21_e)$is_expressed <- rowSums(assay(E16_P21_e))>0

E16_P21_e$cv.time <- E16_P21_e$CrossVal
plot(density(E16_P21_e$cv.time))

custom_scaling_factor1 <- 0.08
E16_P21_e$cv.time.scaled <- tanh((E16_P21_e$cv.time - mean(E16_P21_e$cv.time))* custom_scaling_factor1) #center of data -> here it solved by taking the mean of the dimension

# Show cloud shapes before and after transformation
plot(density(E16_P21_e$cv.time.scaled))

E16_P21_e$region = "ctx"

mcols(E16_P21_e)$region_waves <- local({
  t <- seq(min(E16_P21_e$cv.time.scaled),max(E16_P21_e$cv.time.scaled),length.out=21) # cut in 20 bins
  t <- t[-1] - diff(t)/2 # compute middle point of the bins
  
  # compute cell weights according to dt
  E16_P21_e$dt_weight <- outer(E16_P21_e$cv.time.scaled,t,'-')
  E16_P21_e$dt_weight[] <- dnorm(E16_P21_e$dt_weight,sd = 0.1) #control smoothing by changing SD here
  
  waves <- BiocParallel::bplapply(BPPARAM = BiocParallel::MulticoreParam(progressbar = TRUE),unique(E16_P21_e$region),function(reg) {
    E <- E16_P21_e[,E16_P21_e$region %in% reg]
    t(as.matrix(t(assay(E) %*% E$dt_weight) / colSums(E$dt_weight)))
  })
  names(waves) <- unique(E16_P21_e$region)
  aperm(simplify2array(waves),c(1,3,2))
})




mcols(E16_P21_e)$region_waves_scaled <- local({
  M <- mcols(E16_P21_e)$region_waves
  dim(M) <- c(prod(dim(M)[1:2]),dim(M)[3])
  M <- M - rowMin(M)
  M <- M/pmax(rowMax(M),0.2) #filter for low expression/low dynamic change 
  #M <- M - rowMeans(M)
  dim(M) <- dim(mcols(E16_P21_e)$region_waves)
  dimnames(M) <- dimnames(mcols(E16_P21_e)$region_waves)
  M
})

E16_P21_e <-   local({
  # Make wave clusters on core genes
  core <- E16_P21_e[gene_common$gene]
  M <- mcols(core)$region_waves_scaled
  dim(M) <- c(prod(dim(M)[1:2]),dim(M)[3])
  d <- dist(M,method="euclidian")
  
  ##find optimal number of cluster (optional) -> result was 6 or 11 clusters
  # library(factoextra)
  # library(NbClust)
  # p<- fviz_nbclust(M, FUNcluster=kmeans, method = "wss", k.max = 24) #+ theme_minimal() + ggtitle("the Elbow Method")
  # print(p)
  
  # nb <- NbClust(M, distance = "euclidean", min.nc = 4,   
  #             max.nc = 15, method = "ward.D2") ##very long 
  # print(nb)
  
  
  h <- hclust(d,method="ward.D2") # or complete ?
  plot(h,labels=FALSE)
  
  core_cluster_id <- cutree(h,k=5)
  metadata(E16_P21_e)$wave_clusters_centroids <- rowmean(M,core_cluster_id)
  matplot(t(metadata(E16_P21_e)$wave_clusters_centroids),type="o")
  
  # Find for each wave the closest centroid shape
  m <- mcols(E16_P21_e)$region_waves_scaled
  dim(m) <- c(prod(dim(m)[1:2]),dim(m)[3])
  cluster_id <- FNN::get.knnx(metadata(E16_P21_e)$wave_clusters_centroids,m,k=1)
  mcols(E16_P21_e)$nearest_wave_cluster_centroid <- matrix(cluster_id$nn.index,nrow(E16_P21_e),dimnames = list(NULL,colnames(mcols(E16_P21_e)$region_waves_scaled)))
  mcols(E16_P21_e)$nearest_wave_cluster_centroid_distance <- matrix(cluster_id$nn.dist,nrow(E16_P21_e),dimnames = list(NULL,colnames(mcols(E16_P21_e)$region_waves_scaled)))
  
  # Version where we assign all waves to the same cluster as the closest core waves
  # cluster_id <- FNN::get.knnx(M,m,k=1)
  # mcols(e)$nearest_wave_cluster_id <- matrix(core_cluster_id[cluster_id$nn.index],nrow(e),dimnames = list(NULL,colnames(mcols(e)$region_waves_scaled)))
  
  E16_P21_e
})

colreg <- wes_palette("GrandBudapest1", n = 4)

colAge <- brewer.pal(length(unique(E16_P21$age_merge))+2, "Blues")[-c(1:2)]

colAge <- custom_shades

local({
  core <- E16_P21_e[gene_common$gene]
  # Scale the expression data to do the averaging after
  A <- reshape2::melt(mcols(core)$nearest_wave_cluster_centroid)
  B <- reshape2::melt(mcols(core)$region_waves_scaled)
  # AB <- merge(A,B,by=c("Var1","Var2"))
  #AB$gene <- rownames(e)[AB$Var1]
  
  ##mod
  A$gene <- rownames(core)[A$Var1]
  AB <- merge(A,B,by.x=c("gene","Var2"), by.y=c("Var1","Var2"))
  
  C <- AB %>% group_by(Var2,Var3, value.x) %>% dplyr::summarise(meancl=mean(value.y))
  D <- AB %>% group_by(Var3, value.x) %>% dplyr::summarise(meancl=mean(value.y)) #grouping without Age
  
  wavesorder <- C %>% group_by(value.x) %>% top_n(n=1, wt=meancl) %>% arrange(Var3)
  wavesorder$value.x <- factor(wavesorder$value.x, levels = wavesorder$value.x)
  AB$value.x <- factor(AB$value.x, levels = wavesorder$value.x)
  C$value.x <- factor(C$value.x, levels = rev(wavesorder$value.x))
  
  print(ggplot(D,  aes(x=Var3, y=value.x, fill=meancl))+ geom_tile()+ scale_fill_scico(palette = 'lajolla')+theme_minimal()+ labs(x="Pseudo-maturation", y="Transcriptinal waves", fill="Norm.\nExpression") +
          ggplot(C,  aes(x=Var3, y=value.x, fill=meancl))+ geom_tile() +facet_wrap(~Var2)+ scale_fill_scico(palette = 'lajolla')+theme_void())
  
  print(ggplot(AB) + facet_wrap(~value.x, ncol=1) +
          #stat_summary(aes(x=Var3,y=value.y,color=Var2,group=paste(gene,Var2)),fun=mean,geom="line") + 
          stat_summary(aes(x=Var3,y=value.y,color=Var2,group=Var2),fun=mean,geom="line",size=1.5)+ scale_color_manual(values=colreg)+theme_void()+
          theme(panel.background = element_rect(fill = "grey95")))
  
  print(ggplot(AB) +    #stat_summary(aes(x=Var3,y=value.y,color=Var2,group=paste(gene,Var2)),fun=mean,geom="line") + 
          stat_summary(aes(x=Var3,y=value.y,color=value.x),fun=mean,geom="line",size=1.5)+ theme_classic()+ 
          # scale_color_manual(values=colw)+
          scale_color_manual(values = scico(n = length(unique(AB$value.x)),  palette = "berlin"))+
          theme(panel.background = element_rect(fill = "grey95"))+labs(x="Pseudo-maturation", y="Norm\nExpression", color="Transcriptinal waves"))
  
  p1 <- ggplot(data.frame(colData(E16_P21_e)), aes(age_merge,cv.time.scaled, fill=age_merge))+geom_boxplot(outlier.color = "grey70", outlier.size = 0.5)+ labs(x="Age", y="Pseudotime score", fill="Age")+  scale_fill_manual(values =colAge) + theme_minimal()+ theme(panel.background = element_rect(fill = "grey95"))+ coord_flip()
  p2 <- ggplot(D,  aes(x=Var3, y=value.x, fill=meancl))+ geom_tile()+ scale_fill_scico(palette = 'grayC')+theme_minimal()+ labs(x="Pseudotime", y="Transcriptinal waves", fill="Norm.\nExpression")
  print(p1/p2)
})

wavesorder <- local({
  core <- E16_P21_e[gene_common$gene]
  
  # Scale the expression data to do the averaging after
  A <- reshape2::melt(mcols(core)$nearest_wave_cluster_centroid)
  B <- reshape2::melt(mcols(core)$region_waves_scaled)
  # AB <- merge(A,B,by=c("Var1","Var2"))
  #AB$gene <- rownames(e)[AB$Var1]
  
  ##mod
  A$gene <- rownames(core)[A$Var1]
  AB <- merge(A,B,by.x=c("gene","Var2"), by.y=c("Var1","Var2"))
  
  C <- AB %>% group_by(Var2,Var3, value.x) %>% dplyr::summarise(meancl=mean(value.y))
  
  
  wavesorder <- C %>% group_by(value.x) %>% top_n(n=1, wt=meancl) %>% arrange(Var3)
  wavesorder$value.x <- factor(wavesorder$value.x, levels = wavesorder$value.x)
  wavesorder <- wavesorder$value.x
})

colors_spanish <- c(
  '#40407a','#706fd3','#f7f1e3','#34ace0','#33d9b2',
  '#2c2c54','#474787','#aaa69d','#227093','#218c74',
  '#ff5252','#ff793f','#d1ccc0','#ffb142','#ffda79',
  '#b33939','#cd6133','#84817a','#cc8e35','#ccae62'
)


saveRDS(E16_P21_e, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_e.rds")

E16_P21_e <- readRDS("/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_e.rds")


#get gene wave clusters
core <- E16_P21_e
m <- mcols(core)$region_waves_scaled
dim(m) <- c(prod(dim(m)[1:2]), dim(m)[3])

# Adjusted meta data to exclude 'region'
meta <- data.frame(
  cluster = as.vector(mcols(core)$nearest_wave_cluster_centroid),
  cluster_dist = as.vector(mcols(core)$nearest_wave_cluster_centroid_distance),
  gene = as.vector(rownames(mcols(core))) #10.2022
)

df <- cbind(m, meta)

TOPGENES <- 100
df.sub <- df %>% group_by(cluster) %>% top_n(-TOPGENES, wt = cluster_dist)
df.sub$cluster <- factor(df.sub$cluster, levels = wavesorder)
rownames(df.sub) <- df.sub$gene

write.csv(df.sub, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/gene_waves_top100.csv")

write.csv(meta, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/gene_waves_all.csv")

local({
  core <- E16_P21_e[gene_common$gene]
  m <- mcols(core)$region_waves_scaled
  dim(m) <- c(prod(dim(m)[1:2]), dim(m)[3])
  
  # Adjusted meta data to exclude 'region'
  meta <- data.frame(
    cluster = as.vector(mcols(core)$nearest_wave_cluster_centroid),
    cluster_dist = as.vector(mcols(core)$nearest_wave_cluster_centroid_distance),
    gene = as.vector(rownames(mcols(core))) #10.2022
  )
  
  df <- cbind(m, meta)
  TOPGENES <- 100
  df.sub <- df %>% group_by(cluster) %>% top_n(-TOPGENES, wt = cluster_dist)
  df.sub$cluster <- factor(df.sub$cluster, levels = wavesorder)
  rownames(df.sub) <- gene_common$gene
  #write.csv(df, file = paste0("/Volumes/RICHI 4/Alan drive/P7 to adult scRNAseq integration/dynamic genes/AllTimeGenes_S100a11.csv"))
  #write.csv(df.sub, file = paste0("/Volumes/RICHI 4/Alan drive/P7 to adult scRNAseq integration/dynamic genes/Top100TimeGenes_S100a11.csv"))
  #df.sub <- subset(df.sub, cluster != 3)
  #df.sub_2 <- subset(df.sub, gene %in% P7_14_21_adult@assays$SCT@var.features)
  
  colw <- colors_spanish[1:length(unique(df.sub$cluster))]
  names(colw) <- unique(df.sub$cluster)
  
  rownames(df.sub) <- gene_common$gene
  
  df.sub_matrix <- as.matrix(df.sub[1:20])
  
  rownames(df.sub_matrix) <- row.names(df.sub)
  
  
  HM <- Heatmap(
    df.sub_matrix, col = rev(brewer.pal(n = 9, name = "RdYlBu")),
    row_split = df.sub[ ,c("cluster")], row_gap = unit(0, "mm"), border = TRUE, cluster_row_slices = FALSE,
    column_order = order(as.numeric(colnames(df.sub[1:20]))),
    row_title = "57 genes", column_title = "Pseudotime",
    show_column_dend = F, column_dend_reorder = FALSE, cluster_column_slices = FALSE,
    show_row_dend = F, row_dend_reorder = FALSE, show_row_names = T, row_names_gp = gpar(fontsize = 6),
    left_annotation = rowAnnotation(Wave = factor(df.sub$cluster), col = list(Wave = colw))
  )
  
  draw(HM)
  #tidyHeatmap::save_pdf(HM, filename = "/Volumes/RICHI 4/Alan drive/P7 to adult scRNAseq integration/dynamic genes/S100a11_Top genes in wave3000_0.08.pdf", width = 4, height = 4)
})



#----------model for whole dataset 200 genes-------
E16_P21 <- readRDS("/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_predicted.id.rds")
x <- t(as.matrix(E16_P21@assays$RNA@counts))

y <- factor(E16_P21$age_merge, levels=c("E16","E17","E18","P1","P4","P7","P14","P21"))

ngenes <- 100

#Adjust so the training is around 60-80 iteration (ncall=)
LAMBDA <- 10e-3

#functions
ordModel <- function(X,y,...) {
  C <- costMatrix(y)
  C <- C / tabulate(y)[col(C)] / tabulate(y)
  C <- C/max(C)
  ordinalRegressionLoss(X,y,C=C)
}


feature.selected.logistic <- function(x.trn,y.trn,x.tst=x.trn,n=25,keep=NULL,LAMBDA,cv_genelist=NULL,...) {
  if (is.null(cv_genelist)) {
    x.trn <- x.trn+1
    x.trn.norm <- log2(x.trn/rowSums(x.trn))
    # x.trn.norm <- x.trn/rowSums(x.trn)/1e4
    # x.trn.norm <- log2(x.trn.norm+1e9)
    w <- nrbm(ordModel(x.trn.norm,y.trn),LAMBDA=LAMBDA)
    dir.create("Models")
    saveRDS(w, file="Models/General_model.rds")
    rk <- pmin(rank(+w,ties.method="first"),rank(-w,ties.method="first"))
    rk[colnames(x.trn) %in% keep] <- 0
    names(w) <- colnames(x.trn)
    
    for(ng in n){
      print(ng)
      x.trn.reduced <- x.trn[,rk<=ng]
      x.trn.reduced <- x.trn.reduced+1
      x.trn.reduced.norm <- log2(x.trn.reduced/rowSums(x.trn.reduced))
      w.reduced <- nrbm(ordinalRegressionLoss(x.trn.reduced.norm,y.trn),LAMBDA=LAMBDA*0.1)
      names(w.reduced) <- colnames(x.trn.reduced)
      
      saveRDS(w.reduced, file=paste0("Models/Pruned_model_",ng,"_genes.rds"))
      
      x.tst.reduced <- x.tst[,rk<=ng]
      x.tst.reduced <- x.tst.reduced+1
      x.tst.reduced.norm <- log2(x.tst.reduced/rowSums(x.tst.reduced))
      
      if(ng==n[1]){
        p <- predict(w.reduced,x.tst.reduced.norm)
      }
      attr(p,paste0("w.",ng)) <- w.reduced
      attr(p,paste0("pred.",ng)) <- as.vector(predict(w.reduced,x.tst.reduced.norm))
    }
    attr(p,"w.global") <- w
    
  }else{
    for(gen in cv_genelist){
      ngen=length(gen)/2
      x.trn.reduced <- x.trn[,gen]
      x.trn.reduced <- x.trn.reduced+1
      x.trn.reduced.norm <- log2(x.trn.reduced/rowSums(x.trn.reduced))
      w.reduced <- nrbm(ordinalRegressionLoss(x.trn.reduced.norm,y.trn),LAMBDA=LAMBDA*0.1)
      names(w.reduced) <- colnames(x.trn.reduced)
      
      x.tst.reduced <- x.tst[,gen]
      x.tst.reduced <- x.tst.reduced+1
      x.tst.reduced.norm <- log2(x.tst.reduced/rowSums(x.tst.reduced))
      
      if(setequal(gen, genelist[[1]])){
        p <- predict(w.reduced,x.tst.reduced.norm)
      }
      attr(p,paste0("w.",ngen)) <- w.reduced
      attr(p,paste0("pred.",ngen)) <- as.vector(predict(w.reduced,x.tst.reduced.norm))
    }
  }
  p
}


y0 <- feature.selected.logistic(x,y,LAMBDA=LAMBDA,n=ngenes)

plot(sort(attr(y0,"w.100")))

genelist <- lapply(ngenes, function(i) names(attr(y0, paste0("w.",i))))

#cross validation
set.seed(333)
folds <- balanced.cv.fold(y,10)

p <- lapply(levels(folds),function(g) {
  trn <- x[folds!=g,]
  y1 <- feature.selected.logistic(trn,y[folds!=g],x,LAMBDA=LAMBDA,cv_genelist = genelist)
  p1 <- lapply(ngenes, function(i){
    as.vector(attr(y1, paste0("pred.",i)))
  })
  p1 <- do.call(cbind,p1)
  colnames(p1) <- paste0(ngenes,"_genes")
  p1[folds!=g,] <- NA
  p1
})

p2 <- lapply(ngenes, function(i){
  n <- lapply(p, function(j) j[,paste0(i,"_genes")])
  n <- simplify2array(n)
  n <- rowMeans(n,na.rm=TRUE)
})

p2 <- simplify2array(p2)
colnames(p2) <- paste0("cv_",ngenes,"_genes")
p2



ngene <- 100

E16_P21$CrossVal <- p2[,paste0("cv_",ngene,"_genes")]

ggplot(E16_P21@meta.data, aes(factor(age_merge, levels=c("E16","E17","E18","P1","P4","P7","P14","P21")), CrossVal, fill=age_merge))+geom_violin()

gene.weights_E16_P21_200 <- data.frame(gene=names(attr(y0, paste0("w.",ngene))), w=as.vector(attr(y0, paste0("w.",ngene))))

write.csv(gene.weights_E16_P21_200, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/gene.weights_E16_P21_200.csv")


FeaturePlot(E16_P21, 
            reduction = "umap", 
            features = c("CrossVal"), 
            pt.size = 0.1, 
            label = TRUE, 
            label.size = 2) +
  scale_color_viridis_c(option = "plasma")



DefaultAssay(E16_P21)
E16_P21 <- NormalizeData(E16_P21)

FeaturePlot(E16_P21,reduction = "umap", features = c("Cntnap2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q10", max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c("Gria2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q10", max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c( "Meis2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q40")

FeaturePlot(E16_P21,reduction = "umap", features = c("Dhcr7"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, min.cutoff = "q10", max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c("Gabbr2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, max.cutoff = "q95")

FeaturePlot(E16_P21,reduction = "umap", features = c("Olig2"), 
            cols = c("lightgrey","red3"), pt.size = 0.1, label = T, 
            label.size = 2, max.cutoff = "q95")


saveRDS(E16_P21, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_pseudotime_200genes.rds")
E16_P21 <- readRDS("/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/E16_P21_pseudotime_200genes.rds")

#--------------gene waves whole E16_P21 ast 200 genes------------------
e <- SummarizedExperiment(assays = E16_P21@assays$RNA@data, colData = E16_P21@meta.data)
# e <- SummarizedExperiment(assays = L5ET@assays$SCT@data, colData = L5ET@meta.data)
# e <- e[rowSums(assay(e)>0)>ncol(e)*0.05,] #30k to 10k genes

#select var.genes
library(future)
options(future.globals.maxSize = 2 * 1024^3)  # 2 GiB

E16_P21 <- SCTransform(E16_P21)

length(E16_P21@assays$SCT@var.features)
E16_P21@assays$SCT@var.features[1:10]



mcols(e)$is_variable_gene <- rownames(e) %in% E16_P21@assays$SCT@var.features
mcols(e)$is_expressed <- rowSums(assay(e))>0

custom_scaling_factor1 <- 0.05
e$cv.time <- e$CrossVal

e$cv.time.scaled <- tanh((e$cv.time - mean(e$cv.time))* custom_scaling_factor1) #center of data -> here it solved by taking the mean of the dimension

# Show cloud shapes before and after transformation
plot(density(e$cv.time))
plot(density(e$cv.time.scaled))

e$region = "ctx"

mcols(e)$region_waves <- local({
  t <- seq(min(e$cv.time.scaled),max(e$cv.time.scaled),length.out=21) # cut in 20 bins
  t <- t[-1] - diff(t)/2 # compute middle point of the bins
  
  # compute cell weights according to dt
  e$dt_weight <- outer(e$cv.time.scaled,t,'-')
  e$dt_weight[] <- dnorm(e$dt_weight,sd = 0.1) #control smoothing by changing SD here
  
  waves <- BiocParallel::bplapply(BPPARAM = BiocParallel::MulticoreParam(progressbar = TRUE),unique(e$region),function(reg) {
    E <- e[,e$region %in% reg]
    t(as.matrix(t(assay(E) %*% E$dt_weight) / colSums(E$dt_weight)))
  })
  names(waves) <- unique(e$region)
  aperm(simplify2array(waves),c(1,3,2))
})




mcols(e)$region_waves_scaled <- local({
  M <- mcols(e)$region_waves
  dim(M) <- c(prod(dim(M)[1:2]),dim(M)[3])
  M <- M - rowMin(M)
  M <- M/pmax(rowMax(M),0.2) #filter for low expression/low dynamic change 
  #M <- M - rowMeans(M)
  dim(M) <- dim(mcols(e)$region_waves)
  dimnames(M) <- dimnames(mcols(e)$region_waves)
  M
})

e <-   local({
  # Make wave clusters on core genes
  core <- e[mcols(e)$is_variable_gene]
  M <- mcols(core)$region_waves_scaled
  dim(M) <- c(prod(dim(M)[1:2]),dim(M)[3])
  d <- dist(M,method="euclidian")
  
  ##find optimal number of cluster (optional) -> result was 6 or 11 clusters
  # library(factoextra)
  # library(NbClust)
  # p<- fviz_nbclust(M, FUNcluster=kmeans, method = "wss", k.max = 24) #+ theme_minimal() + ggtitle("the Elbow Method")
  # print(p)
  
  # nb <- NbClust(M, distance = "euclidean", min.nc = 4,   
  #             max.nc = 15, method = "ward.D2") ##very long 
  # print(nb)
  
  
  h <- hclust(d,method="ward.D2") # or complete ?
  plot(h,labels=FALSE)
  
  core_cluster_id <- cutree(h,k=6)
  metadata(e)$wave_clusters_centroids <- rowmean(M,core_cluster_id)
  matplot(t(metadata(e)$wave_clusters_centroids),type="o")
  
  # Find for each wave the closest centroid shape
  m <- mcols(e)$region_waves_scaled
  dim(m) <- c(prod(dim(m)[1:2]),dim(m)[3])
  cluster_id <- FNN::get.knnx(metadata(e)$wave_clusters_centroids,m,k=1)
  mcols(e)$nearest_wave_cluster_centroid <- matrix(cluster_id$nn.index,nrow(e),dimnames = list(NULL,colnames(mcols(e)$region_waves_scaled)))
  mcols(e)$nearest_wave_cluster_centroid_distance <- matrix(cluster_id$nn.dist,nrow(e),dimnames = list(NULL,colnames(mcols(e)$region_waves_scaled)))
  
  # Version where we assign all waves to the same cluster as the closest core waves
  # cluster_id <- FNN::get.knnx(M,m,k=1)
  # mcols(e)$nearest_wave_cluster_id <- matrix(core_cluster_id[cluster_id$nn.index],nrow(e),dimnames = list(NULL,colnames(mcols(e)$region_waves_scaled)))
  
  e
})

custom_shades <- c(
  "E16" = "lightblue",
  "E17" = "skyblue",
  "E18" = "deepskyblue",
  "P1" = "dodgerblue",
  "P4" = "blue",
  "P7" = "royalblue",
  "P14" = "mediumblue",
  "P21" = "darkblue"
)

local({
  core <- e[mcols(e)$is_variable_gene]
  # Scale the expression data to do the averaging after
  A <- reshape2::melt(mcols(core)$nearest_wave_cluster_centroid)
  B <- reshape2::melt(mcols(core)$region_waves_scaled)
  # AB <- merge(A,B,by=c("Var1","Var2"))
  #AB$gene <- rownames(e)[AB$Var1]
  
  ##mod
  A$gene <- rownames(core)[A$Var1]
  AB <- merge(A,B,by.x=c("gene","Var2"), by.y=c("Var1","Var2"))
  
  C <- AB %>% group_by(Var2,Var3, value.x) %>% dplyr::summarise(meancl=mean(value.y))
  D <- AB %>% group_by(Var3, value.x) %>% dplyr::summarise(meancl=mean(value.y)) #grouping without Age
  
  wavesorder <- C %>% group_by(value.x) %>% top_n(n=1, wt=meancl) %>% arrange(Var3)
  wavesorder$value.x <- factor(wavesorder$value.x, levels = wavesorder$value.x)
  AB$value.x <- factor(AB$value.x, levels = wavesorder$value.x)
  C$value.x <- factor(C$value.x, levels = rev(wavesorder$value.x))
  
  print(ggplot(D,  aes(x=Var3, y=value.x, fill=meancl))+ geom_tile()+ scale_fill_scico(palette = 'lajolla')+theme_minimal()+ labs(x="Pseudo-maturation", y="Transcriptinal waves", fill="Norm.\nExpression") +
          ggplot(C,  aes(x=Var3, y=value.x, fill=meancl))+ geom_tile() +facet_wrap(~Var2)+ scale_fill_scico(palette = 'lajolla')+theme_void())
  
  print(ggplot(AB) + facet_wrap(~value.x, ncol=1) +
          #stat_summary(aes(x=Var3,y=value.y,color=Var2,group=paste(gene,Var2)),fun=mean,geom="line") + 
          stat_summary(aes(x=Var3,y=value.y,color=Var2,group=Var2),fun=mean,geom="line",size=1.5)+ scale_color_manual(values=colreg)+theme_void()+
          theme(panel.background = element_rect(fill = "grey95")))
  
  print(ggplot(AB) +    #stat_summary(aes(x=Var3,y=value.y,color=Var2,group=paste(gene,Var2)),fun=mean,geom="line") + 
          stat_summary(aes(x=Var3,y=value.y,color=value.x),fun=mean,geom="line",size=1.5)+ theme_classic()+ 
          # scale_color_manual(values=colw)+
          scale_color_manual(values = scico(n = length(unique(AB$value.x)),  palette = "berlin"))+
          theme(panel.background = element_rect(fill = "grey95"))+labs(x="Pseudo-maturation", y="Norm\nExpression", color="Transcriptinal waves"))
  
  p1 <- ggplot(data.frame(colData(e)), aes(age_merge,cv.time.scaled, fill=age_merge))+geom_boxplot(outlier.color = "grey70", outlier.size = 0.5)+ labs(x="Age", y="Pseudotime score", fill="Age")+  scale_fill_manual(values =custom_shades) + theme_minimal()+ theme(panel.background = element_rect(fill = "grey95"))+ coord_flip()
  p2 <- ggplot(D,  aes(x=Var3, y=value.x, fill=meancl))+ geom_tile()+ scale_fill_scico(palette = 'grayC')+theme_minimal()+ labs(x="Pseudotime", y="Transcriptinal waves", fill="Norm.\nExpression")
  print(p1/p2)
})

subset(D, value.x!=1)


wavesorder <- local({
  core <- e[mcols(e)$is_variable_gene]
  
  # Scale the expression data to do the averaging after
  A <- reshape2::melt(mcols(core)$nearest_wave_cluster_centroid)
  B <- reshape2::melt(mcols(core)$region_waves_scaled)
  # AB <- merge(A,B,by=c("Var1","Var2"))
  #AB$gene <- rownames(e)[AB$Var1]
  
  ##mod
  A$gene <- rownames(core)[A$Var1]
  AB <- merge(A,B,by.x=c("gene","Var2"), by.y=c("Var1","Var2"))
  
  C <- AB %>% group_by(Var2,Var3, value.x) %>% dplyr::summarise(meancl=mean(value.y))
  
  
  wavesorder <- C %>% group_by(value.x) %>% top_n(n=1, wt=meancl) %>% arrange(Var3)
  wavesorder$value.x <- factor(wavesorder$value.x, levels = wavesorder$value.x)
  wavesorder <- wavesorder$value.x
})

colors_spanish <- c(
  '#40407a','#706fd3','#f7f1e3','#34ace0','#33d9b2',
  '#2c2c54','#474787','#aaa69d','#227093','#218c74',
  '#ff5252','#ff793f','#d1ccc0','#ffb142','#ffda79',
  '#b33939','#cd6133','#84817a','#cc8e35','#ccae62'
)

local({
  core <- e[mcols(e)$is_variable_gene]
  m <- mcols(core)$region_waves_scaled
  dim(m) <- c(prod(dim(m)[1:2]), dim(m)[3])
  
  # Adjusted meta data to exclude 'region'
  meta <- data.frame(
    cluster = as.vector(mcols(core)$nearest_wave_cluster_centroid),
    cluster_dist = as.vector(mcols(core)$nearest_wave_cluster_centroid_distance),
    gene = as.vector(rownames(mcols(core))) #10.2022
  )
  
  df <- cbind(m, meta)
  TOPGENES <- 100
  df.sub <- df %>% group_by(cluster) %>% top_n(-TOPGENES, wt = cluster_dist)
  df.sub$cluster <- factor(df.sub$cluster, levels = wavesorder)
  write.csv(df.sub, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/gene_waves_top100_ORM200genes.csv")
  
  write.csv(meta, "/Volumes/RICHI 4/Alan drive/E16 to P21 ordinal regression whole/gene_waves_all_ORM200genes.csv")
  
  colw <- colors_spanish[1:length(unique(df.sub$cluster))]
  names(colw) <- unique(df.sub$cluster)
  
  HM1 <- Heatmap(
    df.sub[1:20], col = brewer.pal(9, "Greys"),
    row_split = df.sub[ ,c("cluster")], cluster_row_slices = FALSE,
    column_order = order(as.numeric(colnames(df.sub[1:20]))),
    row_title = paste0("Top", TOPGENES, " genes in wave"), column_title = "Pseudotime",
    show_column_dend = F, column_dend_reorder = FALSE, cluster_column_slices = FALSE,
    show_row_dend = F, row_dend_reorder = FALSE, show_row_names = T, row_names_gp = gpar(fontsize = 6),
    left_annotation = rowAnnotation(cluster = factor(df.sub$cluster), col = list(cluster = colw))
  )
  draw(HM1)
  
  HM <- Heatmap(
    df.sub[1:20], col = brewer.pal(9, "Greys"),
    row_split = df.sub[ ,c("cluster")], row_gap = unit(0, "mm"), border = TRUE, cluster_row_slices = FALSE,
    column_order = order(as.numeric(colnames(df.sub[1:20]))),
    row_title = paste0("Top genes in wave (n=", TOPGENES, ")"), column_title = "Pseudotime",
    show_column_dend = F, column_dend_reorder = FALSE, cluster_column_slices = FALSE,
    show_row_dend = F, row_dend_reorder = FALSE, show_row_names = T, row_names_gp = gpar(fontsize = 6),
    left_annotation = rowAnnotation(Wave = factor(df.sub$cluster), col = list(Wave = colw))
  )
  draw(HM)
  
  # tidyHeatmap::save_pdf(HM1, filename = paste0(weg, "HM_Timewaves", length(unique(df$cluster)), "_noRegion_", format(Sys.Date(), "%d"), format(Sys.Date(), "%m"), format(Sys.Date(), "%Y"), ".pdf"), width = 4, height = 4)
})






















