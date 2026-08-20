library(stringr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(sva)
library(limma)

setwd("/")

time_color <- c(rev(c("#f07651","#f28969","#f59c81","#f7b099","#fac3b1","#fcd6c9")),
                "#7b8dbd","#8e9dc7","#a1add1","#b3bcdb","#c6cce5","#d9dcef")
names(time_color) <- paste0("ZT",seq(0,22,2))
rep_color <- c("#BABB37","#FB968B","#46CEA0","#3DCBF3","#E698E9")
names(rep_color) <- c("A","B","C","D","E")
cell_list <- c("AT1","AT2","B_Cell","Ciliated","Club","Endo_Blo","Endo_Lym","Fibroblast","Macrophage","SMC","T_Cell")
cell_color <- c("#2D5A27","#5ABA62","#E69A8D","#58B893","#8CC08B","#3C7BC0","#3C489E","#FBB050","#D55E5E","#98694E","#E48B9A")
names(cell_color) <- c("AT1","AT2","B-Cell","Ciliated","Club","Endo-Blo","Endo-Lym","Fibroblast","Macrophage","SMC","T-Cell")

ortholog_file <- read.table("/pig.human.ortholog.113.one2one.txt",sep = '\t')[-1,]
ortholog_file[ortholog_file == ""] <- NA
ortholog_file <- ortholog_file[!is.na(ortholog_file$V3),]

transtogene <- read.table(file = "/Pig.113.transtogene.txt",header = T, sep = "\t")
gene_type <- read.table(file = "/Sus_scrofa.Sscrofa11.1.113.PCG.lncRNA.gtf.gene_biotype",header = T)
pcg_id = unique(subset(gene_type,gene_biotype=="protein_coding")$gene_id)

pseudo_dat <- read.table(paste0("Pseudo/Pseudo.sample.cell.mean.matrix"),check.names = F)

library(MetaCycle)
library(rain)

for (cell in cell_list) {
  pseudo_pcg_cpm <- pseudo_dat[intersect(rownames(pseudo_dat),pcg_id),grepl(cell,colnames(pseudo_dat))]
  colnames(pseudo_pcg_cpm) <- gsub("Endo_","Endo-",gsub("_Cell","-Cell",colnames(pseudo_pcg_cpm)))
  
  file_name = cell
  
  df <- data.frame(original = colnames(pseudo_pcg_cpm)) %>%
    separate(original, into = c("time","rep","cell"), sep = "_", convert = TRUE)
  df <- df %>% mutate(time = factor(time, levels = paste0("ZT",seq(0,22,2))))
  df_sorted <- df %>% dplyr::arrange(time,rep,cell)
  df_sorted <- df_sorted %>% mutate(sorted = paste(time,rep,cell,sep="_"))
  pseudo_pcg_cpm <- pseudo_pcg_cpm[,df_sorted$sorted]
  
  pseudo_pcg_cpm <- pseudo_pcg_cpm[rownames(pseudo_pcg_cpm[rowSums(pseudo_pcg_cpm>0.1) >= 1,]),]
  
  ###Rain
  write.csv(pseudo_pcg_cpm,file=paste0("Pseudo/Rain/",file_name,".Lung.mean.cpm.csv"),row.names = T)
  
  sub_data <- as.data.frame(t(pseudo_pcg_cpm))
  cycle_result <- rain(sub_data,deltat=2,period=24,measure.sequence=as.vector(table(df_sorted$time)), 
                       peak.border = c(0.3, 0.7), method = 'independent', adjp.method = 'ABH', verbose = TRUE)
  cycle_result <-cycle_result[order(cycle_result$pVal),]
  cycle_result$padj=p.adjust(cycle_result$pVal, method = "BH", n = length(cycle_result$pVal))
  write.csv(cycle_result,paste0("Pseudo/Rain/Rain_",file_name,".Lung.mean.cpm.csv"))
  
  cycle_gene <- subset(cycle_result,pVal<0.05)
  p <- ggplot(cycle_gene, aes(x = phase-2)) +
    geom_rect(aes(xmax = 24, xmin = 12, ymax = 0.1, ymin = 0), fill = 'grey')+
    geom_density(fill = cell_color[gsub("_","-",cell)], alpha = 0.5) +
    scale_x_continuous(breaks = seq(0, 24, by = 2),limits = c(0, 24))+
    scale_y_continuous(labels = scales::percent)+
    theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
          legend.key = element_rect(fill = 'transparent')) +  #去除背景和网格线
    labs(x =  paste(''), y = paste('Proportion of rhythmic gene'), color = '') +
    theme(legend.title = element_text("sans", size=25)) +
    theme(legend.text=element_text("sans", size=25)) + #调整图例字体
    theme(legend.key.size = unit(30, "pt")) + #调整图例大小
    guides(fill = guide_legend(override.aes=list(shape=21))) +
    theme(panel.border = element_rect(fill=NA,color="black", size=2, linetype="solid")) +
    theme(axis.title.x = element_text(size = 20),axis.title.y = element_text(size = 20)) +
    theme(axis.text.x = element_text(size = 20,color="black", angle = 45, hjust = 1),axis.text.y = element_text(size = 20,color="black")) +
    ggtitle(paste0(cell," CCGs: ",nrow(cycle_gene),"\n",nrow(subset(cycle_result,padj<0.05)))) +
    theme(plot.title = element_text(size=30,hjust = 0.5),plot.subtitle = element_text(size=20,hjust = 0.5))
  ggsave(paste0("Pseudo/Rain.",file_name,".Lung.mean.cpm.pdf"),width = 9, height = 6, dpi = 300,plot=p)
  ###
  
  ###Metacycle
  avereps_pseudo_pcg_cpm <- t(limma::avereps(t(pseudo_pcg_cpm),
                                             ID=paste(df_sorted$time,df_sorted$cell,sep="_")))
  pseudo_pcg_cpm_mean <- avereps_pseudo_pcg_cpm[,paste0("ZT",seq(0,22,2),"_",gsub("_","-",cell)),drop=FALSE]

  write.csv(pseudo_pcg_cpm_mean,file=paste0("Pseudo/Meta/",file_name,".Lung.mean.cpm.mean.csv"),row.names = T)
  meta_in <- paste0("Pseudo/Meta/",file_name,".Lung.mean.cpm.mean.csv")
  meta_out <- paste0("Pseudo/Meta/Lung.meta2d")
  timev <- rep(seq(0,22,by=2),each=1)
  meta_data <- meta2d(infile=meta_in,filestyle="csv",outdir=meta_out, cycMethod = c("ARS","JTK","LS"),timepoints=timev ,outRawData=TRUE,minper=24,maxper=24,nCores=12)
  
  meta_cycle_result <- read.csv(paste0("Pseudo/Meta/Lung.meta2d/meta2d_",file_name,".Lung.mean.cpm.mean.csv"),row.names = 1)
  meta_cycle_gene <- subset(meta_cycle_result,meta2d_pvalue<0.05)
  p <- ggplot(meta_cycle_gene, aes(x = meta2d_phase)) +
    geom_rect(aes(xmax = 24, xmin = 12, ymax = 0.1, ymin = 0), fill = 'grey')+
    geom_density(fill = cell_color[gsub("_","-",cell)], alpha = 0.5) +
    scale_x_continuous(breaks = seq(0, 24, by = 2),limits = c(0, 24))+
    scale_y_continuous(labels = scales::percent)+
    theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
          legend.key = element_rect(fill = 'transparent')) +  #去除背景和网格线
    labs(x =  paste(''), y = paste('Proportion of rhythmic gene'), color = '') +
    theme(legend.title = element_text("sans", size=25)) +
    theme(legend.text=element_text("sans", size=25)) + #调整图例字体
    theme(legend.key.size = unit(30, "pt")) + #调整图例大小
    guides(fill = guide_legend(override.aes=list(shape=21))) +
    theme(panel.border = element_rect(fill=NA,color="black", size=2, linetype="solid")) + #调整坐标轴粗细
    theme(axis.title.x = element_text(size = 20),axis.title.y = element_text(size = 20)) +
    theme(axis.text.x = element_text(size = 20,color="black", angle = 45, hjust = 1),
          axis.text.y = element_text(size = 20,color="black")) +
    ggtitle(paste0(cell," CCGs: ",nrow(meta_cycle_gene))) +
    theme(plot.title = element_text(size=30,hjust = 0.5),plot.subtitle = element_text(size=20,hjust = 0.5))
  ggsave(paste0("Pseudo/Meta.",file_name,".Lung.mean.cpm.mean.pdf"),width = 9, height = 6, dpi = 300,plot=p)
    ###
}



