#install.packages("venn")

library(venn)                   
outFile="interGenes.txt"        
setwd("C:\\Users\\wang6\\Desktop\\AGEOSA\\14.1venn")    
geneList=list()


rt=read.table("LASSO.gene.txt", header=F, sep="\t", check.names=F)
geneNames=as.vector(rt[,1])       
uniqGene=unique(geneNames)        
geneList[["LASSO"]]=uniqGene


rt=read.table("SVM-RFE.gene.txt", header=F, sep="\t", check.names=F)
geneNames=as.vector(rt[,1])       
uniqGene=unique(geneNames)        
geneList[["SVM-RFE"]]=uniqGene

library(ggvenn)

mycol <- c("blue2","red2")

pdf("venn.pdf", width = 5, height = 5)

p <- ggvenn(
  geneList,
  fill_color = mycol[seq_along(geneList)],
  stroke_color = mycol[seq_along(geneList)],
  fill_alpha = 0.4,        
  stroke_size = 0.6,
  set_name_size = 4,
  text_size = 6,
  show_percentage = FALSE   
  # 你也可以用：show_stats = "c"  # 只显示数字（count）
)
print(p)
dev.off()

intersectGenes <- Reduce(intersect, geneList)
write.table(intersectGenes, file = "intersect.genes.txt",
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)




