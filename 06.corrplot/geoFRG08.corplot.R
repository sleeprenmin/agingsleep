#install.packages("corrplot")


library(corrplot)      
inputFile="diffGeneExp.txt"     
setwd("C:\\Users\\wang6\\Desktop\\shuju\\08.corrplot")      


data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)


group=gsub("(.*)\\_(.*)", "\\2", colnames(data))
rt=data[,group=="Treat",drop=F]


rt=t(rt)
M=cor(rt)

res1=cor.mtest(rt, conf.level = .95)


pdf(file="corpot.pdf", width=10, height=10)
corrplot(M,
         type = "upper",       
         method = "circle",    
         col=colorRampPalette(c('blue', 'white', 'red'),alpha = TRUE)(100), tl.pos="lt",   
         p.mat=res1$p, insig="label_sig", sig.level = c(.001, .01, .05), pch.cex = 0.85)   
corrplot(M, type="lower", add=TRUE, method="number",col=colorRampPalette(c('blue', 'white', 'red'), alpha = TRUE)(100), tl.pos = "n", cl.pos="n", diag=FALSE, number.cex = 0.6) 
dev.off()
