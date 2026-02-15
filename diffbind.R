#
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
 
BiocManager::install("DiffBind")
BiocManager::install("edgR")
BiocManager::install("DESeq2")
#
library(DiffBind)
#set_25
set_25 <- read.csv("/public/home/lxr/set_25_re_0514/10_diffbind/1_diffbind/set25.csv")
obj <- dba(sampleSheet=set_25)
obj

DBA_object <- dba.count(obj, summits = FALSE)
set_25 <- dba.contrast(DBA_object, categories=DBA_CONDITION, minMembers =2)
set_25_result <- dba.analyze(set_25)
#
Report <- dba.report(set_25_result, contrast=1,th=.05, bUsePval=TRUE, fold=0.585)
result <- as.data.frame(Report)
write.table(result, file = "set25_result_FC_0.585.txt", sep="\t", quote=F, col.names = NA)
#
png(filename = "set_25_volcano_plot.png", width = 800, height = 600)
dba.plotVolcano(set_25_result)
dev.off()
#secp1
secp1 <- read.csv("/public/home/lxr/set_25_re_0514/10_diffbind/1_diffbind/secp-1.csv")
obj <- dba(sampleSheet=secp1)
obj
DBA_object <- dba.count(obj,summits= FALSE)
secp1 <- dba.contrast(DBA_object, categories = DBA_CONDITION, minMembers =2)
secp1_result <- dba.analyze(secp1)
Report <- dba.report(secp1_result, contrast=1,  th=.05, bUsePval=TRUE, fold=0.585)
result <- as.data.frame(Report)
write.table(result, file = "secp1_result_FC_0.585.txt", sep="\t", quote=F, col.names = NA)
png(filename = "secp1_volcano_plot.png", width = 800, height = 600)
dba.plotVolcano(secp1_result)
dev.off()

#secp2
secp2 <- read.csv("/public/home/lxr/set_25_re_0514/10_diffbind/1_diffbind/secp-2.csv")
obj <- dba(sampleSheet=secp2)
obj
DBA_object <- dba.count(obj,summits= FALSE)
secp2 <- dba.contrast(DBA_object, categories = DBA_CONDITION,minMembers =2)
secp2_result<- dba.analyze(secp2)
Report <- dba.report(secp2_result, contrast=1,  th=.05, bUsePval=TRUE, fold=0.585)
result <- as.data.frame(Report)
write.table(result, file = "secp2_result_FC_0.585.txt", sep="\t", quote=F, col.names = NA)
a=dba.plotVolcano(secp2)
png(filename = "secp_2_volcano_plot.png", width = 800, height = 600)
dba.plotVolcano(secp2_result)
dev.off()
