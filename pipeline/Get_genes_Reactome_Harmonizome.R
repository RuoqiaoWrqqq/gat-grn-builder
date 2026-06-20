## ----libraries required-------------------------------------------------------
library(Seurat) #Seurat V5
library(GSEABase)
library(genefilter)
library(dplyr)


setwd("~/Library/Mobile Documents/com~apple~CloudDocs/BigU/Box/Ruoqiao Thakar Lab/GRN_BioBERT/")

dat <- read.csv("./data/Reactome species.csv")
dat <- dat %>% filter(species == "Human Immunodeficiency Virus")
head(dat)

dat2 <- read.csv("./data/Output Reactome pathways hierarchy data.csv")
dat2 <- dat2 %>% filter(top_level_pathway_name %in% 
                          c("Signal Transduction","Metabolism","Immune System","Hemostasis"))
geneset <- unique(c(dat$pathway_name, dat2$pathway_name))

# load KEGG pathway
predBind <- GSEABase::getGmt("gmt files/Reactome_human.gmt")
numTF <- length(unique(names(predBind)))
# FILTER OUT MOTIFS THAT HAVE EITHER TOO MANY OR TOO FEW PREDICTED SITES
predBindCounts <- sort(setNames(unlist(lapply(predBind, function(x){length(geneIds(x))})), names(predBind)))
predBind_maxMin <- list(max = 10000, min = 1) # SPECIFY CUTOFFS
predBindCounts_postThresh <- predBindCounts[(predBindCounts >= predBind_maxMin$min)&
                                              (predBindCounts <= predBind_maxMin$max)]
predBind <- predBind[names(predBind) %in% names(predBindCounts_postThresh)]
print(length(predBind))

predBind <- predBind[names(predBind) %in% geneset]
print(length(predBind))
all_genes <- unique(unlist(geneIds(predBind)))

##### Harmonizome ####
library(jsonlite)
# Atherosclerosis
url <- "https://maayanlab.cloud/Harmonizome/api/1.0/gene_set/Atherosclerosis/CTD+Gene-Disease+Associations"
gene_names <- fromJSON(url)
AS_gene_set <- gene_names[["associations"]]$gene$symbol

all_genes <- unique(c(all_genes,AS_gene_set))
length(all_genes)

write.csv(
  data.frame(gene = all_genes),
  file = "data/predBind_all_genes.csv",
  row.names = FALSE,
  quote = FALSE
)

writeLines(
  all_genes,
  con = "data/predBind_all_genes.txt"
)



