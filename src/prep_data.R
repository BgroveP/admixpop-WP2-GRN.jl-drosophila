
########
# BODY #
########

library(data.table)

# --------------------------------------------------
# 1. Input files
# --------------------------------------------------

datafolder <- "data/initial/"
fam_file <- paste0(datafolder,"ctrl_headbody.final.bodyonlynorelatedness1.939ind.Sep221.fam")
gene_file <- paste0(datafolder, "geneorderFAMfile_body_939ind.Sep221.txt")
plink_prefix <- paste0(datafolder,"ctrl_headbody.final.bodyonlynorelatedness1.939ind.Sep221")

# --------------------------------------------------
# 2. Read FAM file and gene order
# --------------------------------------------------

fam <- fread(
  fam_file,
  header = FALSE,
  check.names = FALSE,
  colClasses = list(character = 1:5)
)

# Read gene identifiers (one identifier per entry)
genes <- scan(
  gene_file,
  what = character(),
  quiet = TRUE
)

# --------------------------------------------------
# 3. Extract expression values
# --------------------------------------------------
# FAM columns 1-5: individual information
# FAM columns 6-end: gene expression

expression_individuals_genes <- as.matrix(fam[, 6:ncol(fam), with = FALSE])
storage.mode(expression_individuals_genes) <- "double"

# Transpose: genes x individuals
expression_matrix <- expression_individuals_genes

# Assign gene and individual identifiers
colnames(expression_matrix) <- genes
sample_ids <- fam[[2]]
rownames(expression_matrix) <- sample_ids

# OPTIONAL FILTERING
# eqtl <- read.table("SupplementaryTables/TableS6A_GEMMAoutput_cisbody.txt", header = T)
# table(colnames(expression_matrix) %in% eqtl$gene)
# expression_matrix <- expression_matrix[,colnames(expression_matrix) %in% eqtl$gene]


library(genio)

geno <- read_plink(plink_prefix)

geno$fam$id_complete <- paste(
  geno$fam$id,
  sep = "_"
)

colnames(geno$X) <- geno$fam$id_complete

table(rownames(expression_matrix) %in% geno$fam$id_complete)
table(geno$fam$id_complete %in% rownames(expression_matrix))

expression_matrix <- expression_matrix[rownames(expression_matrix) %in% geno$fam$id_complete,]

geno$X<- geno$X[,geno$fam$id_complete %in% rownames(expression_matrix)]
geno$fam<- geno$fam[geno$fam$id_complete %in% rownames(expression_matrix),]

# Order RNA-seq dataset acording genotypes
expression_matrix <- expression_matrix[match(geno$fam$id_complete, rownames(expression_matrix)), ]

Y <- expression_matrix
X <- t(geno$X)

write.table(X,"data/headnbody/X_body.txt",col.names = F, row.names = F, quote = F)
write.table(Y_body,"Y_body.txt",col.names = F, row.names = F, quote = F)

########
# HEAD #
########

library(data.table)

# --------------------------------------------------
# 1. Input files
# --------------------------------------------------

fam_file <- paste0(
  "GEMMA/headmapping/",
  "ctrl_headbody.final.headonlynorelatedness1.940ind.Sep221.fam"
)

gene_file <- paste0(
  "GEMMA/headmapping/",
  "geneorderFAMfile_head_940ind.Sep221.txt"
)

# --------------------------------------------------
# 2. Read FAM file and gene order
# --------------------------------------------------

fam <- fread(
  fam_file,
  header = FALSE,
  check.names = FALSE,
  colClasses = list(character = 1:5)
)

# Read gene identifiers (one identifier per entry)
genes <- scan(
  gene_file,
  what = character(),
  quiet = TRUE
)

# --------------------------------------------------
# 3. Extract expression values
# --------------------------------------------------

# FAM columns 1-5: individual information
# FAM columns 6-end: gene expression

expression_individuals_genes <- as.matrix(
  fam[, 6:ncol(fam), with = FALSE]
)

storage.mode(expression_individuals_genes) <- "double"

# Transpose: genes x individuals
expression_matrix <- expression_individuals_genes

# Assign gene and individual identifiers
colnames(expression_matrix) <- genes

sample_ids <- fam[[2]]

rownames(expression_matrix) <- sample_ids

# OPTIONAL FILTERING
# eqtl <- read.table("SupplementaryTables/TableS6B_GEMMAoutput_cishead.txt", header = T)
# table(colnames(expression_matrix) %in% eqtl$gene)
# expression_matrix <- expression_matrix[,colnames(expression_matrix) %in% eqtl$gene]

library(genio)

geno <- read_plink("geno")

geno$fam$id_complete <- paste(
  geno$fam$fam,
  geno$fam$id,
  sep = "_"
)

colnames(geno$X) <- geno$fam$id_complete

table(rownames(expression_matrix) %in% geno$fam$id_complete)
table(geno$fam$id_complete %in% rownames(expression_matrix))

expression_matrix <- expression_matrix[rownames(expression_matrix) %in% geno$fam$id_complete,]

geno$X<- geno$X[,geno$fam$id_complete %in% rownames(expression_matrix)]
geno$fam<- geno$fam[geno$fam$id_complete %in% rownames(expression_matrix),]

# Order RNA-seq dataset acording genotypes
expression_matrix <- expression_matrix[match(geno$fam$id_complete, rownames(expression_matrix)), ]

Y <- expression_matrix
X <- t(geno$X)

write.table(X,"X_body.txt",col.names = F, row.names = F, quote = F)
write.table(Y_body,"Y_body.txt",col.names = F, row.names = F, quote = F)
