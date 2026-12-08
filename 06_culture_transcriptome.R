# RT M11 culture RNA-seq: Table S21
library(readxl)
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)

# ---- Paths -----------------------------------------------------------------------
# All file paths are set in config.R (copy config.example.R to config.R and edit it).
# Run this script from the folder that contains config.R.
if (!file.exists("config.R")) {
  stop("config.R not found in ", getwd(), ". Copy config.example.R to config.R, set the ",
       "paths, and run from the folder containing the scripts.")
}
source("config.R")
xlsx <- workbook_file
outdir <- file.path(output_root, 'culture_transcriptome')
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
alpha <- 0.05
min_total <- 7
ids <- c('13_RT_M11_GLUC_1_S19','16_RT_M11_GLUC_2_S22',
         '19_RT_M11_GLUC_3_S25','14_RT_M11_GMUC_1_S20',
         '17_RT_M11_GMUC_2_S23','20_RT_M11_GMUC_3_S26',
         '15_RT_M11_CMUC_1_S21','18_RT_M11_CMUC_2_S24')
exclude <- '20_RT_M11_GMUC_3_S26'
samples_all <- data.frame(ID=ids, media=sub('.*_M11_([A-Z]+)_.*','\\1',ids))
samples_all$csource <- factor(ifelse(samples_all$media=='GLUC','glucose','mucin'),
                              levels=c('glucose','mucin'))
samples_all$shortid <- sub('_.*','',ids)
samples_all$included <- ids != exclude
rownames(samples_all) <- ids

# Read from A1 explicitly, preserving Excel column positions.
sheet <- read_excel(xlsx, sheet='S21', range=cell_limits(c(1,1),c(NA,18)),
                    col_names=FALSE, col_types='text', .name_repair='minimal')
clean <- function(x) trimws(gsub('*','',x,fixed=TRUE))
# Detect sample header row instead of assuming its location.
hits <- which(apply(as.matrix(sheet[,3:10]),1,function(x) setequal(clean(x),ids)))
if(length(hits)!=1L) stop('Cannot uniquely identify sample header in C:J; check Table S21.')
h <- hits[1]
count_ids <- clean(unlist(sheet[h,3:10],use.names=FALSE))
pct_ids <- clean(unlist(sheet[h,11:18],use.names=FALSE))
# Percentage headings may differ from count headings; do not silently guess order.
# If K:R headers use other labels, explicitly set pct_ids to their verified order.
if(!setequal(pct_ids,ids)) stop('Check K:R sample headings and explicitly specify pct_ids if needed.')
dat <- sheet[seq.int(h+1,nrow(sheet)),]
locus <- trimws(dat[[2]])
keep_rows <- !is.na(locus) & nzchar(locus)
dat <- dat[keep_rows,]; locus <- locus[keep_rows]
if(anyDuplicated(locus)) stop('Duplicate locus IDs; inspect Table S21 before aggregation.')
make_matrix <- function(cols, sample_ids) {
  x <- as.matrix(dat[,cols])
  y <- matrix(suppressWarnings(as.numeric(x)),nrow=nrow(x),
              dimnames=list(locus,sample_ids))
  if(any(!is.finite(y)) || any(y<0)) stop('Missing/non-numeric/negative values in columns ',paste(cols,collapse=','))
  y[,ids,drop=FALSE]
}
raw <- make_matrix(3:10,count_ids)
pct <- make_matrix(11:18,pct_ids)
write.csv(samples_all,file.path(outdir,'sample_metadata.csv'))
write.csv(raw,file.path(outdir,'raw_counts_all_samples.csv'))
write.csv(pct,file.path(outdir,'normalized_percentages_all_samples.csv'))

samples <- samples_all[samples_all$included,,drop=FALSE]
cts <- raw[,rownames(samples),drop=FALSE]
stopifnot(identical(colnames(cts),rownames(samples)))
# Salmon estimated counts may be fractional; round only after confirming provenance.
allow_round_estimated_counts <- FALSE
if(any(abs(cts-round(cts))>1e-6)) {
  if(!allow_round_estimated_counts) stop('Fractional counts found. Confirm these are Salmon estimated counts, then set allow_round_estimated_counts=TRUE; never round percentages.')
  warning('Rounding estimated counts; transcript length offsets are unavailable from S21.')
}
cts <- round(cts)
if(any(cts> .Machine$integer.max)) stop('Counts exceed integer range.')
storage.mode(cts) <- 'integer'
if(any(colSums(cts)==0)) stop('Empty count library.')
dds <- DESeqDataSetFromMatrix(cts,samples,design=~csource)
dds <- dds[rowSums(counts(dds))>=min_total,]
dds <- DESeq(dds)
res <- results(dds,contrast=c('csource','mucin','glucose'),alpha=alpha)
summary(res,alpha=alpha)

# Export statistics and descriptive expression summaries.
res_df <- as.data.frame(res) |> rownames_to_column('locus_id') |>
  mutate(Enriched=case_when(log2FoldChange>0 ~ 'mucin',log2FoldChange<0 ~ 'glucose',TRUE ~ NA_character_),
         significant_FDR05=!is.na(padj)&padj<0.05,
         significant_FDR10=!is.na(padj)&padj<0.10,
         sig=case_when(significant_FDR05 & log2FoldChange>0 ~ 'mucin',
                       significant_FDR05 & log2FoldChange<0 ~ 'glucose',TRUE ~ 'n.s.')) |>
  arrange(padj,pvalue)
write.csv(res_df,file.path(outdir,'DESeq2_mucin_vs_glucose.csv'),row.names=FALSE)
write.csv(filter(res_df,significant_FDR05),file.path(outdir,'DESeq2_significant_FDR05.csv'),row.names=FALSE)
write.csv(filter(res_df,significant_FDR10),file.path(outdir,'DESeq2_significant_FDR10.csv'),row.names=FALSE)
for(g in c('mucin','glucose')) writeLines(res_df$locus_id[which(res_df$significant_FDR05 & res_df$Enriched==g)],file.path(outdir,paste0(g,'_upregulated_loci.txt')))
norm <- counts(dds,normalized=TRUE)
write.csv(norm,file.path(outdir,'DESeq2_normalized_counts.csv'))
for(g in c('mucin','glucose')) {
  jj <- rownames(samples)[samples$csource==g]
  res_df[[paste0('mean_DESeq2_count_',g)]] <- rowMeans(norm[res_df$locus_id,jj,drop=FALSE])
  res_df[[paste0('mean_S21_pct_',g)]] <- rowMeans(pct[res_df$locus_id,jj,drop=FALSE])
}
write.csv(res_df,file.path(outdir,'DESeq2_mucin_vs_glucose_with_expression.csv'),row.names=FALSE)

# PCA on included samples only, with original media retained.
vsd <- varianceStabilizingTransformation(dds,blind=TRUE)
pc <- plotPCA(vsd,intgroup=c('media','csource'),returnData=TRUE)
pv <- round(100*attr(pc,'percentVar'),1)
pc$shortid <- samples[rownames(pc),'shortid']
p_pca <- ggplot(pc,aes(PC1,PC2,color=media,shape=csource)) + geom_point(size=3) +
  geom_text_repel(aes(label=shortid),show.legend=FALSE) +
  scale_color_manual(values=c(GLUC='black',GMUC='orange',CMUC='purple')) +
  labs(x=paste0('PC1: ',pv[1],'%'),y=paste0('PC2: ',pv[2],'%'),title='RT M11: included cultures') + theme_classic()
ggsave(file.path(outdir,'PCA_DESeq2.pdf'),p_pca,width=7,height=5)
write.csv(pc,file.path(outdir,'PCA_coordinates.csv'))

# Volcano: nominal p-value on y-axis, FDR significance by color.
vol <- filter(res_df,is.finite(log2FoldChange),!is.na(pvalue)) |>
  mutate(neglogp=-log10(pmax(pvalue,.Machine$double.xmin)))
lab <- vol |> filter(significant_FDR05) |> arrange(padj,pvalue) |> head(30)
p_vol <- ggplot(vol,aes(log2FoldChange,neglogp,color=sig)) + geom_point(alpha=.75,size=1.5) +
  scale_color_manual(values=c(glucose='orange',mucin='purple','n.s.'='grey65')) +
  geom_vline(xintercept=0,linetype='dashed',color='grey50') +
  geom_text_repel(data=lab,aes(label=locus_id),size=2.5,max.overlaps=Inf,show.legend=FALSE) +
  labs(x='log2 fold change (mucin / glucose)',y='-log10 nominal p-value',color='FDR < 0.05',
       title='RT M11: mucin vs glucose',subtitle='4 mucin vs 3 glucose cultures; sample 20 excluded') + theme_classic()
ggsave(file.path(outdir,'Volcano_mucin_vs_glucose.pdf'),p_vol,width=8,height=6)

# Descriptive QC: all 8 samples using supplied percentages, not DESeq2.
# Sample 20 is included ONLY here, and marked as excluded.
qc <- prcomp(t(log2(pct+0.001)),center=TRUE,scale.=FALSE)
qc_df <- as.data.frame(qc$x[,1:2]) |> rownames_to_column('ID') |>
  left_join(samples_all |> as_tibble(),by='ID')
qv <- 100*qc$sdev^2/sum(qc$sdev^2)
p_qc <- ggplot(qc_df,aes(PC1,PC2,color=media,shape=included)) + geom_point(size=3) +
  geom_text_repel(aes(label=shortid),show.legend=FALSE) +
  scale_color_manual(values=c(GLUC='black',GMUC='orange',CMUC='purple')) +
  labs(x=sprintf('PC1: %.1f%%',qv[1]),y=sprintf('PC2: %.1f%%',qv[2]),title='Descriptive QC: all cultures (S21 percentages)') + theme_classic()
ggsave(file.path(outdir,'PCA_QC_all_samples.pdf'),p_qc,width=7,height=5)
write.csv(qc_df,file.path(outdir,'PCA_QC_all_samples.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(outdir,'sessionInfo.txt'))
print(table(samples$csource,samples$media))
print(table(res_df$sig))
