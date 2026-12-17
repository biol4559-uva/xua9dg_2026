library(data.table)
library(ggplot2)
library(rstatix)
library(ggpubr)
library(foreach)
library(doParallel)
library(Rsamtools)
library(GenomicRanges)
library(dplyr)
library(pheatmap)
library(patchwork)
library(ggplotify)
library(Iranges)

## Calculate the converage for memebers of the microbiome

fl <- system("ls -d /standard/BerglandTeach/mapping_output/*PRJEB5713*/*.original.bam", intern=T)
fl

rd <- foreach(bamFile=fl, .combine="rbind") %dopar% {
  
  message(bamFile)
  
  if(!file.exists(paste0(bamFile, ".bai")))
    indexBam(bamFile)
  
  stats <- as.data.table(idxstatsBam(bamFile))
  
  stats[, species := NA_character_]
  
  stats[grepl("E_faecalis", seqnames), species := "E_faecalis"]
  stats[grepl("C_morbifer", seqnames), species := "C_morbifer"]
  stats[grepl("P_alcalifaciens", seqnames), species := "P_alcalifaciens"]
  stats[grepl("P_burhodogranariea", seqnames), species := "P_burhodogranariea"]
  stats[grepl("A_pomorum", seqnames), species := "A_pomorum"]
  stats[grepl("C_intestini", seqnames), species := "C_intestini"]
  
  stats <- stats[!is.na(species)]
  
  out <- stats[, .(
    mapped = sum(mapped),
    seqlength = sum(seqlength)
  ), by = species]
  #assuming a 150bp read length
  out[, coverage := mapped * 150 / seqlength]
  out[, samp := basename(bamFile)]
  
  out
}

#plot microbiome coverage

coverage.plot <-
  ggplot(rd, aes(x = species, y = coverage)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.5) +
  scale_y_log10() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

coverage.plot

### load in BAM files

bam.files <- list.files(
  "/standard/BerglandTeach/mapping_output",
  pattern="\\original.bam$",
  full.names=TRUE,
  recursive=TRUE
)
bam.files

bam.files <- bam.files[
  grepl("PRJEB5713", bam.files)
]
table(file.exists(bam.files))
sum(is.na(bam.files))
bam.files[is.na(bam.files)]
window.size <- 1500

parallel::detectCores()
cl <- makeCluster(4)
registerDoParallel(cl)


### Compare read depth between treatmeants

# Define microbiome species
microbes <- c(
  "A_pomorum",
  "C_intestini",
  "C_morbifer",
  "E_faecalis",
  "P_alcalifaciens",
  "P_burhodogranariea"
)

## data table read depth

read.depth <- rbindlist(
  lapply(bam.files, function(bam) {
    
    idx <- as.data.table(idxstatsBam(bam))
    
    idx[, seqnames := as.character(seqnames)]
    
    sample.name <- sub(
      "\\.original\\.bam$",
      "",
      basename(bam)
    )
    
    totalMapped <- sum(idx$mapped)
    
    # Count reads for each bacterial species
    species.counts <- rbindlist(
      lapply(microbes, function(sp) {
        
        data.table(
          sample = sample.name,
          species = sp,
          totalMapped = totalMapped,
          mappedReads = sum(
            idx$mapped[
              grepl(sp, idx$seqnames, fixed = TRUE)
            ]
          )
        )
      })
    )
    
    species.counts
  }),
  fill = TRUE
)

read.depth[, rpm :=
             fifelse(
               totalMapped > 0,
               mappedReads / totalMapped * 1e6,
               NA_real_
             )
]

read.depth[, treatment := fifelse(
  grepl("control", sample, ignore.case = TRUE),
  "Control",
  fifelse(
    grepl("contsys", sample, ignore.case = TRUE),
    "ContSys",
    fifelse(
      grepl("virsys", sample, ignore.case = TRUE),
      "VirSys",
      NA_character_
    )
  )
)]

read.depth[, treatment := factor(
  treatment,
  levels = c("Control", "ContSys", "VirSys")
)]

microbe.plot <- ggplot(
  read.depth[!is.na(treatment)],
  aes(
    x = treatment,
    y = rpm,
    color = treatment
  )
) +
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.3
  ) +
  geom_jitter(
    width = 0.1,
    size = 2.5
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.4,
    color = "black"
  ) +
  facet_wrap(
    ~species,
    scales = "free_y",
    ncol = 3
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 10),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  ) +
  labs(
    x = "Treatment",
    y = "RPM mapped reads"
  )

microbe.plot

### A. pomorum analysis

##window analysis

cov.dt <- foreach(
  bam = bam.files,
  .combine = rbind,
  .packages = c("Rsamtools","data.table"))%dopar% {
    
    message(basename(bam))
    
    idx <- as.data.table(idxstatsBam(bam))
    
    keep.contigs <- idx[
      grepl("A_pomorum", seqnames) &
        mapped >= 50,
      as.character(seqnames)
    ]
    
    x <- scanBam(
      bam,
      param = ScanBamParam(
        what = c("rname","pos")
      )
    )[[1]]
    
    dt <- data.table(
      chr = as.character(x$rname),
      pos = x$pos
    )
    
    dt <- dt[
      chr %in% keep.contigs
    ]
    
    dt[, window := floor((pos - 1)/1500)]
    
    dt <- dt[
      ,
      .(nReads = .N),
      by = .(chr, window)
    ]
    
    dt[, sample := sub(
      "\\.original\\.bam$",
      "",
      basename(bam)
    )]
    
    dt
  }

cov.dt[, treatment := fifelse(
  grepl("control", sample, ignore.case = TRUE),
  "Control",
  fifelse(
    grepl("contsys", sample, ignore.case = TRUE),
    "ContSys",
    fifelse(
      grepl("virsys", sample, ignore.case = TRUE),
      "VirSys",
      NA_character_
    )
  )
)]

cov.dt <- cov.dt[!is.na(treatment)]

# total A. pomorum reads per sample
cov.dt[, totalPomReads := sum(nReads),
       by = sample]

# reads per million A. pomorum reads
cov.dt[, rpm := 1e6 * nReads / totalPomReads]

contig.dt <- cov.dt[
  ,
  .(
    rpm = sum(rpm)
  ),
  by = .(sample, chr)
]

contig.dt[, treatment :=
            fifelse(
              grepl("Control", sample), "Control",
              fifelse(
                grepl("ContSys", sample), "ContSys",
                "VirSys"
              )
            )
]

contig.dt[, treatment :=
            fifelse(
              grepl("control", sample, ignore.case = TRUE), "Control",
              fifelse(
                grepl("contsys", sample, ignore.case = TRUE), "ContSys",
                "VirSys"
              )
            )
]

contig.dt[, sample := gsub(
  "PRJEB5713-VirSys",
  "PRJEB5713_VirSys",
  sample,
  ignore.case = TRUE
)]

contig.dt[, sample := gsub(
  "Virsys",
  "VirSys",
  sample,
  ignore.case = TRUE
)]

contig.mean <- contig.dt[
  ,
  .(
    meanRPM = mean(rpm),
    seRPM = sd(rpm)/sqrt(.N)
  ),
  by = .(chr, treatment)
]

wide.contig <- dcast(
  contig.mean,
  chr ~ treatment,
  value.var = "meanRPM"
)

wide.contig[, log2FC_Control_VirSys :=
              log2((Control + 1) /
                     (VirSys + 1))]

wide.contig[, log2FC_Control_ContSys :=
              log2((Control + 1) /
                     (ContSys + 1))]

wide.contig[, log2FC_ContSys_VirSys :=
              log2((ContSys + 1) /
                     (VirSys + 1))]


plot.dt <- melt(
  wide.contig,
  id.vars = "chr",
  measure.vars = c(
    "log2FC_Control_VirSys",
    "log2FC_Control_ContSys",
    "log2FC_ContSys_VirSys"
  ),
  variable.name = "comparison",
  value.name = "log2FC"
)


contig.plot <-
  ggplot(
    contig.mean,
    aes(
      reorder(chr, meanRPM),
      meanRPM,
      fill = treatment
    )
  ) +
  geom_col(
    position = position_dodge()
  ) +
  geom_errorbar(
    aes(
      ymin = meanRPM - seRPM,
      ymax = meanRPM + seRPM
    ),
    width = 0.2,
    position = position_dodge(0.9)
  ) +
  coord_flip() +
  theme_bw() +
  labs(
    x = "A. pomorum contig",
    y = "Normalized abundance (RPM)"
  )

contig.plot


### Annotate genes in A. pomorum contigs

# Load GTF annotation
gtf <- fread(
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/193/245/GCF_000193245.1_ASM19324v1/GCF_000193245.1_ASM19324v1_genomic.gtf.gz",
  sep = "\t",
  header = FALSE,
  skip = "#"
)

setnames(
  gtf,
  c(
    "dm001_chr", "source", "feature",
    "start", "end", "score",
    "strand", "frame", "attributes"
  )
)

# Load reference FASTA
dm001 <- readDNAStringSet(
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/193/245/GCF_000193245.1_ASM19324v1/GCF_000193245.1_ASM19324v1_genomic.fna.gz"
)

# Load your A. pomorum contigs
ap <- readDNAStringSet(
  "/scratch/xua9dg/A_pomorum.fasta"
)

# Standardize FASTA names
names(dm001) <- sub(" .*", "", names(dm001))
names(ap) <- sub(" .*", "", names(ap))

exact.matches <- data.table(
  chr = names(ap),
  dm001_chr = names(dm001)[
    match(
      as.character(ap),
      as.character(dm001)
    )
  ]
)

# Keep exact sequence matches
exact.matches <- exact.matches[
  !is.na(dm001_chr)
]

head(exact.matches)

cov.annot <- copy(cov.dt)

window.size <- 1500L

cov.annot[, windowStart :=
            as.integer(window * window.size + 1L)
]

cov.annot[, windowEnd :=
            as.integer(windowStart + window.size - 1L)
]

cov.annot <- merge(
  cov.annot,
  exact.matches,
  by = "chr",
  all.x = TRUE
)

genes <- copy(
  gtf[feature == "gene"]
)

genes[, gene_id :=
        sub(
          '.*gene_id "([^"]+)".*',
          '\\1',
          attributes
        )
]

genes[!grepl('gene_id "', attributes),
      gene_id := NA_character_]

genes[, locus_tag :=
        sub(
          '.*locus_tag "([^"]+)".*',
          '\\1',
          attributes
        )
]

genes[!grepl('locus_tag "', attributes),
      locus_tag := NA_character_]

genes[, gene_name :=
        sub(
          '.*gene "([^"]+)".*',
          '\\1',
          attributes
        )
]

genes[!grepl('gene "', attributes),
      gene_name := NA_character_]

cov.annot <- cov.annot[
  !is.na(dm001_chr)
]

genes <- genes[
  !is.na(gene_id) &
    !is.na(dm001_chr)
]

setkey(
  genes,
  dm001_chr,
  start,
  end
)


annotated <- foverlaps(
  cov.annot,
  genes,
  by.x = c(
    "dm001_chr",
    "windowStart",
    "windowEnd"
  ),
  by.y = c(
    "dm001_chr",
    "start",
    "end"
  ),
  type = "any",
  nomatch = NA
)

#save(annotated, file="/scratch/xua9dg/A_pomorum/annotated.Rdata")
load(file="/scratch/xua9dg/A_pomorum/annotated.Rdata")

annotated[, gene_name :=
            sub(
              '.*gene "([^"]+)".*',
              '\\1',
              attributes
            )
]

annotated[!grepl('gene "', attributes),
          gene_name := NA]

wide.dt <- dcast(
  contig.mean,
  chr ~ treatment,
  value.var = "meanRPM"
)

wide.dt[, VirSys_vs_Control :=
          log2((VirSys + 1)/(Control + 1))
]

wide.dt[, ContSys_vs_Control :=
          log2((ContSys + 1)/(Control + 1))
]

wide.dt[, VirSys_vs_ContSys :=
          log2((VirSys + 1)/(ContSys + 1))
]

wide.dt[, maxFC := pmax(
  abs(VirSys_vs_Control),
  abs(ContSys_vs_Control),
  abs(VirSys_vs_ContSys),
  na.rm = TRUE
)]

top.contigs <- wide.dt[
  is.finite(VirSys_vs_Control)
][
  order(-abs(VirSys_vs_Control))
][1:5]$chr

candidate.genes <- unique(
  annotated[
    chr %in% top.contigs,
    .(
      chr,
      gene_id,
      locus_tag,
      gene_name
    )
  ]
)

candidate.genes

table(
  candidate.genes$gene_name,
  useNA = "ifany"
)
sort(
  table(candidate.genes$gene_name),
  decreasing = TRUE
)

table(annotated$feature)

table(gtf$feature)

cds <- gtf[feature == "CDS"]

head(cds$attributes, 10)

grep("product", cds$attributes, value = TRUE)[1:10]

cds <- gtf[feature == "CDS"]

cds[, gene_id :=
      sub('.*gene_id "([^"]+)".*',
          '\\1',
          attributes)]

cds[, locus_tag :=
      sub('.*locus_tag "([^"]+)".*',
          '\\1',
          attributes)]

cds[, product :=
      sub('.*product "([^"]+)".*',
          '\\1',
          attributes)]

cds[, go_function :=
      sub('.*go_function "([^"]+)".*',
          '\\1',
          attributes)]

cds[!grepl('go_function "', attributes),
    go_function := NA]

sum(!is.na(cds$go_function))

go.lookup <- unique(
  cds[
    !is.na(go_function),
    .(
      gene_id,
      locus_tag,
      product,
      go_function
    )
  ]
)

top.contigs <- wide.dt[
  order(-abs(maxFC))
][1:20]$chr

candidate.genes <- unique(
  annotated[
    chr %in% top.contigs,
    .(
      gene_id,
      locus_tag
    )
  ]
)

candidate.genes <- merge(
  candidate.genes,
  go.lookup,
  by = c("gene_id","locus_tag"),
  all.x = TRUE
)


background.genes <- unique(
  go.lookup$gene_id
)

test.genes <- unique(
  candidate.genes$gene_id
)

go.db <- unique(
  go.lookup[
    ,
    .(gene_id, go_function)
  ]
)

go.enrich <- go.db[
  ,
  {
    in.term <- unique(gene_id)
    
    data.table(
      overlap =
        sum(test.genes %in% in.term),
      
      term.size =
        length(in.term)
    )
  },
  by = go_function
]

bg <- unique(go.lookup$gene_id)
test <- unique(candidate.genes$gene_id)

go.lookup[
  gene_id %in% candidate.genes$gene_id &
    !is.na(go_function),
  .N,
  by = go_function
][order(-N)][1:20]

go.lookup[
  gene_id %in% candidate.genes$gene_id &
    !is.na(product),
  .N,
  by = product
][order(-N)][1:30]

product.counts <- go.lookup[
  gene_id %in% candidate.genes$gene_id &
    !is.na(product),
  .N,
  by = product
][order(-N)]

head(product.counts, 20)

top.products <- product.counts[1:12]

products.plot <-
  ggplot(
    top.products,
    aes(
      reorder(product, N),
      N
    )
  ) +
  geom_col() +
  coord_flip() +
  labs( y = "Gene Count", x = "Products", title = "Functional annotation of treatment-associated A. pomorum contigs") +
  theme_bw()

products.plot

products.of.interest <- c(
  "MFS transporter",
  "ABC transporter ATP-binding protein",
  "LysR family transcriptional regulator"
)

product.genes <- go.lookup[
  product %in% products.of.interest,
  .(
    gene_id,
    product
  )
]

gene.product <- merge(
  unique(
    annotated[, .(
      gene_id,
      chr
    )]
  ),
  product.genes,
  by = "gene_id"
)

contig.sample <- contig.dt[
  ,
  .(
    rpm = sum(rpm)
  ),
  by = .(
    chr,
    sample
  )
]

product.sample <- merge(allow.cartesian=TRUE,
                        gene.product,
                        contig.sample,
                        by = "chr"
)

product.sample.sum <- product.sample[
  ,
  .(
    rpm = sum(rpm)
  ),
  by = .(
    product,
    sample
  )
]

mat <- dcast(
  product.sample.sum,
  product ~ sample,
  value.var = "rpm",
  fill = 0
)

rownames(mat) <- mat$product

mat <- as.matrix(mat[, -1])

mat.z <- t(
  scale(
    t(log10(mat + 1))
  )
)

heatmap.plot <-
  pheatmap(
    mat.z,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    border_color = NA,
    color = colorRampPalette(
      c("#313695","white","#A50026")
    )(100),
    main = "Transport and Regulatory Products"
  )

heat.plot <- as.ggplot(heatmap.plot)
heat.plot

mat <- dcast(
  contig.dt,
  chr ~ sample,
  value.var = "rpm",
  fill = 0
)

contig.names <- mat$chr

X <- t(as.matrix(mat[, -1]))

colnames(X) <- contig.names

X.percent <- sweep(
  X,
  1,
  rowSums(X),
  FUN = "/"
) * 100

X.log <- log10(X.percent + 1)

X.log <- X.log[
  ,
  apply(X.log, 2, sd) > 0,
  drop = FALSE
]

pca <- prcomp(
  X.log,
  center = TRUE,
  scale. = TRUE
)

variance.percent <- 100 *
  pca$sdev^2 / sum(pca$sdev^2)

pca.dt <- data.table(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

pca.dt[, treatment := fifelse(
  grepl("control", sample, ignore.case = TRUE),
  "Control",
  fifelse(
    grepl("contsys", sample, ignore.case = TRUE),
    "ContSys",
    fifelse(
      grepl("virsys", sample, ignore.case = TRUE),
      "VirSys",
      NA_character_
    )
  )
)]

table(pca.dt$treatment)

pca.plot <-
  ggplot(
    pca.dt,
    aes(PC1, PC2, color = treatment)
  ) +
  geom_point(size = 4) +
  theme_bw() +
  labs(
    x = paste0("PC1 (", round(variance.percent[1], 1), "%)"),
    y = paste0("PC2 (", round(variance.percent[2], 1), "%)"),
    color = "Treatment"
  )

pca.plot

product.stats <- as.data.frame(product.sample.sum)

product.stats <- as.data.table(product.stats)

product.stats[, treatment := fifelse(
  grepl("control", sample, ignore.case = TRUE),
  "Control",
  fifelse(
    grepl("contsys", sample, ignore.case = TRUE),
    "ContSys",
    fifelse(
      grepl("virsys", sample, ignore.case = TRUE),
      "VirSys",
      NA_character_
    )
  )
)]

product.stats[, treatment := factor(
  treatment,
  levels = c("Control", "ContSys", "VirSys")
)]

comparisons <- list(
  c("Control", "VirSys"),
  c("Control", "ContSys"),
  c("ContSys", "VirSys")
)

pairwise.results <- as.data.frame(product.stats) %>%
  group_by(product) %>%
  wilcox_test(
    rpm ~ treatment,
    comparisons = list(
      c("Control", "VirSys"),
      c("Control", "ContSys"),
      c("ContSys", "VirSys")
    ),
    p.adjust.method = "none",
    exact = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    p.adj = p.adjust(p, method = "BH")
  )

pairwise.results

new_products.plot <-
  ggplot(
    product.stats,
    aes(
      x = treatment,
      y = rpm,
      fill = treatment
    )
  ) +
  geom_boxplot(
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.1,
    size = 2
  ) +
  facet_wrap(
    ~ product,
    scales = "free_y"
  ) +
  theme_bw() +
  labs(
    x = "Treatment",
    y = "Normalized abundance (RPM)",
    title = "Product-associated abundance across treatments"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

new_products.plot

product.stats[
  ,
  .(
    meanRPM = mean(rpm),
    medianRPM = median(rpm),
    sdRPM = sd(rpm),
    minRPM = min(rpm),
    maxRPM = max(rpm)
  ),
  by = .(product, treatment)
][order(product, treatment)]

product.means <- product.stats[
  ,
  .(
    meanRPM = mean(rpm)
  ),
  by = .(product, treatment)
]

product.wide <- dcast(
  product.means,
  product ~ treatment,
  value.var = "meanRPM"
)

product.wide[, VirSys_vs_Control :=
               log2((VirSys + 1)/(Control + 1))
]

product.wide[, VirSys_vs_ContSys :=
               log2((VirSys + 1)/(ContSys + 1))
]

product.wide
product.stats <- as.data.table(product.stats)

product.means <- product.stats[
  ,
  .(
    meanRPM = mean(rpm, na.rm = TRUE),
    medianRPM = median(rpm, na.rm = TRUE),
    sdRPM = sd(rpm, na.rm = TRUE),
    seRPM = sd(rpm, na.rm = TRUE) / sqrt(.N)
  ),
  by = .(product, treatment)
]

product.means[order(product, treatment)]

product.wide <- dcast(
  product.means,
  product ~ treatment,
  value.var = "meanRPM"
)

product.wide[, VirSys_vs_Control :=
               log2((VirSys + 1)/(Control + 1))
]

product.wide[, ContSys_vs_Control :=
               log2((ContSys + 1)/(Control + 1))
]

product.wide[, VirSys_vs_ContSys :=
               log2((VirSys + 1)/(ContSys + 1))
]

product.wide[
  ,
  .(
    product,
    Control,
    ContSys,
    VirSys,
    VirSys_vs_Control,
    ContSys_vs_Control,
    VirSys_vs_ContSys
  )
]

# Convert fold changes to long format
fc.long <- melt(
  product.wide,
  id.vars = "product",
  measure.vars = c(
    "VirSys_vs_Control",
    "ContSys_vs_Control",
    "VirSys_vs_ContSys"
  ),
  variable.name = "comparison",
  value.name = "log2FC"
)

# Create matching comparison labels
fc.long[, comparison := as.character(comparison)]

pairwise.dt <- as.data.table(pairwise.results)

pairwise.dt[, comparison := paste(
  group2,
  "vs",
  group1,
  sep = "_"
)]

# Merge effect sizes and significance
results.final <- merge(
  fc.long,
  pairwise.dt[
    ,
    .(product, comparison, p, p.adj)
  ],
  by = c("product", "comparison"),
  all.x = TRUE
)

results.final

pairwise.dt[, comparison := fifelse(
  group1 == "Control" & group2 == "VirSys",
  "VirSys_vs_Control",
  fifelse(
    group1 == "Control" & group2 == "ContSys",
    "ContSys_vs_Control",
    "VirSys_vs_ContSys"
  )
)]

results.final[, significance := fifelse(
  p.adj < 0.001, "***",
  fifelse(
    p.adj < 0.01, "**",
    fifelse(
      p.adj < 0.05, "*", "ns"
    )
  )
)]


log2fc.plot <-
  ggplot(
    results.final,
    aes(
      x = comparison,
      y = log2FC,
      fill = log2FC > 0
    )
  ) +
  geom_col(width = 0.7) +
  geom_text(
    aes(
      label = significance
    ),
    vjust = ifelse(
      results.final$log2FC > 0,
      -0.5,
      1.5
    ),
    size = 5
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  facet_wrap(
    ~product,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "TRUE" = "steelblue",
      "FALSE" = "steelblue"
    ),
    guide = "none"
  ) +
  theme_bw() +
  labs(
    x = "Treatment comparison",
    y = expression(log[2]~"fold change"),
    title = "Treatment-associated differences in bacterial functions"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    plot.margin = margin(t = 15, r = 20, b = 10, l = 10)
  )

log2fc.plot

product.wide

layout <- "
  AC
BC"

A_combined.plot <- (coverage.plot | microbe.plot) +
  plot_annotation(
    tag_levels = "A"
  )

A_combined.plot

B_combined.plot <- (contig.plot | pca.plot) +
  plot_annotation(
    tag_levels = "A"
  )

B_combined.plot

C_combined.plot <- (new_products.plot | log2fc.plot) +
  plot_annotation(
    tag_levels = "A"
  )

C_combined.plot

heat.plot <- plot_annotation("C")
heat.plot
