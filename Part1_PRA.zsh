#####################################
# Project: Annotation to TAIR
#
# Part 1: Annotation to TAIR - PRA (H2)
#
# 2026 March 23
# by: Yue Yu
#
#####################################


#---------------------------
# Step 1: Make arab database with ara.pep
#---------------------------
# DONE

#---------------------------
# Step 2: Align sunflower.pep to arab database
#---------------------------

cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/PRA_H2

db="/AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/TAIR/arab.dmnd"
query="/AsteroidScratch/for_Eric/annotation_result/PRA_H2/braker.aa"

/AsteroidScratch/Annotation_YueYu/software/diamond-2.1.24/build/diamond blastp \
  --db $db \
  --query $query \
  --out blastp.tab \
  --outfmt 6 \
  --evalue 1e-5 \
  --max-target-seqs 20 \
  --threads 10

wc -l blastp.tab
# 367,229 blastp.tab

#---------------------------
# Step 3: Filter aligned reads
#---------------------------

awk '{if ($3>65) print $0}' blastp.tab > blastp.65.tab
sort blastp.65.tab > blastp.65.sort.tab

wc -l blastp.65.tab
# 51,738 blastp.65.sort.tab



#---------------------------
# Step 4:  Extract, form final table
#---------------------------

cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/PRA_H2

R

library(dplyr)
library(readr)
library(stringr)

# 1. Load sunflower GTF and create gene BED
gtf_file <- "/AsteroidScratch/for_Eric/annotation_result/PRA_H2/braker.gtf"
genes_gtf <- read_tsv(gtf_file, col_names = FALSE)
genes_gtf <- genes_gtf %>% filter(X3 == "transcript")
# dim(genes_gtf)
# 51,026     9

genes_bed <- genes_gtf %>%
  mutate(
    gene_id = X9,
    start = X4 - 1,
    end = X5
  ) %>%
  select(chr = X1, start, end, gene_id)

# Optionally create ±5kb BED
genes_bed_5kb <- genes_bed %>%
  mutate(
    start5kb = pmax(start - 5000, 0),
    end5kb = end + 5000
  )

# Change CHR names, then save
genes_bed_5kb$chr <- sub("^seq","PRA_chr", genes_bed_5kb$chr)
write.table(genes_bed_5kb, "PRA_genes_bed_5kb.tsv",sep = "\t",row.names = FALSE, quote = FALSE)
# 51,027 PRA_genes_bed_5kb.tsv


# 2. Load Arabidopsis functional descriptions
fun_des <- read_tsv("/AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/TAIR/TAIR10_functional_descriptions")
fun_dict <- as.data.frame(fun_des)
rownames(fun_dict) <- fun_dict$Model_name
fun_dict$Model_name <- NULL


# 3. Load gene aliases
alias <- read_tsv("/AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/TAIR/gene_aliases_20230105.txt")

# 4. Load sorted BLAST output
blast <- read_tsv("blastp.65.tab",
                  col_names = c("query","subject","identity","align_len",
                                "mismatches","gap_open","qstart","qend",
                                "sstart","send","evalue","bitscore"))

# 5. Initialize output
output <- list()
best_hits <- c()


# 6. Loop through BLAST results
for(i in 1:nrow(blast)) {
  row <- blast[i, ]
  gene_id <- row$query
  if(!(gene_id %in% best_hits)) {
    
    # Arap ID
    at_id <- row$subject
   
    # Arap function
    fun_line <- paste(fun_dict[at_id, ], collapse = "\t")
    locus <- str_remove(at_id, "\\.[0-9]+$")

    # coordinates
    pos <- genes_bed[genes_bed$gene_id == gene_id, c(1,2,3)]
    
    # gene symbol (aliases) if exists
    symbol <- alias %>% filter(locus_name == locus) %>% pull(2)
    if(length(symbol) == 0) symbol <- NA
    
    output[[length(output)+1]] <- c(gene_id, pos$chr, pos$start, pos$end, at_id, locus, symbol, fun_line)
    best_hits <- c(best_hits, gene_id)
  } # end of gene_id loop

print(i)

} # end of i loop



# 7. Save as TSV
output_df <- do.call(rbind, output) %>% as.data.frame(stringsAsFactors = FALSE)
output_df <- output_df[,1:8]
colnames(output_df) <- c("gene_id","chromosome","start","end","at_id","at_locus","gene_symbol", "tair10_annotation")
write_tsv(output_df, "PRA_H2_TAIR10_blast_2026March25.tsv")


# 8. Move a copy to local laptop
cd /Users/yueyu/Desktop/REF_DEB_PRA/Annotation_to_TAIR_function
scp yue_yu@sundance.zoology.ubc.ca:"/AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/PRA_H2/PRA_H2_TAIR10_blast_2026March25.tsv" .



# 9. Move a copy to FIR for GEA overlap
cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/PRA_H2
scp *.tsv yueyu@fir.computecanada.ca:"/home/yueyu/scratch/Texas_only_DEB_PRA/LFMM_DEB_PRA_TEXAS/gene_check/"




# END