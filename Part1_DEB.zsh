#####################################
# Project: Annotation to TAIR
#
# Part 1: Annotation to TAIR - DEB (H2)
#
# 2026 March 23
# by: Yue Yu
#
#####################################

#---------------------------
# Step 1: Make arab database with ara.pep
#---------------------------

# Download protien seq of arabidopsis from TAIR: https://www.arabidopsis.org/download/list?dir=Sequences
# Install diamond v2.1.24 from: https://github.com/bbuchfink/diamond/releases

cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/TAIR
/AsteroidScratch/Annotation_YueYu/software/diamond-2.1.24/build/diamond makedb --in TAIR10_pep_20101214.pep -d arab


#---------------------------
# Step 2: Align sunflower.pep to arab database
#---------------------------

cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/DEB_H2

db="/AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/TAIR/arab.dmnd"
query="/AsteroidScratch/for_Eric/annotation_result/DEB_H2/braker.aa"

/AsteroidScratch/Annotation_YueYu/software/diamond-2.1.24/build/diamond blastp \
  --db $db \
  --query $query \
  --out blastp.tab \
  --outfmt 6 \
  --evalue 1e-5 \
  --max-target-seqs 20 \
  --threads 10

# Very quick run: 38546 queries aligned


head blastp.tab
g28844.t1	AT3G24255.1	33.8	373	203	7	747	1110	12	349	2.32e-61	224
g28844.t1	AT5G18880.1	29.8	248	168	4	923	1166	1	246	1.28e-32	129
g28844.t1	ATMG01250.1	42.4	66	38	0	632	697	14	79	5.07e-08	52.8
g28846.t1	AT5G17930.1	64.2	162	56	1	1	162	621	780	1.42e-65	213
g28846.t2	AT5G17930.1	65.3	167	56	1	5	171	616	780	1.40e-68	222
g28847.t1	AT4G33220.1	57.7	497	170	7	37	500	34	523	1.63e-200	567
g28847.t1	AT3G43270.1	57.0	493	174	8	37	502	46	527	1.53e-196	557
g28847.t1	AT3G05620.1	48.6	459	196	7	69	502	100	543	9.61e-145	426
g28847.t1	AT3G49220.1	48.9	458	200	9	69	501	149	597	2.47e-139	414
g28847.t1	AT5G53370.1	45.2	500	240	9	27	501	96	586	2.28e-134	401

#col1: query ID
#col2: subject ID
#col3: % identity - Percent of identical amino acids in alignment
#col4: alignment length - Length of aligned region (AA)
#col5: mismatch - Non-identical positions
#col6: gap - Number of gaps introduced
#col7: query start
#col8: query end
#col9: subject start
#col10: subject end
#col11: E-value - Probability of match occurring by chance, lower better
#col12: Overall alignment score - higher better

wc -l blastp.tab
#364,871 blastp.tab



#---------------------------
# Step 3: Filter aligned reads
#---------------------------

# Pick best hit (ONLY)
# - Filter: % identity > 65

# - same gene (query ID)
# - highest bit score
# - lowest e-value
# - highest identity

awk '{if ($3>65) print $0}' blastp.tab > blastp.65.tab
sort blastp.65.tab > blastp.65.sort.tab

wc -l blastp.65.tab
# 52,012 blastp.65.tab



#---------------------------
# Step 4: Extract, form final table
#---------------------------

# Input file 1: Sunflower GTF - Extract coordinates + gene IDs
# Input file 2: Sorted DIAMOND BLASTP output - Matched sunflower <-> Arabidopsis gene IDs
# Input file 3: Arabidopsis functional info (from Zhiqin) - Maps Arabidopsis gene IDs → descriptions
# Input file 4: Arabidopsis gene symbols ???? - Maps locus → gene symbol

cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/DEB_H2

R

library(dplyr)
library(readr)
library(stringr)

# 1. Load sunflower GTF and create gene BED
gtf_file <- "/AsteroidScratch/for_Eric/annotation_result/DEB_H2/braker.gtf"
genes_gtf <- read_tsv(gtf_file, col_names = FALSE)
genes_gtf <- genes_gtf %>% filter(X3 == "transcript")
# dim(genes_gtf)
# 50,138     9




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
genes_bed_5kb$chr <- sub("^Chr","DEB_Chr", genes_bed_5kb$chr)
write.table(genes_bed_5kb, "DEB_genes_bed_5kb.tsv",sep = "\t",row.names = FALSE, quote = FALSE)
# 50,139 DEB_genes_bed_5kb.tsv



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
write_tsv(output_df, "DEB_H2_TAIR10_blast_2026March24.tsv")

# 8 COLUMNS IN TOTAL (OUTPUT)
# gene_id \t chromosome \t start \t end \t at_id \t at_locus \t gene_symbol \t tair10_annotation



# 8. Move a copy to local laptop
cd /Users/yueyu/Desktop/REF_DEB_PRA/Annotation_to_TAIR_function
scp yue_yu@sundance.zoology.ubc.ca:"/AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/DEB_H2/DEB_H2_TAIR10_blast_2026March24.tsv" .


# 9. Move a copy to FIR for GEA overlap
cd /AsteroidScratch/Annotation_YueYu/Ji_BRAKER_to_TAIR_homolog/DEB_H2
scp *.tsv yueyu@fir.computecanada.ca:"/home/yueyu/scratch/GBS/LFMM_DEB_FLORIDA/gene_check/"


# END