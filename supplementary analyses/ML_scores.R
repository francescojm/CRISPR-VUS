# The CRISPR-VUS-tested variants were provided as input to CancerVar, CADD, and REVEL
# using their original coordinates and allele representation. However, after scoring,
# the three tools sometimes returned the same variants in a different representation.
# This script maps the tool scores back to the original tested variants. The mapping
# requires several steps because insertions and deletions may use different coordinates
# or allele representations, some outputs follow ANNOVAR conventions, and the original
# variants may include additional identical flanking bases.
# CancerVar (which is gene-aware) also requires the conversion of previous and alias
# gene symbols to current HGNC symbols. REVEL requires only exact matching, while
# CancerVar and CADD require these additional normalization and matching steps.

# Set working directory to root folder 


library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(purrr)

res_dir <- "results"
data_dir <- "data"

input_file <- file.path(res_dir, "_totalTestedVariants.tsv")
output_file <- file.path(res_dir, "_totalTestedVariants_with_MLtool_scores.tsv")

cancervar_file <- file.path(data_dir, "raw/candidate_variants_full.hg38_multianno.txt.cancervar")
cadd_file_1 <- file.path(data_dir, "raw/CADD_candidates1.tsv")
cadd_file_2 <- file.path(data_dir, "raw/CADD_candidates2.tsv")
revel_file <- file.path(data_dir, "raw/candidate_variants_revel.hg38_multianno.txt")

# function to create variant id
make_key <- function(chr, pos, ref, alt) paste(chr, pos, ref, alt, sep = ":")

# Mapping old gene symbols to current HGNC symbols
hgnc <- read_tsv(file.path(data_dir, "raw/hgnc_complete_set.txt"), show_col_types = FALSE)

# mapping table from previous symbols to current HGNC symbol
hgnc_map <- bind_rows(
  # approved HGNC symbols mapping to themselves
  hgnc %>% transmute(input_symbol = symbol, approved_symbol = symbol),
  # take HGNC alias symbols, split multiple aliases separated by |, and map each alias to the approved symbol
  hgnc %>% select(symbol, alias_symbol) %>% separate_rows(alias_symbol, sep = "\\|") %>%
    transmute(input_symbol = alias_symbol, approved_symbol = symbol),
  # the same for previous/old symbols
  hgnc %>% select(symbol, prev_symbol) %>% separate_rows(prev_symbol, sep = "\\|") %>%
    transmute(input_symbol = prev_symbol, approved_symbol = symbol)
) %>%
  # all symbols to uppercase and remove extra spaces
  mutate(across(everything(), ~ str_trim(str_to_upper(as.character(.x))))) %>%
  filter(!is.na(input_symbol), input_symbol != "") %>%
  distinct() %>% group_by(input_symbol) %>% filter(n_distinct(approved_symbol) == 1) %>% ungroup()

# convert gene symbols to current HGNC symbols
convert_gene <- function(x, map = hgnc_map) {
  x <- str_trim(str_to_upper(as.character(x)))
  mapped <- map$approved_symbol[match(x, map$input_symbol)]
  if_else(is.na(mapped), x, mapped)
}

# check whether CancerVar gene annotation matches original gene after HGNC normalization
gene_matches_hgnc <- function(cancervar_gene, original_gene, map = hgnc_map) {
  cv_tokens <- str_split(str_to_upper(as.character(cancervar_gene)), "[,;[:space:]/|:()]+")
  original_gene <- convert_gene(original_gene, map)
  
  map2_lgl(cv_tokens, original_gene, function(tokens, gene) {
    gene %in% convert_gene(tokens[tokens != ""], map)
  })
}

# Find matches where the variant in totalTestedVariants has extra sequence added around the variant as annotated in the tools output
# This is needed because ANNOVAR-like annotations from CADD and CancerVar otherwise would not map
find_flank_matches <- function(tool_df, tested_df, tool_name, max_left_flank = 50, max_right_flank = 50) {
  tool_prepared <- tool_df %>%
    transmute(
      tool = tool_name,
      tool_chr = chr,
      tool_pos = as.integer(pos),
      tool_ref = toupper(as.character(ref)),
      tool_alt = toupper(as.character(alt)),
      tool_key = make_key(chr, pos, ref, alt)
    )
  
  tested_prepared <- tested_df %>%
    transmute(
      tested_chr = chr,
      tested_pos = as.integer(pos),
      tested_ref = toupper(as.character(ref)),
      tested_alt = toupper(as.character(alt)),
      tested_key = make_key(chr, pos, ref, alt)
    )
  
  tool_prepared %>%
    # join by chromosome only, so each tool variant is compared to tested variants on that chromosome
    inner_join(tested_prepared, by = c("tool_chr" = "tested_chr")) %>%
    # compute how many bases the tested variant starts before the tool variant
    mutate(left_flank_len = tool_pos - tested_pos) %>%
    
    # keep only possible matches
    filter(
      # the tested variant must start at or before the tool variant
      left_flank_len >= 0,
      left_flank_len <= max_left_flank,
      # tested ref length must be left padding plus the tool ref
      nchar(tested_ref) >= left_flank_len + nchar(tool_ref),
      # same for alt 
      nchar(tested_alt) >= left_flank_len + nchar(tool_alt)
    ) %>%
    
    # split tested ref/alt into left part and remaining sequence after the left part
    mutate(
      tested_ref_left = substr(tested_ref, 1, left_flank_len),
      tested_alt_left = substr(tested_alt, 1, left_flank_len),
      tested_ref_after_left = substr(tested_ref, left_flank_len + 1, nchar(tested_ref)),
      tested_alt_after_left = substr(tested_alt, left_flank_len + 1, nchar(tested_alt))
    ) %>%
    
    # check that the left one is identical in ref and alt, and that the remaining sequence starts with the tool allele
    filter(
      tested_ref_left == tested_alt_left,
      startsWith(tested_ref_after_left, tool_ref),
      startsWith(tested_alt_after_left, tool_alt)
    ) %>%
    
    # extract the right one after the tool ref/alt
    mutate(
      tested_ref_right = substr(tested_ref_after_left, nchar(tool_ref) + 1, nchar(tested_ref_after_left)),
      tested_alt_right = substr(tested_alt_after_left, nchar(tool_alt) + 1, nchar(tested_alt_after_left)),
      right_flank_len = nchar(tested_ref_right)
    ) %>%
    
    # check that it is identical in ref and alt
    filter(
      tested_ref_right == tested_alt_right,
      right_flank_len <= max_right_flank
    )
}


# Load tested variants
variants <- read.delim(input_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

colnames(variants) <- c("row_id", "cty", "x", "gene_symbol", "ensembl_gene_id", "model_name", "model_id", "protein_mutation", 
                        "rna_mutation", "cdna_mutation", "chromosome", "position", "reference", "alternative", "positiveCls")
variants <- variants[-1, ]

variants <- variants %>%
  mutate(
    chr = str_remove(as.character(chromosome), "^chr"),
    pos = as.integer(position),
    ref = toupper(as.character(reference)),
    alt = toupper(as.character(alternative)),
    gene_symbol = str_trim(str_to_upper(as.character(gene_symbol))),
    gene_symbol_hgnc = convert_gene(gene_symbol),
    tested_key = make_key(chr, pos, ref, alt)
  )

# unique tested variants-gene 
tested_unique <- variants %>%
  distinct(chr, pos, ref, alt, tested_key, gene_symbol, gene_symbol_hgnc)

# unique tested variants
tested_variant_unique <- tested_unique %>%
  distinct(chr, pos, ref, alt, tested_key)

# create ANNOVAR-style tested keys
tested_keys <- tested_unique %>%
  mutate(
    annovar_key = case_when(
      # Insertion ex: ref C, alt CT
      # ANNOVAR-style: ref -, alt T at same position
      nchar(alt) > nchar(ref) & startsWith(alt, ref) ~
        make_key(chr, pos, "-", substr(alt, nchar(ref) + 1, nchar(alt))),
      
      # Deletion ex: ref TG, alt T
      # ANNOVAR-style: ref G, alt - at pos + 1
      nchar(ref) > nchar(alt) & startsWith(ref, alt) ~
        make_key(chr, pos + nchar(alt), substr(ref, nchar(alt) + 1, nchar(ref)), "-"),
      
      # for all other variants, no ANNOVAR-style key is created
      TRUE ~ NA_character_
    )
  )


# load tool outputs - CancerVar
cv <- read.delim(cancervar_file, stringsAsFactors = FALSE, check.names = FALSE)

# prepare CancerVar scores
cv_scores <- cv %>%
  transmute(
    chr = str_remove(as.character(`#Chr`), "^chr"),
    pos = as.integer(Start),
    ref = toupper(as.character(Ref)),
    alt = toupper(as.character(Alt)),
    CancerVar_gene = str_trim(str_to_upper(as.character(Ref.Gene))),
    CancerVar_gene_hgnc = convert_gene(Ref.Gene),
    CancerVar_Tier = str_extract(`CancerVar: CancerVar and Evidence`, "Tier_[IV]+"),
    tool_key = make_key(chr, pos, ref, alt)
  ) %>%
  mutate(
    CancerVar_Tier = recode(
      CancerVar_Tier,
      "Tier_I" = "Tier I",
      "Tier_II" = "Tier II",
      "Tier_III" = "Tier III",
      "Tier_IV" = "Tier IV"
    )
  ) %>%
  filter(!is.na(CancerVar_Tier))

# Load CADD
cadd1 <- read_delim(cadd_file_1, delim = "\t", skip = 1, show_col_types = FALSE)
cadd2 <- read_delim(cadd_file_2, delim = "\t", skip = 1, show_col_types = FALSE)

# Prepare CADD scores
cadd_scores <- bind_rows(
  cadd1 %>% mutate(`#Chrom` = as.character(`#Chrom`)),
  cadd2 %>% mutate(`#Chrom` = as.character(`#Chrom`))
) %>%
  transmute(
    chr = str_remove(as.character(`#Chrom`), "^chr"),
    pos = as.integer(Pos),
    ref = toupper(as.character(Ref)),
    alt = toupper(as.character(Alt)),
    CADD_v1.7_PHRED = as.numeric(PHRED),
    tool_key = make_key(chr, pos, ref, alt)
  ) %>%
  filter(!is.na(CADD_v1.7_PHRED))

# load REVEL results
revel_scores <- read.delim(revel_file, stringsAsFactors = FALSE, check.names = FALSE) %>%
  transmute(
    chr = str_remove(as.character(Chr), "^chr"),
    pos = as.integer(Start),
    ref = toupper(as.character(Ref)),
    alt = toupper(as.character(Alt)),
    REVEL = as.numeric(na_if(as.character(REVEL), ".")),
    tool_key = make_key(chr, pos, ref, alt)
  ) %>%
  filter(!is.na(REVEL))


# CancerVar mapping

cv_direct_map <- cv_scores %>%
  # matches CancerVar variants directly to tested variants by exact coordinate and alleles
  inner_join(tested_unique, by = c("chr", "pos", "ref", "alt")) %>%
  # keeps only rows where CancerVar’s gene matches the original tested gene after HGNC alias conversion
  filter(gene_matches_hgnc(CancerVar_gene, gene_symbol)) %>%
  transmute(tool_key, tested_key, gene_symbol, CancerVar_Tier)

# keeps CancerVar records whose variant key did not map directly
cv_unmapped_after_direct <- cv_scores %>%
  anti_join(cv_direct_map %>% distinct(tool_key), by = "tool_key")

# matches remaining CancerVar variants against ANNOVAR-style keys created from tested variants
cv_annovar_map <- cv_unmapped_after_direct %>%
  inner_join(
    tested_keys %>% filter(!is.na(annovar_key)),
    by = c("tool_key" = "annovar_key")
  ) %>%
  filter(gene_matches_hgnc(CancerVar_gene, gene_symbol)) %>%
  transmute(tool_key, tested_key, gene_symbol, CancerVar_Tier)

# keeps CancerVar records still unmapped after direct and ANNOVAR-style matching
cv_unmapped_after_annovar <- cv_unmapped_after_direct %>%
  anti_join(cv_annovar_map %>% distinct(tool_key), by = "tool_key")

# flank-based matching 
cv_flank_map <- find_flank_matches(
  # find cases where the tested allele contains extra flanking sequence
  cv_unmapped_after_annovar %>% select(chr, pos, ref, alt),
  tested_unique, "CancerVar") %>%
  # adds CancerVar gene and tier back to the flank matches
  left_join(
    cv_scores %>% select(tool_key, CancerVar_gene, CancerVar_Tier),
    by = "tool_key") %>%
  # adds original tested gene
  left_join(
    tested_unique %>% select(tested_key, gene_symbol),
    by = "tested_key") %>%
  # keeps only same gene matches 
  filter(gene_matches_hgnc(CancerVar_gene, gene_symbol)) %>%
  transmute(tool_key, tested_key, gene_symbol, CancerVar_Tier)

# CancerVar records not mapped after flank matching
cv_unmapped_after_flank <- cv_unmapped_after_annovar %>%
  anti_join(cv_flank_map %>% distinct(tool_key), by = "tool_key")

# small manual mapping table for five known difficult deletion records
cv_manual_map_table <- tibble(
  tool_chr = c("14", "17", "4", "5", "X"),
  tool_pos = c(91199826L, 43492696L, 663776L, 56875287L, 87622282L),
  tool_ref = c("G", "G", "AACATCTACCAGAACCTGAACCGGCGGCAGCACGAGCACGT", "TACAAAGT", "G"),
  tool_alt = c("-", "-", "-", "-", "-"),
  tested_chr = c("14", "17", "4", "5", "X"),
  tested_pos = c(91199823L, 43492693L, 663774L, 56875286L, 87622280L),
  tested_ref = c("GAAGA", "GAAGA", "TGAACATCTACCAGAACCTGAACCGGCGGCAGCACGAGCACGTG", "CTACAAAGTGT", "CTGT"),
  tested_alt = c("GAAA", "GAAA", "TGG", "CGT", "CTT")
) %>%
  mutate(
    tool_key = make_key(tool_chr, tool_pos, tool_ref, tool_alt),
    tested_key = make_key(tested_chr, tested_pos, tested_ref, tested_alt)
  )

# apply manual CancerVar map
cv_manual_map <- cv_manual_map_table %>%
  inner_join(
    cv_scores %>% select(tool_key, CancerVar_gene, CancerVar_Tier),
    by = "tool_key") %>%
  inner_join(
    tested_unique %>% select(tested_key, gene_symbol),
    by = "tested_key") %>%
  # keeps only gene-consistent matches
  filter(gene_matches_hgnc(CancerVar_gene, gene_symbol)) %>%
  transmute(tool_key, tested_key, gene_symbol, CancerVar_Tier)

# combine all CancerVar mapping strategies
cv_final_map <- bind_rows(cv_direct_map, cv_annovar_map, cv_flank_map, cv_manual_map) %>%
  distinct(tested_key, gene_symbol, CancerVar_Tier) %>%
  distinct(tested_key, gene_symbol, .keep_all = TRUE)


# CADD mapping
# direct mapping
cadd_direct_map <- cadd_scores %>%
  inner_join(tested_variant_unique, by = c("chr", "pos", "ref", "alt")) %>%
  select(tool_key, tested_key, CADD_v1.7_PHRED)

# CADD records not directly mapped
cadd_unmapped_after_direct <- cadd_scores %>%
  anti_join(cadd_direct_map %>% distinct(tool_key), by = "tool_key")

# ANNOVAR-style CADD mapping
cadd_annovar_map <- cadd_unmapped_after_direct %>%
  inner_join(
    tested_keys %>% filter(!is.na(annovar_key)) %>% distinct(annovar_key, tested_key),
    by = c("tool_key" = "annovar_key")
  ) %>%
  select(tool_key, tested_key, CADD_v1.7_PHRED)

# CADD records not mapped after ANNOVAR-style matching
cadd_unmapped_after_annovar <- cadd_unmapped_after_direct %>%
  anti_join(cadd_annovar_map %>% distinct(tool_key), by = "tool_key")

# flank-based CADD mapping
cadd_flank_map <- find_flank_matches(
  cadd_unmapped_after_annovar %>% select(chr, pos, ref, alt),
  tested_variant_unique,
  "CADD") %>%
  left_join(
    cadd_scores %>% select(tool_key, CADD_v1.7_PHRED),
    by = "tool_key") %>%
  select(tool_key, tested_key, CADD_v1.7_PHRED)

# combine all CADD mappings
cadd_final_map <- bind_rows(cadd_direct_map, cadd_annovar_map, cadd_flank_map) %>%
  distinct(tested_key, .keep_all = TRUE) %>%
  select(tested_key, CADD_v1.7_PHRED)

# remaining unmapped CADD
cadd_unmapped_after_flank <- cadd_unmapped_after_annovar %>%
  anti_join(cadd_flank_map %>% distinct(tool_key), by = "tool_key")


# REVEL mapping
# REVEL is mapped only by direct coordinate/allele matching, because the other strategies are not needed 
revel_final_map <- revel_scores %>%
  inner_join(tested_variant_unique, by = c("chr", "pos", "ref", "alt")) %>%
  distinct(tested_key, .keep_all = TRUE) %>%
  select(tested_key, REVEL)


# Final join and diagnostics
variants_with_scores <- variants %>%
  left_join(cv_final_map, by = c("tested_key", "gene_symbol")) %>%
  left_join(cadd_final_map, by = "tested_key") %>%
  left_join(revel_final_map, by = "tested_key")

message("Starting rows: ", nrow(variants))
message("Final rows: ", nrow(variants_with_scores))
message("Rows with CancerVar: ", sum(!is.na(variants_with_scores$CancerVar_Tier)))
message("Rows with CADD: ", sum(!is.na(variants_with_scores$CADD_v1.7_PHRED)))
message("Rows with REVEL: ", sum(!is.na(variants_with_scores$REVEL)))

# best for CADD and REVEL that are not gene aware
unique_variant_score_counts <- variants_with_scores %>%
  distinct(tested_key, .keep_all = TRUE) %>%
  summarise(
    unique_variant_total = n(),
    unique_variant_with_CancerVar = sum(!is.na(CancerVar_Tier)),
    unique_variant_with_CADD = sum(!is.na(CADD_v1.7_PHRED)),
    unique_variant_with_REVEL = sum(!is.na(REVEL))
  )

print(unique_variant_score_counts)

# best for CancerVar that is gene aware
unique_variant_gene_score_counts <- variants_with_scores %>%
  mutate(
    tested_gene_key = paste(tested_key, gene_symbol, sep = ":")
  ) %>%
  summarise(
    unique_variant_gene_total = n_distinct(tested_gene_key),
    unique_variant_gene_with_CancerVar = n_distinct(tested_gene_key[!is.na(CancerVar_Tier)]),
    unique_variant_gene_with_CADD = n_distinct(tested_gene_key[!is.na(CADD_v1.7_PHRED)]),
    unique_variant_gene_with_REVEL = n_distinct(tested_gene_key[!is.na(REVEL)])
  )

print(unique_variant_gene_score_counts)

# DAMs per tool: CancerVar 2281, CADD 2279, REVEL 2060

# 219 variants (considering duplicates across tissues) remain unmapped from CancerVar because of incompatible gene 
# assigned during annovar annotation

variants_with_scores <- variants_with_scores %>%
  select(-chr, -pos, -ref, -alt, -tested_key, -gene_symbol_hgnc)

write_tsv(variants_with_scores, output_file)



