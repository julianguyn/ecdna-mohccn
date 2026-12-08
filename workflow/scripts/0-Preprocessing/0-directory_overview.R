# checking for all AA files + missing files on rawdata folder

setwd("/cluster/projects/bhklab/projects/ecDNA_MOHCCN/data/rawdata/AA")

head_folder <- "PM2C_Batch_1/Amplicon_Architect/"

samples <- list.files()

for (sample in samples) {
    files <- c(
        ### already have
        list.files(sample, pattern = "*_amplicon_classification_profiles.tsv", recursive = TRUE, full.names = TRUE),
        list.files(sample, pattern = "*_ecDNA_context_calls.tsv", recursive = TRUE, full.names = TRUE),
        list.files(sample, pattern = "*_ecDNA_counts.tsv", recursive = TRUE, full.names = TRUE),
        list.files(sample, pattern = "*_feature_basic_properties.tsv", recursive = TRUE, full.names = TRUE),
        list.files(sample, pattern = "*_feature_entropy.tsv", recursive = TRUE, full.names = TRUE),
        list.files(sample, pattern = "*_gene_list.tsv", recursive = TRUE, full.names = TRUE),
        list.files(sample, pattern = "*_result_table.tsv", recursive = TRUE, full.names = TRUE),

        ### need to get
        # summary.txt
        list.files(paste0(sample, "/", sample, "_AA_results"), pattern = "*_summary.txt", recursive = TRUE, full.names = TRUE),
        # cycles
        list.files(sample, pattern = "*_cycles.txt", recursive = TRUE, full.names = TRUE),
        # graphs
        list.files(sample, pattern = "*_graph.txt", recursive = TRUE, full.names = TRUE),
        # BED files
        list.files(paste0(sample, "/", sample, "_cnvkit_output"), pattern = "*CNV_CALLS.bed", full.names = TRUE),
        list.files(sample, pattern = "*AA_CNV_SEEDS.bed", recursive = TRUE, full.names = TRUE)
    )
}