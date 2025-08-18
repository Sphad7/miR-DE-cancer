library(limma)
library(edgeR)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(MASS)
library(factoextra)
library(multiMiR)

# 464 casos
path <- "/data/tcga_gdc/omics/tcga_coad/mirna_expression"
files_path <- "/data/tcga_gdc/api/tcga_coad/files.csv"
links_path <- "/data/tcga_gdc/api/tcga_coad/links.csv"
clinical_path <- "/data/tcga_gdc/clinical/tcga_coad/clinical.tsv"

# Optencion de los nombres de los archivos
file_list <- list.files(path, full.names = TRUE)
file_names <- list.files(path, full.names = FALSE)
file_names_short <- sub("\\.mirbase21\\.mirnas\\.quantification\\.txt$", "", file_names)

# Combinar los conteos de miRNAs en una sola tabla
all_data <- lapply(file_list, function(file) {
  df <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (!is.null(df$miRNA_ID)) {
    df_grouped <- df %>% group_by(miRNA_ID) %>% summarise(read_count = sum(read_count, na.rm = TRUE))
    return(df_grouped)
  }
  return(data.frame(miRNA_ID = character(), read_count = numeric()))
})

# Tabla final con todos los casos y sus conteos correspondientes de miRNAs
all_data <- Filter(function(df) nrow(df) > 0, all_data)

# Construccion de la matriz de conteo
miRNA_ids <- unique(do.call(rbind, all_data)$miRNA_ID)
count_data <- do.call(cbind, lapply(all_data, function(df) {
  counts <- df$read_count[match(miRNA_ids, df$miRNA_ID)]
  counts[is.na(counts)] <- 0
  return(counts)
}))
# Adicion de los nombres para las filas y las columnas (Filas miRNAs y Columnas casos)
rownames(count_data) <- miRNA_ids
colnames(count_data) <- file_names_short
# Eliminar las filas que contengan cualquier valor NA en la matriz count_data
count_data_coad <- count_data[complete.cases(count_data), ]


# Obtencion de las distintas tablas de datos para realizar el linkeo de información
files_data <- read.table(files_path, header = TRUE, 
                            sep = ",", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

links_data <- read.table(links_path, header = TRUE, 
                            sep = ",", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

clinical_data <- read.table(clinical_path, header = TRUE, 
                            sep = "\t", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

# Linkear file_name con case_submitter_id para obtener Stage de cada caso
data_submitter_id <- files_data$data.submitter_id[match(file_names, files_data$data.file_name)]
data_case_id <- links_data$case_id[match(data_submitter_id, links_data$submitter_file_id)]
clinical_match_ajcc_stage <- clinical_data$ajcc_pathologic_stage[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_ajcc_system_edition <- clinical_data$ajcc_staging_system_edition[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_gender <- clinical_data$gender[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_race <- clinical_data$race[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_project_id <- clinical_data$project_id[match(data_case_id, clinical_data$case_submitter_id)]

clinical_match_coad <- data.frame(
  file_name = file_names_short,
  ajcc_stage = clinical_match_ajcc_stage,
  gender = clinical_match_gender,
  race = clinical_match_race,
  project_id = clinical_match_project_id,
  ajcc_system_edition = clinical_match_ajcc_system_edition,
  data_submitter_id = data_submitter_id,
  data_case_id = data_case_id
)

# 566 casos
path <- "/data/tcga_gdc/omics/tcga_luad/mirna_expression"
files_path <- "/data/tcga_gdc/api/tcga_luad/files.csv"
links_path <- "/data/tcga_gdc/api/tcga_luad/links.csv"
clinical_path <- "/data/tcga_gdc/clinical/tcga_luad/clinical.tsv"

# Optencion de los nombres de los archivos
file_list <- list.files(path, full.names = TRUE)
file_names <- list.files(path, full.names = FALSE)
file_names_short <- sub("\\.mirbase21\\.mirnas\\.quantification\\.txt$", "", file_names)

# Combinar los conteos de miRNAs en una sola tabla
all_data <- lapply(file_list, function(file) {
  df <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (!is.null(df$miRNA_ID)) {
    df_grouped <- df %>%
      group_by(miRNA_ID) %>%
      summarise(read_count = sum(read_count, na.rm = TRUE))
    return(df_grouped)
  }
  return(data.frame(miRNA_ID = character(), read_count = numeric()))
})

# Tabla final con todos los casos y sus conteos correspondientes de miRNAs
all_data <- Filter(function(df) nrow(df) > 0, all_data)

# Construccion de la matriz de conteo
miRNA_ids <- unique(do.call(rbind, all_data)$miRNA_ID)
count_data <- do.call(cbind, lapply(all_data, function(df) {
  counts <- df$read_count[match(miRNA_ids, df$miRNA_ID)]
  counts[is.na(counts)] <- 0
  return(counts)
}))
# Adicion de los nombres para las filas y las columnas (Filas miRNAs y Columnas casos)
rownames(count_data) <- miRNA_ids
colnames(count_data) <- file_names_short
# Eliminar las filas que contengan cualquier valor NA en la matriz count_data
count_data_luad <- count_data[complete.cases(count_data), ]

# Obtencion de las distintas tablas de datos para realizar el linkeo de información
clinical_data <- read.table(clinical_path, header = TRUE, 
                            sep = "\t", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

files_data <- read.table(files_path, header = TRUE, 
                            sep = ",", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

links_data <- read.table(links_path, header = TRUE, 
                            sep = ",", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

# Linkear file_name con case_submitter_id para obtener Stage de cada caso
data_submitter_id <- files_data$data.submitter_id[match(file_names, files_data$data.file_name)]
data_case_id <- links_data$case_id[match(data_submitter_id, links_data$submitter_file_id)]
clinical_match_ajcc_stage <- clinical_data$ajcc_pathologic_stage[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_ajcc_system_edition <- clinical_data$ajcc_staging_system_edition[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_gender <- clinical_data$gender[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_race <- clinical_data$race[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_project_id <- clinical_data$project_id[match(data_case_id, clinical_data$case_submitter_id)]

clinical_match_luad <- data.frame(
  file_name = file_names_short,
  ajcc_stage = clinical_match_ajcc_stage,
  gender = clinical_match_gender,
  race = clinical_match_race,
  project_id = clinical_match_project_id,
  ajcc_system_edition = clinical_match_ajcc_system_edition,
  data_submitter_id = data_submitter_id,
  data_case_id = data_case_id
)

# 1202 casos
path <- "/data/tcga_gdc/omics/tcga_brca/mirna_expression"
files_path <- "/data/tcga_gdc/api/tcga_brca/files.csv"
links_path <- "/data/tcga_gdc/api/tcga_brca/links.csv"
clinical_path <- "/data/tcga_gdc/clinical/tcga_brca/clinical.tsv"

# Optencion de los nombres de los archivos
file_list <- list.files(path, full.names = TRUE)
file_names <- list.files(path, full.names = FALSE)
file_names_short <- sub("\\.mirbase21\\.mirnas\\.quantification\\.txt$", "", file_names)

# Combinar los conteos de miRNAs en una sola tabla
all_data <- lapply(file_list, function(file) {
  df <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (!is.null(df$miRNA_ID)) {
    df_grouped <- df %>% group_by(miRNA_ID) %>% summarise(read_count = sum(read_count, na.rm = TRUE))
    return(df_grouped)
  }
  return(data.frame(miRNA_ID = character(), read_count = numeric()))
})

# Tabla final con todos los casos y sus conteos correspondientes de miRNAs
all_data <- Filter(function(df) nrow(df) > 0, all_data)

# Construccion de la matriz de conteo
miRNA_ids <- unique(do.call(rbind, all_data)$miRNA_ID)
count_data <- do.call(cbind, lapply(all_data, function(df) {
  counts <- df$read_count[match(miRNA_ids, df$miRNA_ID)]
  counts[is.na(counts)] <- 0
  return(counts)
}))
# Adicion de los nombres para las filas y las columnas (Filas miRNAs y Columnas casos)
rownames(count_data) <- miRNA_ids
colnames(count_data) <- file_names_short
# Eliminar las filas que contengan cualquier valor NA en la matriz count_data
count_data_brca <- count_data[complete.cases(count_data), ]


# Obtencion de las distintas tablas de datos para realizar el linkeo de información
files_data <- read.table(files_path, header = TRUE, 
                            sep = ",", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

links_data <- read.table(links_path, header = TRUE, 
                            sep = ",", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

clinical_data <- read.table(clinical_path, header = TRUE, 
                            sep = "\t", 
                            fill = TRUE, 
                            check.names = FALSE, 
                            na.strings = "--", 
                            quote = "")

# Linkear file_name con case_submitter_id para obtener Stage de cada caso
data_submitter_id <- files_data$data.submitter_id[match(file_names, files_data$data.file_name)]
data_case_id <- links_data$case_id[match(data_submitter_id, links_data$submitter_file_id)]
clinical_match_ajcc_stage <- clinical_data$ajcc_pathologic_stage[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_ajcc_system_edition <- clinical_data$ajcc_staging_system_edition[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_gender <- clinical_data$gender[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_race <- clinical_data$race[match(data_case_id, clinical_data$case_submitter_id)]
clinical_match_project_id <- clinical_data$project_id[match(data_case_id, clinical_data$case_submitter_id)]

clinical_match_brca <- data.frame(
  file_name = file_names_short,
  ajcc_stage = clinical_match_ajcc_stage,
  gender = clinical_match_gender,
  race = clinical_match_race,
  project_id = clinical_match_project_id,
  ajcc_system_edition = clinical_match_ajcc_system_edition,
  data_submitter_id = data_submitter_id,
  data_case_id = data_case_id
)

###############################################################################################

clinical_match_coad$ajcc_stage <- gsub("^Stage I([A-C])?$",   "Stage_I",   clinical_match_ajcc_stage)
clinical_match_coad$ajcc_stage <- gsub("^Stage II([A-C])?$",  "Stage_II",  clinical_match_ajcc_stage)
clinical_match_coad$ajcc_stage <- gsub("^Stage III([A-C])?$", "Stage_III", clinical_match_ajcc_stage)
clinical_match_coad$ajcc_stage <- gsub("^Stage IV([A-C])?$",  "Stage_IV",  clinical_match_ajcc_stage)

clinical_match_luad$ajcc_stage <- gsub("^Stage I([A-C])?$",   "Stage_I",   clinical_match_ajcc_stage)
clinical_match_luad$ajcc_stage <- gsub("^Stage II([A-C])?$",  "Stage_II",  clinical_match_ajcc_stage)
clinical_match_luad$ajcc_stage <- gsub("^Stage III([A-C])?$", "Stage_III", clinical_match_ajcc_stage)
clinical_match_luad$ajcc_stage <- gsub("^Stage IV([A-C])?$",  "Stage_IV",  clinical_match_ajcc_stage)

clinical_match_brca$ajcc_stage <- gsub("^Stage I([A-C])?$",   "Stage_I",   clinical_match_ajcc_stage)
clinical_match_brca$ajcc_stage <- gsub("^Stage II([A-C])?$",  "Stage_II",  clinical_match_ajcc_stage)
clinical_match_brca$ajcc_stage <- gsub("^Stage III([A-C])?$", "Stage_III", clinical_match_ajcc_stage)
clinical_match_brca$ajcc_stage <- gsub("^Stage IV([A-C])?$",  "Stage_IV",  clinical_match_ajcc_stage)

clinical_match <- clinical_match[clinical_match$ajcc_stage != "'--", ]
clinical_match <- clinical_match[clinical_match$ajcc_stage != "Stage X", ]
clinical_match <- clinical_match[clinical_match$ajcc_system_edition != "'--", ]
clinical_match <- clinical_match[clinical_match$ajcc_system_edition != "5th", ]

###############################################################################################

count_data <- cbind(count_data_coad, count_data_luad, count_data_brca)
clinical_match <- rbind(clinical_match_coad, clinical_match_luad, clinical_match_brca)

###############################################################################################

write.csv(clinical_match, paste0("data/clinical_data.csv"), col.names = TRUE, row.names = FALSE)
write.csv(clinical_match_coad, paste0("data/clinical_data_coad.csv"), col.names = TRUE, row.names = FALSE)
write.csv(clinical_match_luad, paste0("data/clinical_data_luad.csv"), col.names = TRUE, row.names = FALSE)
write.csv(clinical_match_brca, paste0("data/clinical_data_brca.csv"), col.names = TRUE, row.names = FALSE)

write.csv(count_data, paste0("data/counts_data.csv"), col.names = TRUE, row.names = TRUE)
write.csv(count_data_coad, paste0("data/count_data_coad.csv"), col.names = TRUE, row.names = TRUE)
write.csv(count_data_luad, paste0("data/count_data_luad.csv"), col.names = TRUE, row.names = TRUE)
write.csv(count_data_brca, paste0("data/count_data_brca.csv"), col.names = TRUE, row.names = TRUE)
