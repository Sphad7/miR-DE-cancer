# flujo de trabajo de análisis para micro RNAs diferencialmente expresados

Este repositorio contiene un flujo de trabajo desarrollado en **RStudio** para el análisis de expresión diferencial de microRNAs (miRNAs) en proyectos de cáncer del TCGA (COAD, LUAD, BRCA). El proceso analítico sigue una secuencia estructurada que garantiza resultados robustos y reproducibles.

## Flujo de trabajo

### Preprocesamiento inicial:
El script merge_data.R genera tablas de conteos de miRNAs para cada tipo de cáncer. La estructura sigue el formato estándar de análisis de expresión:

- Columnas: casos/muestras (pacientes o condiciones experimentales).
- Filas: miRNAs individuales.
- Valores: conteos de expresión crudos para cada miRNA en cada caso.
- Estas tablas se exportan en formato CSV.

### Análisis principal
El script main.Rmd realiza las siguientes operaciones:

- Carga los datos CSV previamente generados.
- Balancea las cantidades de casos entre grupos.
- Normaliza los conteos de expresión.
- Filtra los datos clínicos eliminando valores NA.
- Realiza análisis de expresión diferencial entre cada tipo de cáncer y el universo de muestras.
- Identifica miRNAs característicos de cada tipo de cáncer.
- Obtiene los genes diana de los miRNAs diferencialmente expresados.

## Características principales

- **Preprocesamiento de datos**: Combinación de conteos crudos en tablas estandarizadas y exportación en formatos universales (CSV).
- **Análisis de expresión diferencial**: Implementación con el paquete **edgeR** para análisis estadístico robusto, identificación de miRNAs característicos para cada tipo de cáncer y generación de tablas de resultados organizadas.
- **Anotación e integración de datos**: Construcción de tablas de genes relacionados mediante la API **multiMiR**, anotación completa de genes diana asociados a los miRNAs diferencialmente expresados, filtrado de genes usando bases de datos especializadas (**intOGen**) y generación de tablas definitivas para análisis posteriores.


## Estructura del repositorio

```
.
├── data/                                                         # Datos generales de archivos de entrada
│   ├── clinical_data.csv                                         # Datos totales (COAD, LUAD, & BRCA)
│   ├── clinical_data_brca.csv
│   ├── clinical_data_coad.csv
│   ├── clinical_data_luad.csv
│   ├── count_data_brca.csv
│   ├── count_data_coad.csv
│   ├── count_data_luad.csv
│   └── counts_data.csv                                           # Datos totales (COAD, LUAD, & BRCA)
├── intogen/                                                      # Datos de genes conductores en cada tipo de cáncer
│   ├── IntOGen-DriverGenes_BRCA.tsv
│   ├── IntOGen-DriverGenes_COAD.tsv
│   ├── IntOGen-DriverGenes_LUAD.tsv
├── CMC/                                                          # Datos de miRNAs clasificados en Cancer Mirna Census
│   ├── list_of_CMC_miRNA_genes_with_characteristics.xlsx
├── dbDEMC/                                                       # Datos de miRNAs clasificados en Database of Differentially Expressed miRNAs in Human Cancers
│   ├── IntOGen-DriverGenes_BRCA.tsv
├── miRCancer/                                                    # Datos de miRNAs clasificados en microRNA Cancer Association Database
│   ├── miRCancerJune2020.txt
├── targetscan/                                                   # Datos de miRNAs y sus genes target en targetscan
│   ├── Predicted_Targets_Context_Scores.default_predictions.txt
├── results/                                                      # Imagenes png resultados
├── tables/                                                       # Tablas DE mirnas resultantes
├── merge_data.r                                                  # Script para mezclar datos raw (Proyectos de la base de datos TCGA "COAD", "LUAD" y "BRCA")
└── main.Rmd                                                      # Script principal
```

## Requerimientos

- **R** >= 3.6.0
- **readxl** >= 1.4.5
- **limma** >= 3.21
- **edgeR** >= 3.22
- **ggplot2** >= 3.5.1
- **MASS** >= 7.3-61
- **dplyr** >= 1.1.4
- **stringr** >= 1.5.1
- **tidyr** >= 1.3.1
- **ComplexHeatmap** >= 2.22.0
- **circlize** >= 0.4.16
- **factoextra** >= 1.0.7
- **ggVennDiagram** >= 1.5.4
- **multiMiR** >= 3.21
- **multiMiR** >= 3.21
- **multiMiR** >= 3.21
- **multiMiR** >= 3.21
- Archivo TXT de los conteos miRNA y datos clinicos de los casos
