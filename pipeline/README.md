# De dónde sale la matriz de cuentas

Los scripts con los que se procesaron las lecturas del estudio (GEO [GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011)) hasta obtener la matriz de `data/`. Son los que se enseñan en las clases 05 y 06.

**No hacen falta para la práctica**: la matriz ya está incluida. Están aquí para que veas el camino completo y puedas repetirlo si tienes acceso a un clúster.

## Los pasos

Se ejecutan desde esta carpeta, en orden:

| Paso | Comando | Resultado |
|------|---------|-----------|
| 1 | `bash scripts/01_samplesheet.sh` | Pregunta a ENA por las lecturas del estudio y escribe las tablas de `data/` |
| 2 | `sbatch scripts/02_download.sbatch` | Descarga los 24 ficheros FASTQ (17 GB) y comprueba su MD5 |
| 3 | `sbatch scripts/03_rnaseq.sbatch` | nf-core/rnaseq 3.28.0: de los FASTQ a las matrices de cuentas (`out/rnaseq/`) |
| 4 | `sbatch scripts/04_differentialabundance.sbatch` | nf-core/differentialabundance 2.0.0: expresión diferencial e informe (`out/differentialabundance/`) |
| 5 | `sbatch scripts/05_gsea.sbatch` | GSEA sobre la comparación Treg frente a CD4 naive (`out/gsea/`) |
| 6 | `bash scripts/06_david_lists.sh` | Las dos listas de genes para DAVID (`data/david/`) |

Las listas del paso 6 ya están incluidas en [`data/david/`](data/david/): los 705 genes diferenciales de Treg frente a CD4 naive y, como fondo, los 15 737 genes contrastados. En [DAVID](https://davidbioinformatics.nih.gov) se suben con el identificador `OFFICIAL_GENE_SYMBOL` y la especie *Homo sapiens*.

La matriz de la práctica es `out/rnaseq/star_salmon/salmon.merged.gene_counts_length_scaled.tsv`, y `data/metadata.csv` es la tabla de muestras que escribe el paso 1.

## Qué necesitas

- Un clúster con **SLURM**, **Nextflow** y **Singularity** (o Apptainer).
- El genoma humano GRCh38 y la anotación GENCODE v50.
- Unos 100 GB para los resultados y 350 GB para los ficheros intermedios.
- Para el paso 5, un entorno de conda con GSEA: `mamba create -n gsea -c conda-forge -c bioconda gsea=4.3.2`.

Con 36 CPUs, el paso 3 tardó 8 horas y el paso 4, cuatro minutos.

## Antes de empezar

Los valores propios de cada clúster (rutas de la referencia, carpeta de trabajo, configuración de Nextflow) van en un solo fichero:

```bash
cp site.env.example site.env
```

Ábrelo y cambia las cuatro rutas. Si tu clúster exige indicar una cola, añádela al enviar cada trabajo: `sbatch --partition=<cola> scripts/03_rnaseq.sbatch`.
