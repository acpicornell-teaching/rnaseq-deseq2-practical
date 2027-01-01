# Práctica RNA-seq: Expresión Diferencial con DESeq2

Análisis de expresión diferencial, clustering y enriquecimiento funcional de tres tipos de linfocitos T humanos (Treg, CD4 naive y CD8 naive) con datos públicos.

## Empieza aquí

Sigue los documentos en este orden, de arriba abajo:

| Paso | Qué haces | Documento |
|------|-----------|-----------|
| 1 | **Instalar** el software y descargar la práctica (una sola vez) | [01_INSTALACION.md](01_INSTALACION.md) |
| 2 | **Hacer la práctica** y contestar a sus ejercicios | [02_GUIA_PRACTICA.md](02_GUIA_PRACTICA.md) |
| 3 | **Entregar** tus respuestas al profesor | |
| 4 | **Abrir las soluciones** con la clave que recibirás tras la entrega | [03_DESCIFRAR_SOLUCIONES.md](03_DESCIFRAR_SOLUCIONES.md) |
| 5 | **Comparar** tus respuestas con las soluciones | `04_SOLUCIONES.md` |

`04_SOLUCIONES.md` está cifrado: hasta el paso 4 se ve como un fichero ilegible. Es lo esperado.

¿El entorno del paso 1 no se instala en tu ordenador? La guía de instalación tiene un
[plan B con Docker](01_INSTALACION.md#plan-b-usar-docker).

## Requisitos

- **Linux**, **macOS** (Apple Silicon) o **Windows** (via WSL2)
- 8 GB de RAM (el análisis usa unos 3 GB)
- 5 GB de espacio en disco
- Conexión a internet

## Los datos

| | |
|---|---|
| **Estudio** | Monaco *et al.*, *Cell Reports* 2019 ([doi:10.1016/j.celrep.2019.01.041](https://doi.org/10.1016/j.celrep.2019.01.041)), GEO [GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011) |
| **Muestras** | 12: Treg, CD4 naive y CD8 naive de la sangre de 4 donantes sanos |
| **Procesado** | nf-core/rnaseq 3.28.0 (STAR + Salmon, GENCODE v50); los scripts están en [pipeline/](pipeline/) |
| **Punto de partida** | La matriz de cuentas por gen (`data/`), ya incluida: no hay que descargar ni alinear nada |

## Qué hace el análisis

Un solo script, que la guía explica paso a paso y que tarda unos 5 minutos:

```bash
mamba activate deseq2
Rscript scripts/deseq2_analysis.R
```

| Paso | Resultado en `out/` |
|------|---------------------|
| Control de calidad | PCA y distancias entre muestras (`plots/qc/`) |
| Expresión diferencial (DESeq2) | Tres comparaciones: tablas `DEG_results_*.csv`, MA plots, volcano plots, diagrama de Venn |
| Clustering | Heatmap de los genes diferenciales en 5 clusters (`plots/clustering/`) |
| Enriquecimiento funcional | GO y KEGG por cluster (`plots/ORA/`) |

## Estructura

```
rnaseq-deseq2-practical/
├── 01_ … 04_ *.md      # Los documentos de arriba
├── environment.yml     # R, paquetes y versiones
├── locks/              # Entorno exacto por plataforma (conda-lock)
├── Dockerfile          # Plan B: el mismo entorno en un contenedor de Docker
├── data/               # Matriz de cuentas y metadatos de las muestras
├── scripts/            # El análisis
├── pipeline/           # Cómo se obtuvo la matriz de cuentas (no hace falta para la práctica)
├── tools/              # Comprobaciones del entorno y del repositorio
└── out/                # Resultados (se crea al ejecutar el análisis)
```

## Resultados esperados

| Comparación | Genes con padj < 0.05 | Con además \|log2FC\| ≥ 1 |
|-------------|-----------------------|---------------------------|
| Treg vs CD4 naive | 1228 | 860 |
| Treg vs CD8 naive | 2188 | 1479 |
| CD4 naive vs CD8 naive | 549 | 429 |
