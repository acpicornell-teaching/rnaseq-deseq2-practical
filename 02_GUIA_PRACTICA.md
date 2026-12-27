# Práctica Guiada: Expresión Diferencial con DESeq2
## De la matriz de cuentas a la biología

**Antes de empezar:** instala el software con [01_INSTALACION.md](01_INSTALACION.md)
**Organismo:** *Homo sapiens* (linfocitos T de sangre)
**Duración estimada:** 3-4 horas (lectura + ejecución + ejercicios)
**Nivel:** Máster en Bioinformática

---

## Tabla de Contenidos

1. [Introducción](#1-introducción)
2. [Preparación y ejecución](#2-preparación-y-ejecución)
3. [Carga y preprocesamiento de datos](#3-carga-y-preprocesamiento-de-datos)
4. [Control de calidad](#4-control-de-calidad)
5. [Análisis de expresión diferencial](#5-análisis-de-expresión-diferencial)
6. [Visualización de resultados](#6-visualización-de-resultados)
7. [Clustering](#7-clustering)
8. [Enriquecimiento funcional](#8-enriquecimiento-funcional)
9. [Interpretación biológica](#9-interpretación-biológica)
10. [Ejercicios](#10-ejercicios)

---

## Objetivos de Aprendizaje

Al finalizar esta práctica serás capaz de:

1. Cargar una matriz de cuentas de nf-core/rnaseq en DESeq2 y describir el diseño experimental con una fórmula
2. Hacer el control de calidad de las muestras (PCA, distancias) y decidir si alguna sobra
3. Reconocer un diseño **pareado** y explicar qué se gana al incluir el donante en el modelo
4. Obtener e interpretar los genes diferencialmente expresados de una comparación (log2FC, p-valor ajustado)
5. Agrupar los genes por su patrón de expresión y dar sentido a cada grupo con un análisis de enriquecimiento
6. Distinguir un resultado biológico de un artefacto del análisis

---

## Relación con las clases

| Parte de la práctica | Clase |
|----------------------|-------|
| Sección 3 (la matriz de cuentas) | 05 - *RNAseq (Part I)*, parte 2: nf-core/rnaseq y qué matriz usar para qué |
| Secciones 4 a 6 (calidad, DESeq2, volcano) | 05 - *RNAseq (Part I)*, parte 3: de las cuentas a la lista de genes |
| Sección 8 (enriquecimiento) | 06 - *RNAseq (Part II)*, parte 4: ORA, el test y la elección del *background* |

---

## 1. Introducción

### 1.1. El experimento

Los datos son públicos: vienen de Monaco *et al.*, *Cell Reports* 2019
([doi:10.1016/j.celrep.2019.01.041](https://doi.org/10.1016/j.celrep.2019.01.041)), depositados en GEO como
[GSE107011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011). Los autores separaron por citometría
29 tipos de células inmunes de la sangre de donantes sanos y secuenciaron el RNA de cada tipo.

De ese estudio usamos **12 muestras**: tres tipos de linfocitos T de **cuatro donantes**.

| Grupo | Qué células son |
|-------|-----------------|
| `Treg` | Linfocitos T reguladores: células CD4 que frenan la respuesta inmune |
| `CD4_naive` | Linfocitos T CD4 que todavía no han encontrado su antígeno |
| `CD8_naive` | Linfocitos T CD8 que todavía no han encontrado su antígeno |

Cada donante aporta los tres tipos celulares. Es un **diseño pareado**: las tres muestras de un donante comparten
genética, sexo, edad y día de extracción. Lo aprovecharemos en el modelo (sección 3.4).

Las preguntas son sencillas y conocemos buena parte de la respuesta, que es justo lo que queremos en una práctica:
¿qué genes distinguen a una célula T reguladora de una naive? ¿Y a una CD4 de una CD8?

### 1.2. De dónde sale la matriz de cuentas

No partimos de los FASTQ. Las lecturas (12-22 millones de pares de 2 × 50 bases por muestra) ya se procesaron con
**nf-core/rnaseq 3.28.0** (STAR + Salmon, anotación GENCODE v50), el pipeline de la clase 05. De sus resultados
usamos un solo fichero: la matriz de cuentas por gen. Los scripts con los que se hizo están en la carpeta
[`pipeline/`](pipeline/); no hacen falta para la práctica.

```
Lecturas → nf-core/rnaseq (STAR + Salmon) → Matriz de cuentas → DESeq2 → Genes diferenciales → Biología
                                             └──────────── esta práctica empieza aquí ────────────┘
```

### 1.3. ¿Qué es DESeq2?

DESeq2 es un paquete de R para el análisis de expresión diferencial de datos de conteo. Ajusta, gen a gen, un
**modelo lineal generalizado (GLM)** con distribución **binomial negativa**.

**¿Por qué binomial negativa?** Los datos de RNA-seq son **conteos** (enteros, no continuos) y su varianza es
mayor que su media (*sobredispersión*), porque a la variación del muestreo se suma la variación biológica entre
réplicas. La binomial negativa lo recoge con un parámetro de dispersión (α):

```
Var(K) = μ + α × μ²
```

Donde `K` son las cuentas observadas, `μ` su media y `α` la dispersión del gen.

---

## 2. Preparación y ejecución

### 2.1. Entra en la práctica y activa el entorno

Cada vez que abras una terminal:

```bash
cd ~/rnaseq-deseq2-practical
mamba activate deseq2
```

### 2.2. Ejecuta el análisis completo

Todo el análisis está en un script. Ejecútalo ahora, entero:

```bash
Rscript scripts/deseq2_analysis.R
```

Tarda **entre 2 y 6 minutos** según el ordenador. Verás pasar los ocho pasos:

```
== 1/8 Loading the data ==
== 2/8 Quality control ==
== 3/8 DESeq2 (about half a minute) ==
== 4/8 Model diagnostics ==
== 5/8 Contrasts ==
== 6/8 Venn diagram and volcano plots ==
== 7/8 Clustering (about two minutes) ==
== 8/8 Functional enrichment (about two minutes) ==

Done. Tables and figures are in: .../rnaseq-deseq2-practical/out
```

Si termina con `Done`, todo ha ido bien. Los mensajes `Warning` que aparecen por el camino son normales (se
explican en [Solución de problemas](#solución-de-problemas)). Si lo interrumpes o falla, vuelve a ejecutarlo:
empieza de nuevo y sobrescribe los resultados.

### 2.3. Mira los resultados

Todo queda en la carpeta `out/`. Ábrela con el explorador de ficheros de tu sistema:

```bash
# Mac
open out

# Windows (WSL): abre la carpeta en el Explorador de Windows
explorer.exe out/

# Linux
xdg-open out
```

```
out/
├── DEG_results_*.csv        # Genes diferenciales de cada comparación
├── dds2.rds                 # El objeto de DESeq2 ya ajustado (lo usarás en los ejercicios)
└── plots/
    ├── qc/                  # Control de calidad
    ├── MA_plot_*, pvalue_hist_*, volcano_plot_*, venn_diagram_*
    ├── clustering/          # Heatmap y clusters de genes
    └── ORA/                 # Enriquecimiento funcional
```

**El resto de la guía recorre el script paso a paso.** Ten delante el script (`scripts/deseq2_analysis.R`, ábrelo
con cualquier editor de texto) y las figuras de `out/`. Los números que cita la guía deben coincidir con los
tuyos.

### 2.4. Los paquetes

| Categoría | Paquetes | Función |
|-----------|----------|---------|
| Expresión diferencial | DESeq2, limma | Modelo, contrastes; quitar el efecto del donante para visualizar |
| Manipulación de datos | tidyverse, here | Tablas (dplyr), gráficos (ggplot2), rutas |
| Visualización | pheatmap, RColorBrewer, ggrepel, ggvenn, patchwork, ggplotify, hexbin | Heatmaps, etiquetas, Venn |
| Clustering | cluster, factoextra | Número de clusters |
| Enriquecimiento | clusterProfiler, enrichplot, org.Hs.eg.db | ORA, anotación de genes humanos |

El script empieza con `.libPaths(.Library)`: así R usa solo los paquetes del entorno `deseq2`, aunque tengas
otros R u otros paquetes instalados en el ordenador.

`here("data")` y `here("out")` dan las rutas de las carpetas de la práctica desde cualquier sitio donde ejecutes
el script.

---

## 3. Carga y preprocesamiento de datos

### 3.1. Los dos ficheros de entrada

#### Matriz de cuentas (`data/salmon.merged.gene_counts_length_scaled.tsv`)

Una fila por gen y una columna por muestra:

```
gene_id             gene_name  CD4_naive_925L  CD4_naive_9JD4  ...  Treg_G4YW
ENSG00000000003.18  TSPAN6     127.098         147.878         ...  23.011
...
```

Es una de las matrices que escribe nf-core/rnaseq. Salmon estima cuántas lecturas vienen de cada transcrito;
después `tximport` las suma por gen. **"Length scaled"** quiere decir que esas cuentas ya están corregidas por
los cambios de longitud media de los transcritos de un gen entre muestras (si una muestra usa una isoforma más
larga, da más lecturas sin que haya más moléculas). Por eso esta matriz se puede dar a DESeq2 tal cual.

Los nombres de las muestras son `<tipo celular>_<donante>`.

#### Metadatos (`data/metadata.csv`)

Una fila por muestra, con lo que sabemos de ella:

```csv
"","condition","batch"
"CD4_naive_925L","CD4_naive","925L"
"CD4_naive_9JD4","CD4_naive","9JD4"
...
"Treg_G4YW","Treg","G4YW"
```

- `condition`: el factor biológico que nos interesa (el tipo celular)
- `batch`: el **donante** (`925L`, `9JD4`, `DZQV`, `G4YW`). No nos interesa en sí mismo, pero explica parte de
  la variación y hay que tenerlo en cuenta

### 3.2. Carga

```r
cts_raw <- read.delim(file.path(dataDir, "salmon.merged.gene_counts_length_scaled.tsv"),
                      check.names = FALSE)

cts <- cts_raw %>%
  dplyr::select(-gene_id, -gene_name) %>%
  as.matrix() %>%
  rowsum(group = cts_raw$gene_name) %>%
  round()
```

Dos decisiones en este bloque:

- **Una fila por símbolo de gen.** La anotación tiene 78 733 identificadores de gen, pero algunos comparten
  símbolo (quedan 77 118 símbolos distintos). `rowsum()` suma sus cuentas. Trabajar con símbolos (`FOXP3`) en vez
  de identificadores (`ENSG00000049768`) hace legibles las tablas y las figuras.
- **Redondear.** El modelo de DESeq2 es de conteos, necesita enteros, y las cuentas estimadas por Salmon tienen
  decimales.

```r
coldata <- read.csv(file.path(dataDir, "metadata.csv"), row.names = 1)
coldata <- coldata %>%
  mutate_at(vars(condition, batch), factor)
```

### 3.3. Verificación

```r
stopifnot(all(rownames(coldata) %in% colnames(cts)))
stopifnot(all(rownames(coldata) == colnames(cts)))
```

**Importante:** DESeq2 no reordena nada: da por hecho que la fila 1 de los metadatos describe la columna 1 de la
matriz, la fila 2 la columna 2, y así sucesivamente. Si no fuera así, cada muestra recibiría la etiqueta de
otra. Estas dos líneas detienen el script si las muestras no coinciden o no están en el mismo orden.

### 3.4. El objeto DESeqDataSet y el diseño

```r
dds <- DESeqDataSetFromMatrix(
  countData = cts,
  colData = coldata,
  design = ~ 0 + batch + condition
)
```

La fórmula `~ 0 + batch + condition` dice que la expresión de un gen en una muestra depende de **quién** es el
donante (`batch`) y de **qué** tipo celular es (`condition`):

```
log2(expresión) = nivel del donante + efecto del tipo celular
```

- Hay un coeficiente por donante (`batch925L`, `batch9JD4`, `batchDZQV`, `batchG4YW`): el nivel del gen en las
  células CD4 naive de ese donante. El `0 +` quita el intercepto común, y por eso aparecen los cuatro.
- Y dos coeficientes de tipo celular (`conditionCD8_naive`, `conditionTreg`): la diferencia de cada uno respecto
  a CD4 naive, que es el nivel de referencia por ir primero en orden alfabético.

**¿Por qué incluir el donante?** Porque cada donante tiene su propio nivel de cada gen. Al compararse cada tipo
celular con los otros **dentro del mismo donante**, esa variación entre personas deja de contar como ruido y el
test gana potencia. Es la misma idea que un test *t* pareado. Lo comprobarás en el ejercicio 5.

### 3.5. Pre-filtrado

```r
smallest_group <- 4
keep <- rowSums(counts(dds) >= 10) >= smallest_group
dds <- dds[keep, ]
```

Nos quedamos con los genes que tienen **al menos 10 cuentas en al menos 4 muestras** (4 es el tamaño del grupo
más pequeño): **15 834 genes** de 77 118.

**¿Por qué filtrar?**

1. **Se quita ruido.** La mayoría de los genes de la anotación no se expresan en un linfocito T. Un gen con
   lecturas en una o dos muestras no se puede contrastar, pero puede dar cambios enormes y sin sentido
   (log2FC de ±20) que acaban en las listas de resultados.
2. **Mejora el ajuste por tests múltiples**: cuantos menos tests inútiles, menos se penaliza a los útiles.
3. **Es más rápido.**

El filtro no mira a qué grupo pertenece cada muestra, así que no sesga el resultado.

---

## 4. Control de calidad

Antes de comparar nada hay que mirar las muestras. Buscamos muestras raras (*outliers*), errores de etiquetado y
fuentes de variación que no esperábamos.

### 4.1. Tamaño de las librerías

```r
colSums(assay(dds))
```

Figura: `out/plots/qc/library_sizes.png`

Las muestras tienen entre **7,4 y 15,1 millones de cuentas** asignadas a genes. Hay un factor 2 entre la más
pequeña y la más grande: nada preocupante, y la normalización de DESeq2 (sección 5.1) lo corrige. Lo que
buscaríamos aquí es una muestra con diez veces menos cuentas que el resto.

### 4.2. Transformación estabilizadora de la varianza (VST)

```r
vsd <- vst(dds, blind = TRUE)
```

En las cuentas crudas, los genes muy expresados tienen varianzas enormes y dominarían cualquier distancia entre
muestras. La VST pasa los datos a una escala parecida al log2 en la que la varianza ya no depende de la media.
Los valores transformados sirven para **mirar** (PCA, distancias, heatmaps). Para el test estadístico DESeq2
usa siempre las cuentas originales.

`blind = TRUE` hace la transformación sin usar el diseño, para no dar por supuesto lo que queremos comprobar.

### 4.3. PCA

El PCA resume los miles de genes en unos pocos ejes (componentes) que recogen la mayor parte de la variación.
Dos muestras cercanas en el gráfico tienen perfiles de expresión parecidos.

```r
pcaData <- plotPCA(vsd, intgroup = c("batch", "condition"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
```

Figura: `out/plots/qc/PCA_plot.png` (color = tipo celular, forma = donante)

**Qué se ve:**

1. **PC1 (55 % de la varianza) separa los tipos celulares**: CD8 naive a la izquierda, CD4 naive en el centro,
   Treg a la derecha. La mayor fuente de variación es la biología que estudiamos. Es lo que queremos.
2. **PC2 (15 %) no separa tipos celulares, sino donantes**: dentro de cada tipo celular, dos donantes quedan
   arriba y dos abajo. Siempre los mismos dos.

¿Qué tienen en común los donantes `925L` y `DZQV` frente a `9JD4` y `G4YW`? El script lo averigua mirando dos
genes:

```r
print(round(counts(dds)[c("RPS4Y1", "XIST"), ]))
```

```
       CD4_naive_925L CD4_naive_9JD4 CD4_naive_DZQV CD4_naive_G4YW ...
RPS4Y1           1447              1           1454              1
XIST                3          11510              0           7167
```

`RPS4Y1` está en el cromosoma Y; `XIST` solo se expresa en células con dos cromosomas X. **Dos donantes son
hombres y dos son mujeres**: PC2 es el sexo del donante. No es un problema técnico ni un error, es variación
biológica real entre personas, y es justo lo que el término `batch` del diseño tiene en cuenta.

### 4.4. Distancias entre muestras

```r
sampleDists <- dist(t(assay(vsd)))
```

Figuras: `out/plots/qc/sample_distances_by_condition.png` y `sample_distances_with_names.png`

El heatmap muestra la distancia entre cada par de muestras (azul oscuro = muy parecidas) y las ordena con un
clustering jerárquico. Las muestras se agrupan primero por tipo celular. Ninguna queda descolgada de su grupo.

### 4.5. ¿Hay outliers?

**No.** Las doce muestras tienen tamaños de librería comparables, se agrupan con las de su tipo celular en el PCA
y en el heatmap, y el informe de calidad del pipeline (MultiQC) no señaló ninguna. **No se elimina ninguna
muestra.**

Quitar una muestra es una decisión seria: hay que poder justificarla con datos de calidad (pocas lecturas, RNA
degradado, contaminación, etiqueta equivocada), no con que "estropea" el resultado.

### 4.6. Las mismas figuras sin el efecto del donante

```r
vsd_donor <- vsd
assay(vsd_donor) <- limma::removeBatchEffect(
  assay(vsd),
  batch = vsd$batch,
  design = model.matrix(~ condition, data = colData(vsd))
)
```

Figuras: `out/plots/qc/PCA_donor_removed.png` y `sample_distances_donor_removed.png`

`removeBatchEffect()` resta de cada gen la parte de su valor que se explica por el donante. En el nuevo PCA los
tres tipos celulares forman **tres grupos compactos** y PC1 pasa a explicar el **72 %** de la varianza (PC2, el
16 %, separa ahora CD4 naive de los otros dos).

> **Regla de oro:** estos valores corregidos son **solo para visualizar** (PCA, heatmaps). El test estadístico
> se hace con las cuentas originales y con el donante **dentro del modelo**. Corregir primero los datos y
> analizarlos después como si no hubiera donante da p-valores demasiado optimistas.

---

## 5. Análisis de expresión diferencial

### 5.1. Ejecución de DESeq2

```r
dds2 <- DESeq(dds, test = "Wald")
```

Esta línea hace tres cosas:

#### Paso 1: normalización (*size factors*)

Las muestras no tienen el mismo número de lecturas. DESeq2 calcula un factor por muestra con el método de la
**mediana de ratios**: para cada gen compara la muestra con la media geométrica de todas, y se queda con la
mediana de esos cocientes. Es robusto frente a unos pocos genes muy expresados.

Aquí los factores van de **0,71 a 1,40**: la muestra más profunda tiene el doble de cuentas útiles que la menos
profunda, y DESeq2 lo tiene en cuenta al comparar.

#### Paso 2: estimación de la dispersión

La dispersión (α) mide cuánto varía un gen entre réplicas más allá del muestreo. Con cuatro réplicas por grupo
la estimación gen a gen es muy imprecisa, así que DESeq2:

1. estima la dispersión de cada gen por separado,
2. ajusta una curva de dispersión frente a expresión media,
3. acerca cada estimación a la curva (*shrinkage*): cada gen "toma prestada" información de los genes de
   expresión parecida.

Figura: `out/plots/qc/dispersion_estimates.png` — puntos negros (estimación gen a gen), línea roja (curva) y
puntos azules (valor final). Lo normal es una nube que baja al aumentar la expresión y puntos azules pegados a
la curva.

#### Paso 3: test de Wald

Para cada gen y cada comparación:

- **H₀**: el gen no cambia (log2FC = 0)
- **H₁**: el gen cambia (log2FC ≠ 0)

```
Estadístico de Wald = log2FC / error estándar del log2FC
```

### 5.2. Diagnósticos del modelo

- **`variance_stabilization.png`**: desviación estándar de cada gen frente a su expresión (en rango), después de
  la VST. La línea roja es casi plana: la transformación ha funcionado.
- **`cooks_distance.png`**: la distancia de Cook mide cuánto influye una sola muestra en el resultado de un gen.
  Las doce cajas son parecidas: ninguna muestra domina el modelo.

### 5.3. Coeficientes del modelo

```r
resultsNames(dds2)
# [1] "batch925L"  "batch9JD4"  "batchDZQV"  "batchG4YW"  "conditionCD8_naive"  "conditionTreg"
```

Son los seis coeficientes explicados en la sección 3.4.

### 5.4. Extracción de resultados: los contrastes

#### Contraste 1: Treg vs CD4 naive

```r
res_Treg_vs_CD4 <- results(dds2,
                           contrast = c("condition", "Treg", "CD4_naive"),
                           alpha = 0.05,
                           pAdjustMethod = "BH")
```

- `contrast = c("condition", "Treg", "CD4_naive")`: formato `c(variable, numerador, denominador)`
  - log2FC = log2(Treg / CD4 naive)
  - log2FC **positivo** → más expresado en Treg
  - log2FC **negativo** → más expresado en CD4 naive
- `pAdjustMethod = "BH"`: corrección de Benjamini-Hochberg. Al hacer 15 834 tests, con p < 0,05 saldrían unos
  800 genes "significativos" por puro azar. El p-valor ajustado (`padj`) controla la **tasa de falsos
  descubrimientos (FDR)**: entre los genes con padj < 0,05 esperamos como mucho un 5 % de falsos positivos.

```r
summary(res_Treg_vs_CD4)
```

```
out of 15834 with nonzero total read count
adjusted p-value < 0.05
LFC > 0 (up)       : 786, 5%
LFC < 0 (down)     : 442, 2.8%
outliers [1]       : 0, 0%
low counts [2]     : 0, 0%
```

- **786 genes** más expresados en Treg y **442** más expresados en CD4 naive: 1228 en total
- `outliers`: genes con una muestra de influencia extrema (distancia de Cook). No hay ninguno
- `low counts`: genes que DESeq2 deja fuera del ajuste por tener muy poca expresión (*filtrado independiente*);
  su `padj` queda como `NA`

#### MA plot

Figura: `out/plots/MA_plot_Treg_vs_CD4.png`

- **Eje X**: expresión media del gen. **Eje Y**: log2FC. **En azul**: genes con padj < 0,05.
- Los **triángulos** del borde son genes cuyo log2FC se sale de la escala dibujada (±3).
- **Forma de embudo**: los genes poco expresados (izquierda) tienen log2FC más dispersos, porque con pocas
  lecturas la estimación es imprecisa.
- **Nube centrada en 0**: la mayoría de los genes no cambia. Si la nube estuviera desplazada hacia arriba o
  hacia abajo, sospecharíamos de la normalización.

#### Histograma de p-valores

Figura: `out/plots/pvalue_hist_Treg_vs_CD4.png`

- **Lo esperado**: un pico junto a 0 (los genes que cambian de verdad) sobre un fondo plano (los que no cambian
  dan p-valores repartidos uniformemente entre 0 y 1).
- **Señales de problema**: un pico junto a 1 o una forma de U indican que el modelo no describe bien los datos.

### 5.5. Filtrado y exportación de los genes diferenciales

```r
sign_res_Treg_vs_CD4 <- as.data.frame(res_Treg_vs_CD4) %>%
  arrange(padj) %>%
  filter(padj < 0.05 & abs(log2FoldChange) >= 1)
```

Llamamos **genes diferencialmente expresados (DEGs)** a los que cumplen dos condiciones:

- `padj < 0.05`: el cambio es estadísticamente fiable
- `|log2FC| ≥ 1`: el cambio es al menos del doble (o de la mitad)

**¿Por qué las dos?** Un p-valor pequeño no implica un cambio grande: con suficientes réplicas, un cambio del
10 % puede ser muy significativo y biológicamente irrelevante.

| log2FC | Cambio |
|--------|--------|
| 1 | × 2 |
| −1 | × 0,5 (la mitad) |
| 2 | × 4 |
| 3 | × 8 |

### 5.6. Las tres comparaciones

| Comparación | Genes con padj < 0.05 | Arriba / abajo | DEGs (además \|log2FC\| ≥ 1) | Fichero |
|-------------|----------------------:|---------------:|-----------------------------:|---------|
| Treg vs CD4 naive | 1228 | 786 / 442 | 860 | `DEG_results_Treg_vs_CD4.csv` |
| Treg vs CD8 naive | 2188 | 1306 / 882 | 1479 | `DEG_results_Treg_vs_CD8.csv` |
| CD4 naive vs CD8 naive | 549 | 323 / 226 | 429 | `DEG_results_CD4_vs_CD8.csv` |

Los números ya cuentan algo: las dos poblaciones naive son las que más se parecen (429 DEGs), y las Treg se
diferencian más de las CD8 naive (1479) que de las CD4 naive (860). Tiene sentido: una Treg **es** una célula
CD4.

Entre los genes diferenciales hay viejos conocidos:

| Comparación | Genes destacados |
|-------------|------------------|
| Treg vs CD4 naive | ↑ en Treg: `IKZF2` (Helios), `TIGIT`, `IL2RB`, `CTLA4`, `IL2RA` (CD25), `FOXP3` (log2FC = 7,5: unas 180 veces más). ↓ en Treg: `LRRN3`, `NELL2`, `CCR7` |
| CD4 naive vs CD8 naive | ↑ en CD4: `CD4`, `CD40LG`, `ANKRD55`. ↑ en CD8: `CD8A`, `CD8B`, `KLRK1` |

Abre uno de los CSV con una hoja de cálculo: una fila por gen, con `baseMean` (expresión media), `log2FoldChange`,
`lfcSE` (su error estándar), `stat` (estadístico de Wald), `pvalue` y `padj`.

---

## 6. Visualización de resultados

### 6.1. Diagrama de Venn

Figura: `out/plots/venn_diagram_upregulated_genes.png`

Para cada tipo celular, el script reúne los genes que están **más expresados en él** que en alguno de los otros
dos:

```r
Treg_genes_up <- unique(c(up_Treg_vs_CD4, up_Treg_vs_CD8))
CD4_genes_up  <- unique(c(up_CD4_vs_CD8, up_CD4_vs_Treg))
CD8_genes_up  <- unique(c(up_CD8_vs_CD4, up_CD8_vs_Treg))
```

| Zona del diagrama | Genes | Lectura |
|-------------------|------:|---------|
| Solo Treg | 873 | Altos en Treg |
| Solo CD4 naive | 131 | Altos en CD4 naive |
| Solo CD8 naive | 388 | Altos en CD8 naive |
| Treg ∩ CD4 naive | 211 | Compartidos por las dos poblaciones CD4 (bajos en CD8) |
| CD4 naive ∩ CD8 naive | 173 | Compartidos por las dos poblaciones naive (bajos en Treg) |
| Treg ∩ CD8 naive | 35 | Bajos en CD4 naive |
| Los tres | 0 | Imposible: un gen no puede estar más alto en los tres a la vez |

En total, **1811 genes** son diferenciales en al menos una comparación. Las Treg son la población con más genes
propios.

### 6.2. Volcano plots

Figuras: `out/plots/volcano_plot_Treg_vs_CD4.png`, `..._Treg_vs_CD8.png`, `..._CD4_vs_CD8.png`

- **Eje X**: log2FC (cuánto cambia). **Eje Y**: −log10(padj) (cuánto nos fiamos).
- **Rojo**: DEGs más expresados en el primer grupo de la comparación. **Azul**: más expresados en el segundo.
  **Negro**: no cumplen los dos umbrales.
- Los **10 genes con menor padj** llevan etiqueta.

Un punto arriba y a un lado es un gen que cambia mucho y con mucha seguridad. Un punto muy a un lado pero abajo
cambia mucho, pero con una estimación poco fiable (pocas lecturas o mucha variación entre donantes).

En *CD4 vs CD8* los dos genes que dan nombre a las poblaciones aparecen donde deben: `CD8A` y `CD8B` arriba a la
izquierda (más en CD8), `CD4` y `CD40LG` a la derecha (más en CD4). Es un **control positivo**: si el análisis no
encontrara estos genes, algo estaría mal.

---

## 7. Clustering

Tres listas de genes son difíciles de leer. El clustering reúne los 1811 DEGs en unos pocos **patrones de
expresión**: genes que suben y bajan juntos en las mismas muestras.

### 7.1. Preparación de los datos

```r
deg_use <- unique(c(
  rownames(sign_res_Treg_vs_CD4),
  rownames(sign_res_Treg_vs_CD8),
  rownames(sign_res_CD4_vs_CD8)
))

mat <- assay(vsd_donor)[deg_use, row.names(annotation)]
scaled_mat <- t(scale(t(mat)))
```

- Partimos de los valores VST **sin el efecto del donante** (los de la sección 4.6), para que los genes se
  agrupen por tipo celular y no por persona.
- `scale()` convierte cada gen a **z-scores** (media 0, desviación 1 entre las 12 muestras). Así se compara la
  **forma** del perfil y no el nivel: un gen muy expresado y otro poco expresado que suben en las mismas
  muestras quedan juntos.

### 7.2. ¿Cuántos clusters?

No hay una respuesta única. El script calcula tres criterios (figuras `kmeans_*.png` y `pam_*.png` en
`out/plots/clustering/`):

| Método | Qué mide | Qué sugiere aquí |
|--------|----------|------------------|
| **WSS** (*codo*) | Variación dentro de los clusters: se busca dónde deja de bajar deprisa | Gran caída de k = 1 a k = 2; después baja poco a poco |
| **Silhouette** | Lo bien separado que queda cada gen de los otros clusters | k = 2 |
| **Gap statistic** | Compara con datos sin estructura | Sigue subiendo hasta k = 9 |

Los tres criterios no coinciden, y eso es lo habitual. k = 2 es la división más marcada ("sube en Treg" frente a
"baja en Treg"), pero es demasiado gruesa para tres tipos celulares. Usamos **k = 5**: es el número más pequeño
con el que cada cluster del heatmap muestra un patrón distinto y con sentido biológico. Es una decisión del
analista, y hay que decirlo así.

### 7.3. Heatmap

```r
k <- 5
p <- pheatmap(mat, scale = "row", cluster_rows = TRUE, cluster_cols = TRUE,
              cutree_cols = 3, cutree_rows = k, ...)
```

Figura: `out/plots/clustering/combined_heatmap_with_violins.png`

Cada fila es un gen y cada columna una muestra. Rojo = por encima de la media del gen, azul = por debajo. Las
columnas se ordenan solas en tres bloques, uno por tipo celular. A la derecha, un gráfico de violín por cluster
resume el z-score de sus genes en cada tipo celular.

### 7.4. Los cinco clusters

Los clusters se numeran de arriba abajo en el heatmap. La lista de genes de cada uno está en
`out/plots/clustering/gene_clusters.csv`.

| Cluster | Genes | Patrón | Genes conocidos |
|---------|------:|--------|-----------------|
| **1** | 410 | Alto en CD8 naive, medio en CD4 naive, bajo en Treg | `CD8A`, `CD8B`, `KLRK1`, `TCF7`, `IL7R` |
| **2** | 186 | Alto en las dos poblaciones naive, bajo en Treg | `CCR7`, `LRRN3`, `NELL2`, `BACH2`, `SATB1` |
| **3** | 325 | Alto en Treg, bajo en CD4 naive, variable en CD8 naive | `IKZF2`, `TIGIT`, `CCR8`, `HLA-DRA`, `MKI67` |
| **4** | 95 | Alto en CD4 naive, bajo en CD8 naive | `ANKRD55` |
| **5** | 795 | Alto en Treg, medio en CD4 naive, bajo en CD8 naive | `FOXP3`, `IL2RA`, `CTLA4`, `CD4`, `CD40LG` |

---

## 8. Enriquecimiento funcional

### 8.1. La pregunta

Tenemos cinco listas de genes. ¿Qué **funciones** tienen en común los genes de cada una?

El **análisis de sobre-representación (ORA)** compara cada lista con conjuntos de genes ya anotados (procesos,
funciones, rutas) y pregunta: ¿hay en mi lista más genes de este conjunto de los que cabría esperar por azar?

```
                  En mi lista   Fuera de mi lista
En el conjunto         a                b
Fuera                  c                d
```

El p-valor (test hipergeométrico, equivalente al test exacto de Fisher de una cola) es la probabilidad de
encontrar `a` o más genes del conjunto en una lista de ese tamaño sacada al azar del **universo**.

### 8.2. El universo (*background*)

```r
universe_genes <- rownames(dds2)
```

El universo son los genes que **podían** haber salido en la lista: los 15 834 que pasaron el filtro y se
contrastaron, no los ~20 000 genes codificantes del genoma. Todas nuestras muestras son linfocitos T: comparadas
con el genoma entero, **cualquier** lista de genes expresados en ellas parecería "inmune". Elegir mal el
universo es el error más frecuente en este tipo de análisis.

### 8.3. Gene Ontology (GO)

GO es un vocabulario controlado y jerárquico con tres ramas:

1. **Biological Process (BP)**: en qué proceso participa (p. ej. "T cell activation")
2. **Molecular Function (MF)**: qué hace la proteína (p. ej. "cytokine receptor activity")
3. **Cellular Component (CC)**: dónde está (p. ej. "nucleus")

```r
cclust_bp <- compareCluster(
  geneCluster = comparelist,      # las cinco listas
  fun = enrichGO,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  universe = universe_genes,
  minGSSize = 15,
  maxGSSize = 500,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)
```

- `compareCluster()` repite el mismo análisis para cada cluster y junta los resultados
- `minGSSize` / `maxGSSize`: se ignoran los términos con menos de 15 genes (poco fiables) o más de 500
  (demasiado generales para decir algo)
- Otra vez tests múltiples (miles de términos), otra vez corrección BH

El script repite el análisis con GO *Molecular Function* y con las rutas de **KEGG** (esta última se descarga de
internet y necesita los identificadores Entrez de los genes, que se obtienen con `bitr()`).

### 8.4. Resultados

Tablas y figuras en `out/plots/ORA/`: `GOBP_clusters_results.csv`, `dotplot_GOBP_clusters.png`, y lo mismo para
`GOMF` y `KEGG`.

**Cómo leer un dot plot:** una columna por cluster y una fila por término (los 10 primeros de cada cluster). El
**tamaño** del punto es la proporción de genes del cluster que pertenecen al término (`GeneRatio`) y el
**color** su p-valor ajustado. Bajo el nombre de cada cluster, entre paréntesis, el número de sus genes que
tienen alguna anotación. Un cluster sin ningún término significativo no aparece en la figura.

**Cómo leer la tabla:**

| Columna | Significado |
|---------|-------------|
| `Cluster` | Cluster de genes |
| `Description` | Nombre del término |
| `GeneRatio` | Genes del cluster en el término / genes del cluster con anotación |
| `BgRatio` | Genes del universo en el término / genes del universo con anotación |
| `p.adjust` | p-valor ajustado (BH) |
| `geneID` | Los genes del cluster que están en el término |

Términos GO BP más significativos:

| Cluster | Términos con p.adjust < 0.05 | Los primeros |
|---------|------------------------:|--------------|
| 1 | 12 | *homophilic cell adhesion via plasma membrane adhesion molecules*, *neuron projection morphogenesis* |
| 2 | 0 | — |
| 3 | 52 | *antigen processing and presentation… via MHC class II*, *chromosome segregation* |
| 4 | 0 | — |
| 5 | 496 | *adaptive immune response* (72 genes), *leukocyte differentiation*, *cytokine-mediated signaling pathway* |

En GO MF, el cluster 1 da un solo término, pero muy claro: *MHC class I protein binding* (`CD8A`, `CD8B`,
`KLRK1`…). El correceptor CD8 se une al MHC de clase I.

### 8.5. Tres avisos para interpretar

1. **Que un cluster no dé términos no significa que no tenga biología.** Los clusters 2 y 4 son pequeños (186 y
   95 genes): con listas cortas el test tiene poca potencia. El cluster 2 contiene los marcadores clásicos de
   célula naive.
2. **Lee los genes, no solo el nombre del término.** El cluster 1 da "morfogénesis de proyecciones neuronales" en
   linfocitos. Los términos GO llevan el nombre del contexto en el que se estudiaron sus genes por primera vez;
   aquí son moléculas de adhesión y de guía celular que los linfocitos también usan.
3. **Los términos se solapan.** Muchos de los 496 términos del cluster 5 comparten los mismos genes; no son 496
   hallazgos independientes.

---

## 9. Interpretación biológica

### 9.1. Qué hemos encontrado

- **Una firma de célula T reguladora** (clusters 3 y 5): `FOXP3`, el factor de transcripción que define a las
  Treg; `IL2RA` (CD25) y `CTLA4`, con los que frenan a otras células; `IKZF2` (Helios), `TIGIT`, `TNFRSF4`
  (OX40), `ENTPD1` (CD39), receptores de quimiocinas como `CCR8` y `CCR4`. El enriquecimiento lo resume como
  respuesta inmune adaptativa, señalización por citocinas y regulación de la activación.
- **Un programa naive** (clusters 1 y 2): `CCR7`, `TCF7`, `LRRN3`, `BACH2`, `SATB1`, `IL7R`. Son genes que
  mantienen a la célula en reposo y recirculando, y que se apagan cuando la célula se diferencia.
- **Los genes de linaje**: `CD8A` / `CD8B` (cluster 1) frente a `CD4`, `CD40LG` y `ZBTB7B` (ThPOK, el factor de
  transcripción del linaje CD4), en el cluster 5 porque están altos en las dos poblaciones CD4.
- **Proliferación** (cluster 3): `MKI67` y genes de segregación cromosómica. Es coherente con que una parte de
  las Treg de la sangre se está dividiendo, mientras que las células naive están en reposo.

### 9.2. Con qué cautelas

1. **Dos diferencias a la vez.** Treg frente a naive mezcla dos cosas: ser reguladora y **no ser naive** (muchas
   Treg de la sangre ya han sido activadas). Con estas muestras no se pueden separar: no todo gen alto en Treg
   es "regulador". Haría falta comparar con células CD4 de memoria no reguladoras.
2. **Cuatro donantes.** Suficiente para diferencias grandes entre tipos celulares, poco para efectos sutiles.
3. **RNA, no proteína.** Un gen más expresado no garantiza más proteína ni más función.
4. **Poblaciones purificadas, pero no puras.** Cada muestra es la media de miles de células separadas por unos
   pocos marcadores de superficie.

### 9.3. Qué haríamos después

- Contrastar la firma con las firmas publicadas de Treg (por ejemplo con GSEA, clase 06)
- Validar genes candidatos a nivel de proteína (citometría de flujo)
- Para separar estado de activación e identidad reguladora: más poblaciones del mismo estudio, o *single-cell*

---

## 10. Ejercicios

Los ejercicios se hacen en una sesión de R, sobre los resultados que ya tienes. No hay que volver a ejecutar el
análisis.

### Preparación

En la terminal, dentro de la carpeta de la práctica y con el entorno activado, abre R:

```bash
cd ~/rnaseq-deseq2-practical
mamba activate deseq2
R
```

El símbolo `>` indica que R espera órdenes. Pega este bloque (carga los paquetes y los resultados):

```r
.libPaths(.Library)
suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
})

dds2   <- readRDS("out/dds2.rds")
res_bp <- read.csv("out/plots/ORA/GOBP_clusters_results.csv")
```

Para salir de R: `q()` y contesta `n`. Si cierras R y vuelves otro día, pega de nuevo el bloque anterior.

Las figuras de los ejercicios se guardan en `out/` con `ggsave()`; ábrelas como en la sección 2.3.

---

### Ejercicio 1: Exploración de un gen

**Objetivo:** ver la expresión de un gen concreto en las doce muestras.

```r
gene_of_interest <- "FOXP3"

counts_gene <- plotCounts(dds2, gene = gene_of_interest,
                          intgroup = c("condition", "batch"),
                          returnData = TRUE)
counts_gene

ggplot(counts_gene, aes(x = condition, y = count, color = batch)) +
  geom_point(size = 3) +
  scale_y_log10() +
  labs(title = gene_of_interest, y = "Cuentas normalizadas (escala log10)") +
  theme_minimal()
ggsave("out/ejercicio1.png", width = 6, height = 4, bg = "white")
```

**Preguntas:**
1. ¿En qué tipo celular se expresa más `FOXP3`? ¿Cuántas cuentas normalizadas tiene, aproximadamente, en cada
   grupo? ¿Tiene sentido biológico?
2. Repite el ejercicio con otro gen de los etiquetados en los volcano plots. ¿Coincide lo que ves con el signo de
   su log2FC?
3. ¿Por qué se usa una escala logarítmica en el eje Y?

---

### Ejercicio 2: Los genes de un término GO

**Objetivo:** ver qué genes hay detrás de un término enriquecido.

```r
term_of_interest <- "adaptive immune response"

genes_in_term <- res_bp %>%
  filter(Description == term_of_interest & Cluster == "Cluster5") %>%
  pull(geneID) %>%
  strsplit("/") %>%
  unlist()

length(genes_in_term)
genes_in_term
```

**Preguntas:**
1. ¿Cuántos genes del cluster 5 pertenecen a este término? ¿Cuántos tiene el término en el universo? (mira las
   columnas `GeneRatio` y `BgRatio` de `res_bp`)
2. Localiza en la lista tres genes que conozcas o que se citen en esta guía.
3. Busca en `res_bp` el término `T cell activation`. ¿En qué clusters aparece? ¿Contradice eso que los clusters
   sean grupos de genes distintos?

---

### Ejercicio 3: Comparar dos clusters

**Objetivo:** entender qué distingue funcionalmente a dos clusters.

```r
terms_c1 <- res_bp %>%
  filter(Cluster == "Cluster1" & p.adjust < 0.05) %>%
  pull(Description)

terms_c5 <- res_bp %>%
  filter(Cluster == "Cluster5" & p.adjust < 0.05) %>%
  pull(Description)

length(terms_c1)
length(terms_c5)

setdiff(terms_c1, terms_c5)            # solo en el cluster 1
head(setdiff(terms_c5, terms_c1), 10)  # solo en el cluster 5 (los 10 primeros)
intersect(terms_c1, terms_c5)          # en los dos
```

**Preguntas:**
1. ¿Cuántos términos significativos tiene cada cluster? ¿A qué puede deberse una diferencia tan grande?
2. Hay términos que aparecen en los dos clusters, aunque sus genes se comportan de forma opuesta (el cluster 1
   baja en Treg y el 5 sube). ¿Cómo es posible?
3. Con lo que has visto, describe en una frase la biología de cada cluster.

---

### Ejercicio 4: El efecto del umbral de log2FC

**Objetivo:** ver cómo cambia el número de DEGs con el umbral elegido.

```r
res <- results(dds2, contrast = c("condition", "Treg", "CD4_naive"), alpha = 0.05)

lfc_thresholds <- c(0.5, 1, 1.5, 2)
deg_counts <- sapply(lfc_thresholds, function(thr) {
  sum(abs(res$log2FoldChange) >= thr & res$padj < 0.05, na.rm = TRUE)
})

df <- data.frame(LFC_threshold = lfc_thresholds, DEG_count = deg_counts)
df

ggplot(df, aes(x = LFC_threshold, y = DEG_count)) +
  geom_line() +
  geom_point(size = 3) +
  labs(x = "Umbral de |log2FC|", y = "Número de DEGs") +
  theme_minimal()
ggsave("out/ejercicio4.png", width = 6, height = 4, bg = "white")
```

**Preguntas:**
1. ¿Cuántos DEGs hay con cada umbral?
2. ¿A cuántas veces de cambio equivale cada umbral?
3. ¿Existe un umbral "correcto"? ¿De qué dependería tu elección?

---

### Ejercicio 5: ¿Qué aporta el donante en el diseño?

**Objetivo:** comprobar qué se pierde si se ignora que el diseño es pareado.

Repite el análisis con un modelo **sin** el donante (tarda medio minuto):

```r
dds_sin <- dds2
design(dds_sin) <- ~ condition
dds_sin <- DESeq(dds_sin)

res_con <- results(dds2,    contrast = c("condition", "Treg", "CD4_naive"), alpha = 0.05)
res_sin <- results(dds_sin, contrast = c("condition", "Treg", "CD4_naive"), alpha = 0.05)

sum(res_con$padj < 0.05, na.rm = TRUE)   # con el donante en el modelo
sum(res_sin$padj < 0.05, na.rm = TRUE)   # sin el donante

# Un gen que depende del sexo del donante
dispersions(dds2)[rownames(dds2) == "XIST"]
dispersions(dds_sin)[rownames(dds_sin) == "XIST"]

# Un gen diferencial
res_con["IKZF2", c("log2FoldChange", "lfcSE", "padj")]
res_sin["IKZF2", c("log2FoldChange", "lfcSE", "padj")]
```

**Preguntas:**
1. ¿Cuántos genes significativos (padj < 0,05) se obtienen con y sin el donante en el modelo?
2. ¿Qué le pasa a la dispersión estimada de `XIST` al quitar el donante? ¿Por qué?
3. Para `IKZF2`, ¿cambia el log2FC? ¿Y su error estándar y su padj? Explica por qué el modelo con el donante es
   más potente.
4. ¿Qué habría pasado si, en vez de cuatro donantes que aportan los tres tipos celulares, cada tipo celular
   viniera de cuatro donantes distintos?

---

## Resumen y puntos clave

1. **RNA-seq da conteos**: se modelan con una binomial negativa, no con un test *t* sobre valores continuos.
2. **DESeq2 = normalización + dispersión + test.** Los *size factors* corrigen la profundidad, el *shrinkage* de
   la dispersión compensa las pocas réplicas, el test de Wald contrasta cada gen.
3. **El diseño es parte del análisis.** Un factor conocido que explica variación (aquí, el donante) va en la
   fórmula. Los datos "corregidos" son solo para dibujar.
4. **Primero el control de calidad.** PCA y distancias antes de cualquier comparación; quitar muestras solo con
   una razón de calidad.
5. **Filtrar los genes sin expresión** evita resultados absurdos y mejora la corrección por tests múltiples.
6. **padj y log2FC juntos**: fiabilidad estadística y magnitud del cambio.
7. **El enriquecimiento depende del universo** y sus términos hay que leerlos gen a gen.
8. **Controles positivos**: si `CD8A` no sale al comparar CD8 con CD4, el problema está en el análisis.

---

## Recursos adicionales

- [Viñeta de DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [RNA-seq workflow de Bioconductor](https://www.bioconductor.org/packages/release/workflows/html/rnaseqGene.html)
- [Libro de clusterProfiler](https://yulab-smu.top/biomedical-knowledge-mining-book/)
- [Curso de expresión diferencial del Harvard Chan Bioinformatics Core](https://hbctraining.github.io/DGE_workshop/)
- Love, Huber y Anders (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.
  *Genome Biology* 15, 550. [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
- Monaco *et al.* (2019). RNA-Seq Signatures Normalized by mRNA Abundance Allow Absolute Deconvolution of Human
  Immune Cell Types. *Cell Reports* 26, 1627-1640.
  [doi:10.1016/j.celrep.2019.01.041](https://doi.org/10.1016/j.celrep.2019.01.041)

---

## Entrega y soluciones

1. Entrega tus respuestas a los ejercicios como indique el profesor.
2. Después de la entrega recibirás una clave.
3. Con ella, sigue [03_DESCIFRAR_SOLUCIONES.md](03_DESCIFRAR_SOLUCIONES.md) para abrir `04_SOLUCIONES.md` y compara tus respuestas.

---

## Solución de problemas

### `Rscript: command not found` o `Packages not found: ...`

No has activado el entorno en esta terminal:

```bash
mamba activate deseq2
```

Si con el entorno activado sigue fallando, comprueba la instalación con `bash tools/check_env.sh`
([01_INSTALACION.md](01_INSTALACION.md), paso 5).

### `NOTE: this R is not the one of the environment of the practical`

Lo mismo: estás usando otro R del ordenador. Activa el entorno y vuelve a ejecutar el script.

### `cannot open file '.../data/...'` o `cannot open file 'out/dds2.rds'`

No estás en la carpeta de la práctica, o (en los ejercicios) todavía no has ejecutado el análisis:

```bash
cd ~/rnaseq-deseq2-practical
```

### Aparecen mensajes `Warning`

Son avisos, no errores. Los habituales:

- `Removed ... rows containing missing values`: genes con `padj = NA` (sección 5.4) que no se dibujan en el volcano
- `... of input gene IDs are fail to map`: símbolos sin identificador Entrez (sobre todo genes no codificantes); no entran en el análisis de KEGG

### `KEGG skipped (no Internet connection?)`

El análisis de KEGG necesita conexión a internet. El resto de resultados son válidos. Vuelve a ejecutar el script
cuando tengas conexión.

### El script termina con `Killed` o el ordenador se queda sin memoria

El análisis necesita unos 3 GB de RAM libres. Cierra el navegador y otros programas y vuelve a ejecutarlo. En
Windows (WSL), mira cuánta memoria ve Ubuntu con `free -h`.

---

**Autor:** Antonio C. Picornell
