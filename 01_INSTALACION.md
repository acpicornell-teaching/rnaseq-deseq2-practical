# Guía de Instalación - Práctica DESeq2

Se instala igual que la práctica de cuantificación: con **mamba**, en un entorno propio que se llama `deseq2`.
No necesitas tener R instalado; si ya lo tienes, no se toca.

## Plataformas soportadas

| Sistema | Soporte |
|---------|---------|
| **Linux** | Nativo |
| **macOS** | Nativo (Apple Silicon: M1 o posterior) |
| **Windows** | Via WSL2 (Ubuntu) |

Todos los comandos se escriben en una **terminal**: en Mac, la aplicación *Terminal*; en Windows, *Ubuntu*; en Linux, tu terminal habitual. Copia cada bloque, pégalo en la terminal y pulsa Intro. Haz los pasos en orden, sin saltarte ninguno.

---

## Paso 1: Tener mamba

**¿Hiciste la práctica de cuantificación en este ordenador?** Entonces ya lo tienes. Compruébalo:

```bash
mamba --version
```

Si imprime un número de versión, pasa al paso 2.

Si responde `command not found`, instala primero Miniforge (y, en Windows, WSL2 + Ubuntu) siguiendo los pasos 1 a 3 de la
[guía de instalación de la práctica de cuantificación](https://github.com/acpicornell-teaching/rnaseq-quantification-practical/blob/main/01_INSTALACION.md).
Después vuelve aquí.

## Paso 2: Descargar la práctica

```bash
cd ~
git clone https://github.com/acpicornell-teaching/rnaseq-deseq2-practical.git
cd rnaseq-deseq2-practical
```

Esto crea la carpeta `rnaseq-deseq2-practical` en tu carpeta personal, con la guía, el script y los datos, y te deja dentro de ella.

## Paso 3: Crear el entorno

Sin salir de la carpeta de la práctica, ejecuta **solo** el comando de tu sistema, entero (empieza por `R_LIBS_USER`):

**Linux / Windows (WSL):**
```bash
R_LIBS_USER=/dev/null mamba create -n deseq2 --file locks/conda-linux-64.lock -y
```

**Mac (Apple Silicon - M1/M2/M3/M4):**
```bash
R_LIBS_USER=/dev/null mamba create -n deseq2 --file locks/conda-osx-arm64.lock -y
```

Tarda unos 5 minutos y ocupa unos 2 GB: descarga e instala R y todos los paquetes de la práctica en un entorno llamado `deseq2`.

> **¿Para qué sirve `R_LIBS_USER=/dev/null`?** Si ya tenías R en el ordenador, tus paquetes personales podrían
> mezclarse con los del entorno durante la instalación y estropearla. Con eso se ignoran. Tu R de siempre no cambia.

> R, los paquetes y sus versiones están en `environment.yml`. Cada fichero de `locks/` fija además la versión
> exacta de todas sus dependencias, así tu entorno es idéntico al que se usó para escribir la guía y tus
> resultados coinciden con los suyos.

## Paso 4: Activar el entorno

```bash
mamba activate deseq2
```

## Paso 5: Verificar la instalación

```bash
bash tools/check_env.sh
```

Deberías ver seis líneas que empiezan por `ok`:
```
ok    R 4.5.3
ok    DESeq2 1.50.2
ok    clusterProfiler 4.18.4
ok    enrichplot 1.30.5
ok    org.Hs.eg.db 3.22.0
ok    all the packages of the analysis load
```

Si alguna empieza por `FAIL`, mira [Problemas comunes](#problemas-comunes).

**Ya está todo instalado. Siguiente paso: [02_GUIA_PRACTICA.md](02_GUIA_PRACTICA.md).**

---

## Uso diario

Cada vez que abras una terminal nueva, entra en la carpeta de la práctica y activa el entorno:

```bash
cd ~/rnaseq-deseq2-practical
mamba activate deseq2
```

Para desactivar:

```bash
mamba deactivate
```

---

## Problemas comunes

### `FAIL  the environment of the practical is not active`

No has activado el entorno en esta terminal:

```bash
mamba activate deseq2
```

### Alguna línea `FAIL` con el entorno activado

La instalación no terminó bien (se cortó la conexión, se interrumpió, o se creó con otro comando).
Borra el entorno y créalo de nuevo con el comando del paso 3, entero:

```bash
mamba deactivate
mamba env remove -n deseq2 -y
```

### `Segmentation fault` o `caught segfault` al cargar un paquete en R

Pasa si ya tenías otro R 4.5 en el ordenador con paquetes propios (en Mac, en `~/Library/R`) y cargas un
paquete por tu cuenta: el R del entorno encuentra primero los tuyos, que no están hechos para él.
El script de la práctica y `tools/check_env.sh` ya lo evitan. Si abres R tú, escribe esto antes de cargar nada:

```r
.libPaths(.Library)
```

Tu R de siempre y sus paquetes no cambian.

### "mamba activate" no funciona / Shell not initialized

```bash
# Solución temporal (hay que hacerlo cada vez)
eval "$(mamba shell hook --shell bash)"

# Solución permanente
mamba shell init --shell bash --root-prefix=~/miniforge3
# Cierra y abre una nueva terminal
```

### "command not found: mamba"

Cierra la terminal y abre una nueva. Si sigue igual, Miniforge no está instalado: vuelve al paso 1.

### "fatal: destination path 'rnaseq-deseq2-practical' already exists"

Ya habías descargado la práctica. Entra en la carpeta y sigue con el paso 3:

```bash
cd ~/rnaseq-deseq2-practical
```

---

## Plan B: usar Docker

Solo si el entorno no se instala en tu ordenador y [Problemas comunes](#problemas-comunes) no lo arregla.
Tendrás el mismo R y los mismos paquetes, pero dentro de un contenedor de Docker.

1. Instala [Docker Desktop](https://docs.docker.com/get-started/get-docker/) y ábrelo.
2. Entra en la carpeta de la práctica y descarga la imagen (1,2 GB). Se hace una sola vez:

   ```bash
   cd ~/rnaseq-deseq2-practical
   docker pull --platform linux/amd64 ghcr.io/acpicornell-teaching/rnaseq-deseq2-practical
   docker tag ghcr.io/acpicornell-teaching/rnaseq-deseq2-practical deseq2-practical
   ```

   Si la descarga falla, puedes construirla tú en su lugar (unos 5 minutos):
   `docker build --platform linux/amd64 -t deseq2-practical .`

3. Comprueba que funciona. Deberías ver las seis líneas `ok` del paso 5:

   ```bash
   docker run --rm --platform linux/amd64 --user "$(id -u):$(id -g)" \
       -v "$PWD":/practical deseq2-practical bash tools/check_env.sh
   ```

Con Docker no hay entorno que activar: sáltate `mamba activate deseq2` y, siempre desde la carpeta de la
práctica, cambia estos dos comandos de la guía.

En lugar de `Rscript scripts/deseq2_analysis.R`:

```bash
docker run --rm --platform linux/amd64 --user "$(id -u):$(id -g)" \
    -v "$PWD":/practical deseq2-practical Rscript scripts/deseq2_analysis.R
```

En lugar de `R`:

```bash
docker run --rm -it --platform linux/amd64 --user "$(id -u):$(id -g)" \
    -v "$PWD":/practical deseq2-practical
```

Los resultados aparecen igualmente en la carpeta `out/` de la práctica. En un Mac con Apple Silicon va algo
más lento que la instalación normal.
