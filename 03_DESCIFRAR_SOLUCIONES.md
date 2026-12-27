# Cómo descifrar las soluciones

Las respuestas están en `04_SOLUCIONES.md`, que se guarda **cifrado** con [git-crypt](https://github.com/AGWA/git-crypt).
Sin la clave es un fichero binario ilegible, tanto en GitHub como en tu copia. Después de la entrega de los
ejercicios recibirás la clave; con ella lo descifras en cuatro pasos.

## 1. Instala git-crypt

Con mamba, como el resto del software (ver [01_INSTALACION.md](01_INSTALACION.md)), en un entorno propio.
Si ya lo creaste para la práctica de cuantificación, solo tienes que activarlo (`mamba activate gitcrypt`):

```bash
mamba create -n gitcrypt -c conda-forge git-crypt
mamba activate gitcrypt
git-crypt --version
```

En Ubuntu o WSL2 también vale `sudo apt install git-crypt`.

## 2. Entra en la carpeta de la práctica

Es la carpeta que descargaste con `git clone` al instalar ([01_INSTALACION.md](01_INSTALACION.md), paso 2):

```bash
cd ~/rnaseq-deseq2-practical
git pull
```

Si no la tienes, o la bajaste como ZIP desde GitHub (así no sirve), descárgala ahora:

```bash
cd ~
git clone https://github.com/acpicornell-teaching/rnaseq-deseq2-practical.git
cd rnaseq-deseq2-practical
```

## 3. Guarda la clave en un fichero

Guárdala **fuera** de la carpeta del repositorio, por ejemplo en tu carpeta personal.

- Si recibes un fichero, cópialo como `~/clave.key`.
- Si recibes una línea de texto, conviértela en el fichero:

  ```bash
  echo 'TEXTO_RECIBIDO' | base64 --decode > ~/clave.key
  ```

## 4. Descifra

Dentro de la carpeta del repositorio:

```bash
git-crypt unlock ~/clave.key
```

Si todo va bien no imprime nada. Desde ese momento `04_SOLUCIONES.md` se lee como cualquier otro fichero:

```bash
less 04_SOLUCIONES.md
```

A partir de aquí, activa el entorno `gitcrypt` cada vez que uses git en esta carpeta.

## Si algo falla

| Mensaje | Qué hacer |
|---------|-----------|
| `Error: Working directory not clean.` | Has modificado algún fichero del repositorio. Ejecuta `git stash`, repite `git-crypt unlock ~/clave.key` y recupera tus cambios con `git stash pop` |
| `git-crypt: command not found` | Activa el entorno: `mamba activate gitcrypt` |
| `04_SOLUCIONES.md` sigue ilegible | Comprueba que ejecutas el comando dentro de la carpeta del repositorio y que la clave es la de este curso |
