# Ambiente de trabajo: cómo instalamos los programas del curso

**Objetivo:** entender cómo se preparó el software de los prácticos de Paulo (ROH, fastsimcoal2 y selección) y poder replicarlo en tu propio servidor o en una cuenta propia del NLHPC.
Prueba
 ---

## 1. ¿Qué es un ambiente y por qué usamos uno?

Un **ambiente conda** es una carpeta que contiene programas y librerías con versiones específicas, aislados del resto del sistema. Sirve para tres cosas:

- **Reproducibilidad:** todos usamos la misma versión de cada programa (por ejemplo, `bcftools 1.21`).
- **No necesitas permisos de administrador:** todo se instala en tu cuenta, no en el sistema.
- **Evitar conflictos:** un programa que necesita Python 3.11 no choca con otro que necesita una versión distinta.

En este curso, todo el software está en un solo ambiente compartido, ubicado en la cuenta del instructor:

```
/home/courses/student26/bin_taller/env_ggp
```

Ustedes solo lo **activan**; no necesitan instalar nada.

## 2. Activar el ambiente (lo harán al inicio de cada práctico)

```bash
module load miniconda3
eval "$(conda shell.bash hook)"
conda activate /home/courses/student26/bin_taller/env_ggp
```

> [!WARNING]
> **Primero el nodo, después el ambiente.** Estas líneas se corren **después** de pedir el nodo de cómputo con `srun` y de que el prompt cambie de `leftraru` a `gn0XX`. Si se pegan junto con el `srun` en un solo bloque, se ejecutan antes de que se abra la sesión en el nodo y se pierden: el prompt aparece sin `(…env_ggp)` y los programas dicen `command not found`. Si pasa, basta con volver a correr el bloque ya dentro del nodo. Lo mismo si la sesión se corta por tiempo (`DUE TO TIME LIMIT`): hay que pedir el nodo de nuevo y reactivar el ambiente.

¿Qué hace cada línea?

1. `module load miniconda3`: carga conda, que en el NLHPC está disponible como módulo.
2. `eval "$(conda shell.bash hook)"`: prepara la terminal para poder usar `conda activate`. Sin esta línea aparece el error `Run 'conda init' before 'conda activate'`.
3. `conda activate …`: activa el ambiente. Desde ahora, `bcftools`, `RAiSD`, `pixy`, `Rscript`, etc. son las versiones del curso.

Para verificar:

```bash
which bcftools        # debe apuntar a .../env_ggp/bin/bcftools
bcftools --version | head -1
```

## 3. Cómo lo construimos (para replicarlo en tu servidor)

### 3.1 Crear el ambiente

```bash
conda create -y --override-channels -p /RUTA/A/TU/CARPETA/env_ggp \
    -c conda-forge -c bioconda \
    bcftools=1.21 htslib bedtools sweepfinder2 fastsimcoal2 \
    pixy msprime python=3.11 numpy pandas scipy gsl make gcc \
    r-base r-ggplot2 r-dplyr r-readr r-tidyr r-mass
```

- `-p` crea el ambiente en una **ruta** que tú eliges (en vez de un nombre en tu carpeta personal). Así se puede compartir con otros usuarios.
- `-c conda-forge -c bioconda` son los **canales**, los repositorios desde donde se descargan los paquetes. Bioconda tiene la mayoría del software de bioinformática.
- `--override-channels` le dice a conda que use **solo** esos dos canales.

> **Error frecuente 1: `CondaToSNonInteractiveError: Terms of Service have not been accepted`**
> Desde 2025, los canales por defecto de Anaconda (`defaults`) exigen aceptar términos de servicio. No los necesitamos: con `--override-channels` conda usa solo conda-forge y bioconda, que son libres.

> **Error frecuente 2: `PackagesNotFoundError`**
> No todos los programas están en bioconda. En nuestro caso, RAiSD no estaba, así que lo compilamos a mano (siguiente paso). Para revisar si un programa existe en bioconda: `conda search -c bioconda NOMBRE`.

### 3.2 Compilar un programa que no está en conda: RAiSD

```bash
conda activate /RUTA/A/TU/CARPETA/env_ggp
cd /RUTA/A/TU/CARPETA
git clone https://github.com/alachins/raisd.git
cd raisd

# RAiSD necesita la librería GSL: le indicamos que use la del ambiente
export CPATH=$CONDA_PREFIX/include LIBRARY_PATH=$CONDA_PREFIX/lib LD_LIBRARY_PATH=$CONDA_PREFIX/lib
./install-RAiSD.sh

# Copiamos el ejecutable dentro del ambiente para que quede en el PATH
cp bin/release/RAiSD $CONDA_PREFIX/bin/
RAiSD -h | head -3
```

`$CONDA_PREFIX` es una variable que conda define automáticamente con la ruta del ambiente activo.

### 3.3 Guardar la "receta" del ambiente

Una vez que todo funciona, exportamos la lista exacta de paquetes y versiones:

```bash
conda env export --no-builds | grep -v "^prefix:" > env_ggp.yml
```

El archivo `env_ggp.yml` está en este repositorio.

### 3.4 Compartir el ambiente con otros usuarios

Para que otras cuentas usen un ambiente que está en la tuya, necesitan permiso para **leer** y **ejecutar** sus archivos, pero no para modificarlos:

```bash
chmod -R go+rX,go-w /RUTA/A/TU/CARPETA/env_ggp
```

La `X` mayúscula da permiso de ejecución solo a lo que ya es ejecutable y a las carpetas, y `go-w` impide que otros escriban. Lo mismo vale para las carpetas de datos compartidos.

> **Error frecuente 3: `PermissionError` con archivos compartidos.** Algunos programas modifican archivos de entrada sin avisar. pixy, por ejemplo, actualiza la fecha del índice (`.tbi`) del VCF, y eso solo lo puede hacer el dueño del archivo. Si el VCF está en una carpeta de solo lectura, cada usuario debe trabajar con un enlace al VCF y una copia propia del índice (ver el práctico de PBS). Para ver el error completo de pixy, agreguen `--debug`.

## 4. Recrear el ambiente en tu servidor o cuenta del NLHPC

```bash
module load miniconda3            # en el NLHPC; en otro servidor, usa tu instalación de conda
eval "$(conda shell.bash hook)"
conda env create --override-channels -c conda-forge -c bioconda -f env_ggp.yml -p ~/envs/env_ggp
conda activate ~/envs/env_ggp
```

Luego repite el paso 3.2 para compilar RAiSD.

**Buenas prácticas:**

- Crea un ambiente por proyecto, no instales todo en `base`.
- Guarda el `.yml` junto con tus scripts: es parte de tus métodos y te permite (a ti o a un revisor) reproducir el análisis años después.
- Anota en tus métodos las versiones de los programas (`bcftools --version`, `RAiSD -h`, etc.).
