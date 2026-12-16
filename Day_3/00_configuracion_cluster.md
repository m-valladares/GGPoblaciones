# 00. Configuración en el clúster

> **Uso de los datos.** Los datos de *Orestias* de este taller **no están publicados** y forman parte de una investigación en curso. Se entregan **solo para el trabajo de este curso**: por favor, no los compartas, no los subas a repositorios públicos y no los uses en otros trabajos, tesis o publicaciones. Si te interesan para otro fin, conversa con Pamela Morales. Al terminar el curso puedes borrar los archivos que descargaste a tu computador.

Antes de analizar, preparamos tres cosas: un nodo de cómputo, un ambiente con las herramientas y una carpeta de trabajo con los datos.

---

## 1. Pedir un nodo de cómputo (siempre primero)

El nodo de acceso (login) es compartido por todos los usuarios del clúster: **no se instalan programas ni se corren análisis ahí**. Pedimos recursos a SLURM y esperamos a que el prompt cambie (de `[usuario@leftraru1 ~]` o `[usuario@leftraru2 ~]` a `[usuario@gn003 ~]`):

```bash
srun -p mi100 --reservation=mi100_genom -n 1 -c 2 --mem=8G --time=03:00:00 --pty bash
```

- `-p mi100 --reservation=mi100_genom`: la partición y la reserva que el NLHPC habilitó para el curso. Es un solo nodo (`gn003`), con 128 núcleos y 503 GB de memoria, **compartido por todo el curso**.
- `-c 2 --mem=8G`: 2 núcleos y 8 GB por persona, para que alcance para todos al mismo tiempo. VCFtools usa un solo núcleo; PLINK2, ADMIXTURE (`-j2`) y pixy (`--n_cores 2`) aprovechan los dos. **No pidas más de lo indicado**: si alguien pide más, otra persona queda esperando.
- `--time=03:00:00`: la sesión dura 3 horas. Si se corta, vuelve a pedir el nodo y reactiva el ambiente (paso 3).
- El nodo tiene GPUs, pero no las usamos: no hace falta pedirlas (`--gres`).

> **Corre el `srun` solo, no junto con otros comandos.** Si pegas el `srun` y las líneas del ambiente al mismo tiempo, esas líneas se pierden mientras se abre la sesión en el nodo: el prompt cambia a `gn003`, pero el ambiente no queda activo (el prompt no empieza con `(filt_vcf)`). Espera a ver `gn003` y recién entonces corre las líneas del paso 3.

Si el prompt no cambia y aparece `queued and waiting for resources`, el nodo está lleno: espera un momento o avísale al equipo docente.

---

## 2. Crear el ambiente conda (solo la primera vez)

Creamos un ambiente aislado llamado `filt_vcf` e instalamos todas las herramientas **en un solo comando** (conda resuelve las dependencias una sola vez, lo que es bastante más rápido):

```bash
# Limpiar módulos anteriores y cargar Miniconda
module purge
module load miniconda3/24.7.1-zen4-5

# Crear el ambiente con las herramientas del día
conda create -n filt_vcf -c conda-forge -c bioconda bcftools vcftools htslib pixy -y
```

- **BCFtools** y **VCFtools**: manipulación, estadísticos y filtrado de VCF.
- **htslib**: trae `bgzip` y `tabix`, para comprimir e indexar VCF.
- **pixy**: cálculo de π teniendo en cuenta los sitios invariantes y los datos faltantes (guía 03).

Al final, conda muestra `To activate this environment, use: conda activate filt_vcf`. **No es un error**: el ambiente quedó creado. Para activarlo, sigue el paso 3.

<details>
<summary><strong>Usar el ambiente <code>filt_vcf</code> instalado en la cuenta <code>student28</code></strong></summary>

Para no sobrecargar el clúster (si todos crean el mismo ambiente a la vez, el NLHPC cierra las sesiones), **no instalaremos `filt_vcf` en cada cuenta**. El ambiente ya está instalado en la cuenta de una docente (`student28`) y lo usaremos desde ahí, indicando su **ruta completa**. Tienen permiso para usarlo, pero no para modificarlo.

Una vez dentro del nodo de cómputo (después del `srun`), ejecuten:

```bash
module purge
module load miniconda3/24.7.1-zen4-5
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /home/courses/student28/.conda/envs/filt_vcf
```

El *prompt* debería empezar con `(filt_vcf)`. Comprobemos que las herramientas responden y que vienen del ambiente de `student28`:

```bash
bcftools --version | head -1
vcftools --version
pixy --version

which bcftools vcftools pixy
```

Las tres rutas que muestra `which` deben empezar con `/home/courses/student28/.conda/envs/filt_vcf/bin/`.

**¿Por qué la ruta y no el nombre?** `conda activate filt_vcf` busca el ambiente solo en **su propia** cuenta (`/home/courses/SU_USUARIO/.conda/envs/`). Como el ambiente está en otra cuenta, hay que darle la ruta completa.

**Si les aparece un error:**
- `conda: command not found`: falta `module load miniconda3/24.7.1-zen4-5`.
- `Run 'conda init' before 'conda activate'`: falta la línea `source ...`. **No ejecuten `conda init`.**
- `activate does not accept more than one argument`: copiaron un comentario (`# ...`) al final de la línea estando en zsh (nodo login). Copien el comando sin el comentario.
- `Could not find conda environment` o `Permission denied`: revisen que la ruta esté bien escrita y avisen a un docente.

</details>

---

## 3. Activar el ambiente (cada vez que entres)

```bash
module load miniconda3/24.7.1-zen4-5
eval "$(conda shell.bash hook)"
conda activate filt_vcf      # el prompt debe empezar con (filt_vcf)

# Comprobar que las herramientas responden
bcftools --version | head -1
vcftools --version
pixy --version
```

- `eval "$(conda shell.bash hook)"` prepara la terminal para que `conda activate` funcione. Hay que ejecutarlo **cada vez que entras** al clúster o pides un nodo nuevo, antes de activar el ambiente.
- Si te saltas esa línea, aparece `CondaError: Run 'conda init' before 'conda activate'` y después `bcftools: command not found`. **No ejecutes `conda init`**: modifica tu `~/.bashrc` para que conda se active solo en cada inicio de sesión, lo que hace más lento entrar al clúster y puede chocar con los módulos del NLHPC. Basta con correr la línea `eval` y volver a activar.
- Cuando el ambiente está activo, el prompt empieza con `(filt_vcf)`.

---

## 4. Crear tu espacio de trabajo y traer los datos

```bash
# Ruta de los datos del curso
DATOS=/home/courses/student29/Day03/Data_15ind

mkdir -p ~/Day03/Resultados_Estudiante
cd ~/Day03/Resultados_Estudiante

# VCF de variantes, listas de individuos por población y metadatos
cp ${DATOS}/Orestias_15ind_variants.vcf.gz .
cp ${DATOS}/Ascotan.txt ${DATOS}/Carcote.txt ${DATOS}/Chungara.txt ${DATOS}/Lauca.txt .
cp ${DATOS}/metadatos_orestias.csv .

# VCF con todos los sitios (variables e invariantes), para calcular π en la guía 03
cp ${DATOS}/Orestias_allsites_filtered.vcf.gz ${DATOS}/Orestias_allsites_filtered.vcf.gz.tbi .

ls -lh
```

**¿Para qué sirve cada archivo?**

| Archivo | Qué contiene | Dónde se usa |
|---|---|---|
| `Orestias_15ind_variants.vcf.gz` | Los sitios variables (SNPs e indels) de los 60 peces, **sin filtrar**, recién salidos del llamado de variantes | Guía 01 (diagnóstico) y guía 02 (filtrado); de aquí salen los SNPs para F<sub>ST</sub>, PCA y ADMIXTURE |
| `Ascotan.txt`, `Carcote.txt`, `Chungara.txt`, `Lauca.txt` | La lista de los 15 peces de cada población, un nombre por línea | Para calcular por población: datos faltantes (guía 02), H<sub>o</sub> y π (guía 03), F<sub>ST</sub> (guía 04) |
| `metadatos_orestias.csv` | Una fila por pez: su nombre y la población a la que pertenece | En R, para colorear y agrupar los gráficos por población |
| `Orestias_allsites_filtered.vcf.gz` | **Todos** los sitios secuenciados, variables e invariantes (~3,3 millones), ya filtrados | Guía 03 (π) y guía 04 (d<sub>XY</sub>) con pixy |
| `Orestias_allsites_filtered.vcf.gz.tbi` | El **índice** del VCF anterior (hecho con `tabix`). Funciona como el índice de un libro: dice en qué parte del archivo comprimido está cada scaffold, para que los programas salten directo a una región sin leer los 3,3 millones de líneas | Lo necesita pixy, y también `bcftools` cuando se pide una región. Debe estar en la misma carpeta y con el mismo nombre que su VCF más `.tbi`; si se pierde, se rehace con `tabix -p vcf Orestias_allsites_filtered.vcf.gz` |

> ¿Por qué dos VCF? El de variantes es pequeño y basta para F<sub>ST</sub>, PCA y ADMIXTURE, que solo miran sitios variables. Para π y d<sub>XY</sub> hay que saber también cuántos sitios **no** variaron (el denominador): eso solo lo tiene el VCF con todos los sitios.

### Sobre el set de datos

Trabajaremos con **60 peces: 15 por población** (Ascotán, Carcote, Chungará y Lauca), seleccionados de un muestreo más grande. Usar el mismo número de individuos por población tiene dos ventajas:

- **Comparaciones justas:** H<sub>o</sub>, π y F<sub>ST</sub> se estiman mejor y se comparan directamente cuando todas las poblaciones tienen el mismo tamaño de muestra (la riqueza alélica, por ejemplo, aumenta con el número de individuos muestreados).
- **Análisis más rápidos** durante el práctico.

Cada archivo `.txt` de población tiene un ID de individuo por línea, por ejemplo:

```
ASC01
ASC02
ASC03
```

Desde aquí en adelante, **todos los comandos se corren dentro de `~/Day03/Resultados_Estudiante`**.

---

## 5. Descargar resultados a tu computador con VS Code

Varias guías terminan con un paso en RStudio, en tu computador. Para eso hay que descargar algunos archivos del clúster. Lo haremos directamente desde VS Code.

**Una sola vez:** en la ventana de VS Code conectada al clúster (como vimos el Día 1), abre tu carpeta de trabajo: `Ctrl+Shift+E` → **Open Folder** → `/home/courses/<tu_usuario>/Day03/Resultados_Estudiante` → **OK**. Así, en el panel de la izquierda (Explorador) verás los archivos que vas generando.

**Para descargar:**

1. En el Explorador, haz **clic derecho** sobre el archivo → **Download...**
2. Se abre una ventana de tu computador: elige la carpeta de destino (por ejemplo, `Day03_local\datos\01_diagnostico`) y presiona **Select Folder** (o **Seleccionar carpeta**).

**Varios archivos a la vez:** haz clic en el primero y **Ctrl+clic** en los demás (o **Shift+clic** en el último para seleccionar todos los que están entre medio). Luego clic derecho sobre cualquiera de los seleccionados → **Download...**

**Una carpeta completa:** clic derecho sobre la carpeta → **Download...** Se descarga la carpeta con todo su contenido (en tu computador queda como una subcarpeta del destino que elijas).

### Alternativa sin VS Code: descargar con la terminal

Si VS Code no se conecta, puedes descargar desde una terminal **de tu computador** (no del clúster). Cada guía (01a, 03a y 04a) trae los comandos exactos en un bloque plegable llamado *"Alternativa sin VS Code"*. La idea es siempre la misma:

1. **En el clúster**, juntar en una carpeta `descarga_XX` todo lo que hay que bajar, ya ordenado como debe quedar en `Day03_local\datos`.
2. **En tu computador**, bajar esa carpeta con un solo comando (pide tu contraseña una vez).

**Cómo abrir la terminal en tu carpeta `Day03_local`:**
- **Windows:** abre la carpeta `Day03_local` en el Explorador de archivos, haz clic derecho en un espacio vacío → **Abrir en Terminal** (o escribe `powershell` en la barra de direcciones y presiona Enter). Usa **`scp`**, que viene instalado en Windows 10 y 11. `rsync` no viene en Windows.
- **Mac o Linux:** abre la Terminal y entra a la carpeta con `cd` (por ejemplo, `cd ~/Documentos/Day03_local`). Puedes usar **`rsync`** o `scp`.

Detalles que importan:
- El clúster usa el **puerto 4603**: en `scp` se escribe `-P 4603` (P mayúscula); en `rsync`, `-e "ssh -p 4603"` (p minúscula).
- Cambia `studentXX` por tu usuario en las dos partes del comando (el usuario y la ruta `/home/courses/studentXX/...`).
- Si `leftraru1.nlhpc.cl` no responde, usa `leftraru2.nlhpc.cl`.
- La primera vez te preguntará si confías en el servidor (`Are you sure you want to continue connecting?`): escribe `yes`.

> **¿No ves un archivo que acabas de crear?** El Explorador a veces no se actualiza solo. Pasa el mouse sobre el título de la carpeta (arriba, en el Explorador) y presiona el ícono de **actualizar** (flecha circular).


---

## 6. Si se corta internet o VS Code no se puede reconectar

> **Por qué esta sección es importante.** Cada vez que empiezas una sesión nueva en el clúster se pierde todo lo que habías preparado: el nodo de cómputo (`srun`), el ambiente de conda y los módulos cargados. Una sesión nueva empieza cuando se corta internet (aunque VS Code se reconecte solo), cuando cierras VS Code o la terminal, cuando vuelves al día siguiente o cuando se acaba el tiempo del `srun` (3 horas). Si después de eso corres un comando y aparece `command not found`, casi siempre es por esto.

Antes de seguir, vuelve a preparar todo en este orden.

**1. Pide de nuevo el nodo de cómputo** (solo esta línea, y espera a que el prompt muestre `gn003`):

```bash
srun -p mi100 --reservation=mi100_genom -n 1 -c 2 --mem=8G --time=03:00:00 --pty bash
```

**2. Activa el ambiente de conda y vuelve a tu carpeta de trabajo.** Esto recupera VCFtools, bcftools y pixy:

```bash
module load miniconda3/24.7.1-zen4-5
eval "$(conda shell.bash hook)"
conda activate filt_vcf
cd ~/Day03/Resultados_Estudiante
```

**3. Si ibas en el paso 8 de la guía 02 o en la guía 04, carga también PLINK 2 y ADMIXTURE.** Estos dos programas no están en el ambiente de conda, sino que son módulos del clúster:

```bash
ml intel/2022.00
ml PLINK/2.00-linux-avx2
ml ADMIXTURE/1.3.0-x86_64
```

Qué necesita cada guía:

| Guía | Programas | Qué cargar al reconectarte |
|---|---|---|
| 01a, 02a (pasos 0–7), 03a | VCFtools, bcftools, pixy | Pasos 1 y 2 |
| 02a (paso 8), 04a | Además, PLINK 2 y ADMIXTURE | Pasos 1, 2 y 3 |

Tus archivos no se pierden: todo lo que ya generaste sigue en `~/Day03/Resultados_Estudiante`. Solo hay que volver a preparar la terminal y continuar desde el comando en que ibas.

Si en ese momento estaba corriendo un comando (por ejemplo, un filtro de vcftools), se interrumpió: vuelve a correrlo, porque el archivo de salida puede haber quedado incompleto.

**Si VS Code no se puede reconectar** y aparece un error como este:

```
Failed to connect to the remote extension host server (Error: CodeError(AsyncPipeFailed(...No such file or directory...)))
```

quedó algo "colgado" de la conexión anterior en el nodo de acceso donde estabas. El clúster tiene más de un nodo de acceso, y **tus archivos son los mismos en todos**, así que basta con conectarte por otro:

1. En VS Code: `F1` → **Remote-SSH: Connect to Host...**
2. En vez de elegir la conexión de siempre, **escribe** la dirección de un nodo de acceso específico, cambiando `studentXX` por tu usuario:
   ```
   studentXX@leftraru2.nlhpc.cl:4603
   ```
   Si el problema fue en `leftraru2`, usa `leftraru1.nlhpc.cl` en su lugar.
3. Escribe tu contraseña. Después vuelve a abrir tu carpeta de trabajo (`Ctrl+Shift+E` → **Open Folder** → `/home/courses/studentXX/Day03/Resultados_Estudiante`).

Si tampoco funciona, prueba `F1` → **Remote-SSH: Kill VS Code Server on Host...**, elige la conexión que estabas usando y vuelve a conectarte. Si sigue sin funcionar, avísale al equipo docente.
