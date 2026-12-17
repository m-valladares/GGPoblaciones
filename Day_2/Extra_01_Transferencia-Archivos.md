# Extras: trabajos en el clúster, transferencia de archivos y VS Code

Esta guía reúne tres cosas que les servirán durante todo el curso (y después):

- **Parte A:** cómo ver qué trabajos tienen corriendo en el clúster y cómo cancelarlos.
- **Parte B:** cómo copiar archivos entre su computador y el clúster con `cp`, `scp` y `rsync`.
- **Parte C:** qué hacer si VS Code se queda "pegado" al conectarse al clúster: cómo borrar su instalación en el clúster para que se reinstale limpia.

---

# Parte A. Ver y cancelar sus trabajos

## A.1 ¿Por qué importa?

El nodo del curso (`gn003`) tiene **128 cores para unas 30 personas**, y cada `srun` o `sbatch` usa 4. Si se les suspende el computador, se corta el WiFi o cierran la terminal sin escribir `exit`, el `srun` puede **seguir corriendo en el clúster**, reteniendo sus 4 cores hasta que se cumpla el tiempo pedido (`--time`). Con unas pocas sesiones olvidadas, el resto del curso se queda sin recursos.

## A.2 Ver sus trabajos

Ejecuten estos comandos en el **nodo login** del clúster (el *prompt* dice `leftraru1`, `leftraru2`…). También funcionan dentro de un `srun`.

```bash
squeue -a --me
```

Ejemplo de salida:

```
             JOBID PARTITION     NAME     USER ST       TIME  NODES NODELIST(REASON)
          19409790     mi100     bash student2  R       3:59      1 gn003
```

- `JOBID`: número del trabajo (lo necesitan para cancelarlo).
- `NAME`: `bash` es una sesión interactiva de `srun`; un `sbatch` muestra el nombre que le dieron con `#SBATCH -J`.
- `ST`: estado. `R` = corriendo (*running*); `PD` = esperando recursos (*pending*).
- `TIME`: cuánto tiempo lleva.

**Usen siempre `-a`.** La partición del curso (`mi100`) está configurada como **oculta** en el NLHPC, y `squeue` sin `-a` no muestra sus trabajos, ni siquiera los propios: responde solo con el encabezado, como si no tuvieran nada corriendo. La opción `--me` muestra solo los trabajos de su usuario (equivale a `-u $USER`).

Una versión con columnas más claras (usuario completo, estado en palabras y CPUs):

```bash
squeue -a --me -o "%.10i %.12j %.8T %.10M %.4C %R"
```

Para ver también los trabajos que **ya terminaron** hoy (y si terminaron bien, fallaron o fueron cancelados):

```bash
sacct -X --starttime today --format=JobID,JobName,State,Elapsed,AllocCPUS
```

## A.3 Cancelar trabajos

```bash
# Cancelar UN trabajo (reemplacen por su JOBID)
scancel 19409790

# Cancelar TODOS sus trabajos (srun y sbatch)
scancel -u $USER
```

Si ejecutan `scancel -u $USER` estando **dentro** de un `srun`, también se cancela esa sesión: verán un mensaje como `CANCELLED ... DUE to SIGNAL Terminated` y volverán al nodo login. Es normal.

Ojo: `scancel -u $USER` también cancela los `sbatch` que estén corriendo (por ejemplo, un mapeo o un llamado de variantes). Si tienen uno que quieren conservar, cancelen las sesiones viejas una por una con `scancel JOBID`.

## A.4 Rutina recomendada

Cada vez que vuelvan de una pausa, se reconecten después de un corte o abran una terminal nueva, **antes de pedir un `srun`**:

1. Revisen dónde están: `hostname`. Si dice `gn003`, ya están en el nodo de cómputo y no necesitan otro `srun`.
2. Revisen sus trabajos: `squeue -a --me`.
3. Si aparece un `bash` de una sesión anterior que ya no usan, cancélenlo: `scancel JOBID`.
4. Recién entonces pidan su `srun`.

Y al terminar de trabajar en un nodo de cómputo, salgan siempre con `exit`: eso libera los recursos de inmediato.

---

# Parte B. Transferir archivos: `cp`, `scp` y `rsync`

Durante el curso todo el trabajo ocurre en el clúster, pero tarde o temprano querrán **llevarse algo a su computador**: un reporte de MultiQC para abrirlo en el navegador, un VCF filtrado para analizarlo en R, los gráficos de un análisis o una carpeta completa de resultados. También puede pasar lo contrario: **subir** al clúster un script o una tabla que prepararon en su computador.

Esta parte explica tres comandos para copiar archivos, cuándo usar cada uno y cómo evitar los errores más comunes.

---

## B.1 Antes de empezar: ¿dónde se escribe cada comando?

Esta es la confusión más frecuente. **Las transferencias entre su computador y el clúster se ejecutan desde la terminal de su propio computador**, no desde la sesión del clúster.

| Si quieren... | Abran la terminal en... |
|:--|:--|
| Copiar archivos **dentro del clúster** (de una carpeta a otra) | El clúster (`cp`) |
| **Descargar** del clúster a su computador | Su computador (`scp` o `rsync`) |
| **Subir** de su computador al clúster | Su computador (`scp` o `rsync`) |

¿Por qué? Su computador puede "ver" al clúster (sabe su dirección: `leftraru.nlhpc.cl`), pero el clúster no puede ver su computador: su computador no tiene una dirección pública ni un servidor SSH esperando conexiones.

Una forma rápida de saber dónde están: miren el *prompt*. Si dice `[student25@leftraru1]`, están en el clúster. Si dice el nombre de su computador (por ejemplo, `MacBook-Pro-de-Ana ~ %`), están en su computador. Si están en el clúster, escriban `exit` o abran una pestaña nueva de la terminal.

> **En Windows:** desde Windows 10 en adelante, la terminal (PowerShell) trae `ssh` y `scp`. `rsync` no viene incluido; para usarlo necesitan WSL (*Windows Subsystem for Linux*) o MobaXterm. También pueden usar programas gráficos como **WinSCP** o **FileZilla** (protocolo SFTP, puerto 4603).

---

## B.2 Los tres comandos en una tabla

| | `cp` | `scp` | `rsync` |
|:--|:--|:--|:--|
| **Copia entre...** | Carpetas de **la misma máquina** | Dos máquinas, por SSH | La misma máquina **o** dos máquinas por SSH |
| **¿Si se corta?** | Hay que repetir todo | Hay que repetir todo | Retoma: solo copia lo que falta |
| **¿Copia lo que ya está igual?** | Sí, todo de nuevo | Sí, todo de nuevo | No: compara y copia solo lo nuevo o modificado |
| **Vista previa sin copiar** | No | No | Sí (`-n`) |
| **Filtrar archivos** | Solo con comodines (`*.html`) | Solo con comodines | Sí (`--include`, `--exclude`) |
| **Ideal para** | Organizar archivos en el clúster | Uno o pocos archivos pequeños | Carpetas, archivos grandes, sincronizar |

La idea central: **`cp` copia "aquí"; `scp` copia "allá", de una sola vez; `rsync` sincroniza de forma inteligente.**

---

## B.3 `cp`: copiar dentro de la misma máquina

Ya lo usamos en el curso para copiar datos y scripts desde la cuenta `student24` a la de cada uno:

```bash
# Un archivo
cp /home/courses/student24/Day02/scripts/fbayes_droso.sbatch /home/courses/$USER/Day02/scripts/

# Una carpeta completa: -r (recursivo)
cp -r /home/courses/student24/Day02_Backup/VCF /home/courses/$USER/Day02/
```

`cp` no sabe nada de redes: origen y destino tienen que estar en el mismo sistema de archivos. Por eso **no sirve para descargar** del clúster a su computador.

---

## B.4 `scp`: copiar entre máquinas, de una sola vez

`scp` (*secure copy*) usa la misma conexión segura que `ssh`. Su sintaxis es la de `cp`, pero una de las rutas lleva delante `usuario@servidor:`.

```
scp [opciones] ORIGEN DESTINO
```

```bash
# Descargar un archivo del clúster a la carpeta actual de su computador (el "." final)
scp -P 4603 student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/QC_post/multiqc/multiqc_report.html .

# Descargar una carpeta completa: -r
scp -P 4603 -r student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/VCF ~/Desktop/

# Subir un archivo de su computador al clúster
scp -P 4603 mi_script.sh student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/scripts/
```

Reemplacen `student25` por su usuario en las dos partes del comando.

**Ojo con el puerto:** `ssh` usa `-p 4603` (minúscula), pero `scp` usa **`-P 4603` (mayúscula)**. Si usan la minúscula, `scp` no se conecta, porque intenta el puerto por defecto (22), que el NLHPC no usa.

Limitación de `scp`: si la descarga se corta a la mitad (se cayó el WiFi, se suspendió el computador), hay que empezar desde cero. Y si la repiten, vuelve a copiar todo, aunque ya lo tengan.

---

## B.5 `rsync`: la herramienta recomendada

`rsync` compara origen y destino antes de copiar, y **solo transfiere lo que falta o cambió**. Si una descarga se interrumpe, basta con volver a ejecutar el mismo comando.

### B.5.1 Sintaxis básica

```
rsync [opciones] ORIGEN DESTINO
```

```bash
# Descargar la carpeta VCF del clúster al Escritorio de su computador
rsync -avh --progress -e "ssh -p 4603" \
  student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/VCF \
  ~/Desktop/
```

Qué significa cada opción:
- `-a` (*archive*): copia carpetas completas (recursivo) y conserva fechas y permisos. Es la opción que casi siempre se usa.
- `-v` (*verbose*): muestra qué archivos va copiando.
- `-h` (*human-readable*): tamaños en KB, MB, GB en lugar de bytes.
- `--progress`: muestra el avance de cada archivo.
- `-e "ssh -p 4603"`: le dice a `rsync` que se conecte por SSH usando el puerto del NLHPC.

### B.5.2 La regla de la barra final `/`

En `rsync`, una barra al final de la **carpeta de origen** cambia el resultado:

| Comando | Resultado en su computador |
|:--|:--|
| `rsync -a ...:/home/courses/student25/Day02/VCF ~/Desktop/` | `~/Desktop/VCF/archivo.vcf.gz` (copia **la carpeta**) |
| `rsync -a ...:/home/courses/student25/Day02/VCF/ ~/Desktop/` | `~/Desktop/archivo.vcf.gz` (copia **el contenido** de la carpeta) |

Una forma de recordarlo: **sin barra = "la caja"; con barra = "lo que hay dentro de la caja"**. Si no están seguros, usen primero la vista previa (siguiente sección).

### B.5.3 Vista previa: `-n` (*dry run*)

Antes de una transferencia grande, agreguen `-n` para ver **qué se copiaría, sin copiar nada**:

```bash
rsync -avhn -e "ssh -p 4603" \
  student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/VCF \
  ~/Desktop/
```

Si la lista se ve bien, ejecuten el mismo comando sin la `n`.

### B.5.4 Copiar solo algunos archivos

Muchas veces no necesitan la carpeta entera. Por ejemplo, para bajar **solo los reportes HTML** de FastQC y MultiQC, sin los `.zip`:

```bash
rsync -avh --progress -e "ssh -p 4603" \
  --include='*/' --include='*.html' --exclude='*' \
  student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/QC_post \
  ~/Desktop/
```

Las reglas se leen en orden y gana la primera que coincide:
1. `--include='*/'`: entrar a todas las subcarpetas.
2. `--include='*.html'`: copiar los archivos `.html`.
3. `--exclude='*'`: todo lo demás, no.

Otro uso típico es **excluir** lo pesado:

```bash
# Toda la carpeta Day02, excepto los FASTQ y los BAM
rsync -avh --progress -e "ssh -p 4603" \
  --exclude='*.fastq.gz' --exclude='*.bam' --exclude='*.bam.bai' \
  student25@leftraru.nlhpc.cl:/home/courses/student25/Day02 \
  ~/Desktop/GGP3/
```

### B.5.5 Retomar una descarga interrumpida

Si se cortó la conexión, ejecuten **exactamente el mismo comando** otra vez. `rsync` revisa qué ya está completo y sigue con lo que falta. Para archivos grandes (un BAM, un VCF de varios GB), agreguen `--partial`, que conserva el pedazo ya descargado en vez de borrarlo:

```bash
rsync -avh --progress --partial -e "ssh -p 4603" \
  student25@leftraru.nlhpc.cl:/home/courses/student25/Day02/VCF/Dsuzukii_chr1_final.vcf.gz \
  ~/Desktop/
```

### B.5.6 Subir archivos al clúster

Se invierte el orden: primero su computador (origen), después el clúster (destino).

```bash
rsync -avh --progress -e "ssh -p 4603" \
  ~/Desktop/mis_scripts/ \
  student25@leftraru.nlhpc.cl:/home/courses/student25/mis_scripts/
```

### B.5.7 `rsync` también funciona dentro del clúster

Sin `usuario@servidor:` ni `-e`, `rsync` copia entre carpetas de la misma máquina, como `cp`, pero con todas sus ventajas (retomar, vista previa, filtros):

```bash
rsync -avh /home/courses/student24/Day02_Backup/VCF /home/courses/$USER/Day02/
```

---

## B.6 Escribir menos: un alias en `~/.ssh/config`

Escribir `-e "ssh -p 4603" student25@leftraru.nlhpc.cl:` en cada comando es largo y fácil de equivocar. En **su computador** pueden crear (o editar) el archivo `~/.ssh/config` y agregar:

```
Host nlhpc
    HostName leftraru.nlhpc.cl
    User student25
    Port 4603
    ServerAliveInterval 30
    ServerAliveCountMax 3
    ControlMaster auto
    ControlPath ~/.ssh/cm-%C
    ControlPersist 10m
```

(Reemplacen `student25` por su usuario.)

Con eso, los comandos quedan así:

```bash
ssh nlhpc                                              # conectarse
scp nlhpc:/home/courses/student25/Day02/VCF/archivo.vcf.gz .   # scp, sin -P
rsync -avh --progress nlhpc:/home/courses/student25/Day02/VCF ~/Desktop/   # rsync, sin -e
```

Además, `ControlMaster` hace que la conexión se **reutilice**: la segunda terminal, el `scp` o el `rsync` entran por la misma conexión ya abierta en vez de abrir una nueva. Esto es importante en el NLHPC: si desde una misma red llegan muchas conexiones nuevas en poco tiempo, el clúster bloquea por un rato esa dirección IP (y, en una sala de clases, a todas las personas conectadas a esa red).

VS Code también reconoce este alias: en *Remote-SSH* aparecerá `nlhpc` en la lista de servidores.

---

## B.7 Buenas prácticas

- **Descarguen resultados, no datos crudos.** Los FASTQ y BAM pesan GB; casi nunca los necesitan en su computador. Los reportes HTML, tablas, VCF filtrados y gráficos pesan poco.
- **Revisen el tamaño antes de descargar**, desde el clúster:
  ```bash
  du -sh /home/courses/$USER/Day02/*
  ```
- **Una transferencia a la vez.** Lanzar muchos `scp` o `rsync` en paralelo no lo hace más rápido (comparten la misma red) y aumenta el riesgo de que el clúster bloquee la conexión.
- **Usen `-n` antes de transferencias grandes**, sobre todo cuando suben archivos: un error en la barra final o en la ruta de destino puede dejar archivos en el lugar equivocado.
- **Verifiquen archivos importantes** comparando su suma de verificación en ambos lados:
  ```bash
  md5sum archivo.vcf.gz      # en el clúster
  md5 archivo.vcf.gz         # en macOS
  md5sum archivo.vcf.gz      # en Linux o WSL
  ```
  Si los dos valores son idénticos, el archivo llegó completo.
- **En macOS recientes**, el comando `rsync` puede ser `openrsync`, una versión compatible pero con menos opciones (por ejemplo, no tiene `--info=progress2`). Las opciones de esta guía funcionan en ambas. Pueden revisar cuál tienen con `rsync --version`.
- **Para archivos chicos y ocasionales**, VS Code conectado por Remote-SSH permite descargar con clic derecho sobre el archivo → *Download…*. Para carpetas o archivos grandes, usen `rsync`.

---

## B.8 Resumen rápido

```bash
# Dentro del clúster
cp archivo destino/                     # un archivo
cp -r carpeta destino/                  # una carpeta

# Desde SU computador (descargar)
scp -P 4603 usuario@leftraru.nlhpc.cl:/ruta/archivo .
rsync -avh --progress -e "ssh -p 4603" usuario@leftraru.nlhpc.cl:/ruta/carpeta ~/Desktop/

# Desde SU computador (subir)
scp -P 4603 archivo usuario@leftraru.nlhpc.cl:/ruta/destino/
rsync -avh --progress -e "ssh -p 4603" carpeta/ usuario@leftraru.nlhpc.cl:/ruta/destino/

# Vista previa con rsync (no copia nada)
rsync -avhn ...
```

| Error frecuente | Causa | Solución |
|:--|:--|:--|
| `ssh: connect to host ... port 22: Connection refused` o se queda esperando | Falta el puerto | `scp -P 4603` / `rsync -e "ssh -p 4603"` |
| `No such file or directory` en su propia ruta | Ejecutaron el comando **en el clúster** | Salgan (`exit`) o abran otra pestaña en su computador |
| La carpeta quedó "duplicada" (`VCF/VCF/`) o los archivos quedaron sueltos | Barra final `/` en el origen | Revisen la regla de la sección B.5.2 y usen `-n` |
| `Permission denied` al subir | Ruta de destino que no es suya | Suban solo dentro de `/home/courses/SU_USUARIO/` |
| `Connection reset by peer` tras muchos intentos | El clúster bloqueó temporalmente su IP | Esperen 15–30 minutos; usen el alias con `ControlMaster` |

### Glosario

- **SSH** (*Secure Shell*): protocolo para conectarse de forma cifrada a otra máquina. `scp` y `rsync` lo usan por debajo.
- **Puerto**: "puerta" numerada de un servidor por la que entra cada servicio. SSH usa normalmente el 22; el NLHPC usa el **4603**.
- **Ruta absoluta**: ruta que empieza en `/` (por ejemplo, `/home/courses/student25/Day02`); funciona desde cualquier carpeta.
- **Origen / destino**: en `cp`, `scp` y `rsync`, siempre se escribe primero **de dónde** y después **hacia dónde**.
- **Dry run** (`-n`): ejecución de prueba que muestra lo que haría el comando, sin hacerlo.

---

# Parte C. VS Code no se conecta al clúster: reinstalar el servidor remoto

## C.1 ¿Qué es lo que se rompe?

Cuando VS Code se conecta al clúster con la extensión **Remote-SSH**, instala en su cuenta un pequeño programa, el **servidor de VS Code**, en la carpeta oculta `~/.vscode-server` (dentro de `/home/courses/SU_USUARIO/`). Ese servidor es el que abre las terminales, muestra los archivos y ejecuta las extensiones del lado del clúster.

Si la conexión se corta mientras se instala o actualiza (WiFi inestable, computador suspendido, varias ventanas conectándose a la vez), esa carpeta puede quedar **incompleta o corrupta**. Los síntomas típicos son:

- VS Code se queda en un loop de "Setting up SSH Host…" o "Opening Remote…" y nunca termina de conectar.
- Aparecen errores como `Could not establish connection`, `XHR failed`, `Server did not start successfully` o `The VS Code Server failed to start`.
- Se conecta, pero la terminal o el explorador de archivos no cargan.

En la mayoría de los casos, la solución es **borrar la carpeta `~/.vscode-server` y dejar que VS Code la vuelva a instalar**. No se pierde ningún archivo de trabajo: esa carpeta solo contiene el programa de VS Code y sus extensiones del lado remoto. Sus datos, scripts y resultados (`Day02`, `Day04`, etc.) no se tocan.

## C.2 Primera opción: desde el mismo VS Code

Si VS Code todavía responde (aunque no logre conectar), prueben esto antes de usar la terminal:

1. Abran la paleta de comandos: `Ctrl + Shift + P` (Windows/Linux) o `Cmd + Shift + P` (macOS).
2. Escriban y ejecuten **`Remote-SSH: Kill VS Code Server on Host...`** y elijan el clúster. Esto detiene los procesos que quedaron colgados.
3. Si sigue sin conectar, ejecuten **`Remote-SSH: Uninstall VS Code Server from Host...`**, que borra la instalación remota.
4. Conéctense de nuevo: VS Code reinstala el servidor automáticamente.

## C.3 Segunda opción: borrarlo desde la terminal

Si VS Code no responde o la opción anterior no funcionó:

**1. Cierren VS Code por completo** en su computador (todas las ventanas). Si queda abierto, intentará reconectarse mientras borran la carpeta.

**2. Conéctense al clúster desde una terminal normal** (Terminal en macOS/Linux, PowerShell en Windows), **no** desde VS Code:

```bash
ssh -p 4603 SU_USUARIO@leftraru.nlhpc.cl
```

**3. Detengan los procesos de VS Code que hayan quedado corriendo** en el nodo login:

```bash
hostname
ps -u $USER -o pid,cmd | grep -i vscode | grep -v grep
pkill -u $USER -f vscode-server
```

`ps` muestra si hay procesos de VS Code; `pkill` los termina (solo los suyos, nunca los de otras personas). El clúster tiene más de un nodo login (`leftraru1`, `leftraru2`…): si VS Code se había conectado a uno distinto del que les tocó ahora, puede que `ps` no muestre nada. No es grave: el paso siguiente igual soluciona el problema.

**4. Revisen cuánto ocupa la carpeta y bórrenla:**

```bash
du -sh ~/.vscode-server
rm -rf ~/.vscode-server
ls -a ~ | grep vscode
```

Si el último comando no muestra nada, la carpeta se borró. Ojo: `rm -rf` borra sin preguntar y sin papelera. Escriban la ruta **exactamente** como aparece arriba (con el punto: `~/.vscode-server`).

**5. Salgan del clúster** con `exit`.

**6. Abran VS Code y conéctense de nuevo** con Remote-SSH, como lo hicimos el primer día. La primera conexión tarda uno o dos minutos, porque VS Code descarga e instala otra vez su servidor. Si usaban extensiones en el clúster (por ejemplo, la de Python o la de R), deberán volver a instalarlas desde el panel de extensiones, en la sección del clúster ("SSH: leftraru…").

## C.4 Recomendaciones para que no vuelva a pasar

- **Una sola ventana de VS Code conectada al clúster.** Cada ventana abre sus propias conexiones; varias ventanas a la vez se estorban durante la instalación y aumentan el riesgo de que el clúster bloquee la conexión.
- **No cierren el computador ni cambien de red** mientras VS Code dice "Setting up SSH Host…" (la instalación del servidor).
- **Cierren VS Code cuando no lo usen.** Deja procesos corriendo en el nodo login aunque no estén escribiendo nada.
- **Si en una clase a muchas personas les falla a la vez, reconéctense por turnos**, no todos al mismo tiempo: muchas instalaciones simultáneas desde la misma red pueden hacer que el NLHPC bloquee temporalmente la IP de la sala.
- **Si nada de esto funciona**, sigan trabajando desde una terminal normal con `ssh` (todo lo del curso se puede hacer así) y avisen a un docente.
