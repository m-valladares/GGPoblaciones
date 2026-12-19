# Guía Práctica: Ensamblaje, Anotación y Extracción de Genes del Cloroplasto (*Betula pendula*)

## 1. Introducción: ¿Qué secuencias estamos trabajando?

En esta sesión práctica ensamblaremos el genoma del cloroplasto (**plastoma**) de ***Betula pendula*** (abedul común) a partir de datos de secuenciación masiva de próxima generación (Illumina *paired-end*) obtenidos de NCBI SRA (accesión **`SRR12432425`**).

### El truco del *subsampling* (o "thineo")
Los datos crudos de secuenciación de genoma completo (WGS) contienen millones de lecturas. Sin embargo, en una célula vegetal hay **cientos o miles de copias del genoma del cloroplasto** por cada copia del genoma nuclear. Por lo tanto, no necesitamos procesar el archivo completo:

* Previamente se aplicó un **submuestreo aleatorio (*thinning*)** utilizando `seqtk` (`seqtk sample -s100`) para conservar **2 millones de lecturas *paired-end***.
* **¿Por qué hacemos esto?** Con 2 millones de lecturas seguimos obteniendo una cobertura altísima (>100x para el cloroplasto), pero reducimos drásticamente el tiempo de cómputo (de horas a ~3–5 minutos) y el uso de memoria RAM.

### Flujo de trabajo general

```text
  Lecturas Crudas WGS (SRR12432425)
                 │
                 ▼  (seqtk sample -s100)
     Lecturas Thineadas (2M pares)
      Betula_sub_1.fq.gz / _2.fq.gz
                 │
                 ▼  (GetOrganelle: embplant_pt)
       Grafo de Ensamblaje (.gfa)
    & Secuencia Final (.path_sequence.fasta)
                 │
                 ▼  (GeSeq - Web / OGDRAW)
   Anotación (.gb / .gff) & Mapa Circular
                 │
                 ▼  (Extracción de genes: rbcL, matK...)
     Alineamiento (MAFFT) ──► Filogenia (IQ-TREE)
```

---

## 2. Comparativa de Programas para Ensamblar Organelos

No todos los programas sirven igual para todos los taxones u organelos. Aquí comparamos los tres más mencionados en la literatura:

| Característica | **GetOrganelle** | **NOVOPlasty** | **MitoZ** |
| :--- | :--- | :--- | :--- |
| **Enfoque principal** | Cloroplastos y mitocondrias de plantas, animales y hongos | Cloroplastos y mitocondrias | **Mitocondrias de animales** |
| **Uso en plantas** | **Excelente** (Recomendado para cloroplastos) | Muy bueno (requiere *seed* y config manual) | **No apto** (no posee base de datos ni modelos para plantas) |
| **Velocidad / Hilos** | Rápido, multihilo (`-t 4` o más) | Lento (monohilo), alto consumo de RAM con WGS | Rápido en metazoos |
| **Facilidad de uso** | Alta (1 línea de comando, base de datos integrada `embplant_pt`) | Media (requiere editar `config.txt` y buscar una secuencia semilla) | Alta (solo en animales) |
| **Salida visual** | Genera grafos `.gfa`/`.fastg` listos para **Bandage** | Entrega principalmente FASTA | Genera mapas circulares de animales |

### ¿Por qué es tan difícil ensamblar mitocondrias en plantas (en comparación con animales o cloroplastos)?
Es una pregunta clásica en genómica evolutiva vegetal:
1. **Tamaño y complejidad extrema:** Mientras el mitogenoma animal suele ser un círculo compacto de ~16 kb, en plantas terrestres oscila entre **200 kb y más de 11 Mb** (con grandes regiones intergénicas no codificantes).
2. **Recombinación frecuente:** Los mitogenomas vegetales están llenos de repeticiones largas y cortas que recombinan constantemente *in vivo*. Esto hace que el genoma rara vez exista como un único círculo simple, sino como una **red compleja de isoformas, círculos subgenómicos y estructuras lineales/ramificadas**.
3. **Transferencia intracelular de ADN:** Existen numerosos fragmentos de ADN del cloroplasto insertados en la mitocondria (**MTPTs**, *mitochondrial plastid DNA*) y de la mitocondria en el núcleo (**NUMTs**), lo que confunde a los ensambladores basados en lecturas cortas (Illumina).
4. **Por qué MitoZ no funciona aquí:** MitoZ fue diseñado específicamente para el genoma mitocondrial compacto y conservado de **animales (Metazoa)**. No cuenta con bases de datos ni modelos de anotación para mitocondrias (ni cloroplastos) de plantas.

---

## 3. Paso a Paso en el Servidor (`rosalind` / `leftraru`)

### Paso 3.1: Ubicación y activación del ambiente Conda
Asegúrate de estar en tu directorio de trabajo y activa el ambiente `getorganelle`. Si estás en **Leftraru**, recuerda solicitar una sesión interactiva (`srun` o `salloc`) o enviar el comando mediante un script `sbatch` para no correr procesos pesados en el nodo de login.

```bash
# 1. Activar el ambiente donde está instalado GetOrganelle
conda activate getorganelle

# 2. Verificar que el programa está disponible en tu PATH
which get_organelle_from_reads.py
# Salida esperada: /home/lab3/.conda/envs/getorganelle/bin/get_organelle_from_reads.py
```

*(Si necesitas copiar los archivos thineados desde una carpeta compartida a tu directorio personal, hazlo con `cp` antes de correr el script).*

### Paso 3.2: Verificar los archivos thineados
Revisa el nombre exacto de tus archivos submuestreados antes de lanzar el ensamblaje:

```bash
ls -lh *Betula*
# Deberías ver algo como: Betula_sub_1.fq.gz y Betula_sub_2.fq.gz
```

### Paso 3.3: Ejecutar GetOrganelle
Lanzamos el ensamblaje indicando que todos los resultados se guarden en la carpeta `practico`:

```bash
get_organelle_from_reads.py \
  -1 Betula_sub_1.fq.gz \
  -2 Betula_sub_2.fq.gz \
  -o practico \
  -R 15 \
  -k 21,45,65,85,105 \
  -F embplant_pt \
  -t 4 \
  --overwrite
```

**¿Qué significa cada parámetro?**
* `-1` y `-2`: Archivos FASTQ *paired-end* (en este caso, los ya thineados).
* `-o practico`: Carpeta de salida donde se guardarán todos los resultados.
* `-R 15`: Número máximo de rondas de extensión (15 es suficiente para circularizar cloroplastos).
* `-k 21,45,65,85,105`: Tamaños de *k-mers* que probará el ensamblador (SPAdes por detrás).
* `-F embplant_pt`: Base de datos específica para **plastos de plantas terrestres** (*embryophyte plastome*).
* `-t 4`: Número de hilos (CPUs) a utilizar.
* `--overwrite`: Permite sobreescribir si la carpeta `practico` ya existía.

---

## 4. Explorando los Resultados en la Carpeta `practico/`

Una vez terminado el proceso, lista el contenido de la carpeta:
```bash
ls -lh practico/
```

### Archivos principales que debes revisar

1. **`get_org.log.txt`** (El registro de control de calidad):
   ```bash
   tail -n 30 practico/get_org.log.txt
   ```
   **Qué buscar aquí:**
   * `Average plastome k-mer-coverage` y `base-coverage`: Deberías ver una cobertura alta (>50x–100x).
   * `Result status`: El mensaje ideal es **`Circular genome assembled!`** (si no se circularizó, dirá *fragmented* o *partial*).

2. **`embplant_pt.K105.complete.graph1.1.path_sequence.fasta`** (y posiblemente `graph1.2...`):
   * **Este es el genoma ensamblado final en formato FASTA.**
   * **¿Por qué a veces entrega DOS archivos (`.1` y `.2`)?** Porque el cloroplasto tiene una estructura cuatripartita con dos repeticiones invertidas (**IRa** e **IRb**). Debido a la recombinación entre ellas, la región corta (**SSC**) puede encontrarse en dos orientaciones distintas (dos **isómeros** estructurales igualmente válidos en la naturaleza).
   * **Tamaño esperado:** En *Betula pendula* debería medir alrededor de **160–161 kb**. Puedes verificarlo con:
     ```bash
     seqkit stats practico/*path_sequence.fasta
     ```

3. **`extended_K105.assembly_graph.fastg`** (o `.gfa`):
   * Es el **grafo de ensamblaje**. Si lo descargas a tu computador y lo abres con el programa gratuito **Bandage**, podrás ver la clásica estructura de "cuatro partes" del cloroplasto:

```text
          ┌──────────── LSC (~89 kb) ────────────┐
          │                                      │
          ▼                                      ▼
   ═════ IRb (~26 kb) ═══════════════ IRa (~26 kb) ═════
          ▲                                      ▲
          │                                      │
          └──────────── SSC (~19 kb) ────────────┘
```
*(En Bandage, las regiones LSC y SSC se ven con cobertura $1\times$ y las dos IR colapsadas en un solo segmento con el doble de cobertura $2\times$).*

---

## 5. Anotación y Visualización del Cloroplasto con GeSeq

Para saber dónde están los genes (como `rbcL`, `matK`, `ndhF`, tRNAs y rRNAs) y obtener un mapa circular elegante, utilizaremos **GeSeq** (una herramienta web gratuita del Instituto Max Planck).

* **Enlace directo a GeSeq:** [https://chlorobox.mpimp-golm.mpg.de/geseq.html](https://chlorobox.mpimp-golm.mpg.de/geseq.html)

### ¿Cuál archivo subir?
Sube **solo uno** de los dos isómeros completos (son iguales en contenido génico, solo cambia la orientación del SSC):
> `embplant_pt.K105.complete.graph1.1.path_sequence.fasta`

### Pasos en GeSeq hasta ver la figura del ensamble:
1. **Species / Sequence Input:** Haz clic en *Select file* y sube el archivo `.fasta` elegido. Marca la casilla **`Circular`** (muy importante para que los genes que cruzan el origen se anoten bien).
2. **Annotation Settings:**
   * Marca **`Annotate plastid IR`** (para que detecte y dibuje automáticamente las regiones IRa/IRb).
   * En *BLAT Reference Sequences*, haz clic en **`NCBI RefSeq(s)`** y busca **`Betula pendula`** (o alguna Betulaceae cercana) para usarla como referencia de anotación.
   * En *3rd Party Stand-Alone Annotators*, deja marcada la opción **`tRNAscan-SE`** (para anotar con precisión los ARNs de transferencia).
3. **Output:** Asegúrate de que esté marcada la casilla **`Generate OGDRAW map`** (esto generará automáticamente el mapa circular).
4. Haz clic en **`Submit`** y espera 1 a 3 minutos.
5. **Resultados:** En la página de descarga obtendrás:
   * Un archivo **`.gb` (GenBank)** o **`.gff3`** con todas las coordenadas de los genes.
   * Un archivo **`OGDRAW` (`.pdf` / `.png`)** con el mapa circular clásico del cloroplasto de *Betula pendula* mostrando los genes por color (fotosistema I/II, citocromo, ATP sintasa, rRNAs, tRNAs) y las regiones LSC, SSC, IRa e IRb.

---

## 6. ¿Cómo extraigo los genes para hacer una filogenia?

Una vez que tienes el archivo anotado en formato GenBank (**`.gb`**) descargado de GeSeq, puedes extraer uno o varios genes codificantes (CDS) para alinearlos con otras especies y construir un árbol filogenético.

### Opción A: Interfaz gráfica (Ideal para visualización en clase)
* Puedes abrir el archivo `.gb` en **Geneious**, **UGENE** o **Benchling**.
* Selecciona los genes de interés (por ejemplo, **`rbcL`** y **`matK`**), haz clic derecho → *Extract Annotations* → *Export as FASTA*.

### Opción B: Línea de comandos con Python / Biopython (Reproducible y masivo)
Si tienes muchos genomas anotados (`.gb`), puedes usar este breve script en Python para extraer automáticamente todos los genes codificantes (`CDS`) o un gen específico:

```python
from Bio import SeqIO

archivo_gb = "Betula_pendula_geseq.gb"
genes_objetivo = ["rbcL", "matK", "ndhF"]

for record in SeqIO.parse(archivo_gb, "genbank"):
    for feature in record.features:
        if feature.type == "CDS" and "gene" in feature.qualifiers:
            nombre_gen = feature.qualifiers["gene"][0]
            if nombre_gen in genes_objetivo:
                secuencia = feature.extract(record.seq)
                with open(f"{nombre_gen}.fasta", "a") as out:
                    out.write(f">Betula_pendula_{nombre_gen}\n{secuencia}\n")
                print(f"Extraído: {nombre_gen} ({len(secuencia)} pb)")
```

### Siguientes pasos para la filogenia (resumen)
1. **Agrupar:** Repite la extracción para tus otras especies y concatena todas las secuencias de un mismo gen en un archivo (ej. `todos_rbcL.fasta`).
2. **Alinear:** Usa **MAFFT**:
   ```bash
   mafft --auto todos_rbcL.fasta > todos_rbcL.aln.fasta
   ```
3. **Construir el árbol:** Usa **IQ-TREE**:
   ```bash
   iqtree -s todos_rbcL.aln.fasta -m MFP -bb 1000 -nt AUTO
   ```
   *(Visualiza el archivo `.treefile` resultante en **FigTree** o **iTOL**).*