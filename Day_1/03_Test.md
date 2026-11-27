# Introducción a GitHub

El objetivo de esta sesión es familiarizar a las y los participantes con el entorno de trabajo en sistemas Linux y en el clúster del NLHPC (Leftraru), utilizando la línea de comandos, Visual Studio Code y R/RStudio como herramientas integradas para reproducir análisis de genómica de poblaciones.

---

## 1. Scripts y automatización

Ahora que ya aprendimos a correr comandos como `squeue`, `grep` o `nano`, podemos unirlos secuencialmente o que interactúen entre sí mediante un **script**. Un script es un archivo de texto que contiene una secuencia de comandos o instrucciones diseñadas para ser ejecutadas por otro programa (usualmente un intérprete, en nuestro caso **Bash**). Podemos pensar en un script como una receta o una lista de tareas que el computador seguirá paso a paso, de principio a fin, sin intervención nuestra una vez que se inicia (i.e. no es interactivo).

¿Qué nos permiten los scripts?
- Automatización: su propósito principal es automatizar tareas repetitivas. En lugar de escribir 20 comandos manualmente en la terminal, los podemos incluir todos en un script y ejecutar el script una sola vez.
- Secuencia lógica: los scripts pueden incluir lógica básica (si esto sucede, haz A; si no, haz B), lo que les otorga más poder que una simple lista de comandos.

¿Qué es un script Bash?
Un script Bash es un tipo específico de script diseñado para ser ejecutado por el intérprete de comandos Bash (*Bourne Again Shell*), que es el programa (*shell*) estándar en la mayoría de los sistemas Linux, macOS y entornos como WSL en Windows. En entornos HPC, los scripts Bash son fundamentales, ya que son el medio principal para interactuar con el gestor de recursos (**SLURM**) mediante comandos como `sbatch`, `srun`, y para orquestar las tareas de cómputo complejas.

Características clave de un script Bash:
- Extensión: suelen tener la extensión `.sh` (aunque no es estrictamente obligatoria).
- Línea *shebang*: casi siempre comienzan con una línea especial llamada *shebang*: `#!/bin/bash`. Esta línea le indica al sistema operativo qué programa debe usar para interpretar los comandos del archivo. En este caso le indicamos que use el programa Bash.
- Comandos estándar: contienen los mismos comandos que se usan en la terminal y que ya vimos (`ls`, `grep`, `cp`, `mv`, `echo`, etc.), pero organizados en un archivo.
- Variables y lógica: utilizan variables (`$USER`, `$PATH`) y estructuras de control (bucles `for`, condicionales `if/else`).

