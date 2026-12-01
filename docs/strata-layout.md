# Disposición física de Strata

## Strata v2 en desarrollo

Los proyectos nuevos usan el esquema 3 de `ms_flow` y las colecciones de datos bajo
`data/`. AMDockVS v2 requiere un build de `ms_flow` a partir de `0.13.1.dev0`
y declara DuckDB como dependencia. Strata v2 empieza con proyectos nuevos.
La apertura de un proyecto del esquema 2 se rechaza antes de escribir en él.

El catálogo de colecciones tipadas guarda conteos y rangos de IDs por contenedor.
La vista usa esos conteos para localizar la página ordenada por ID y consulta el
índice Arrow solo en los contenedores necesarios. Los cambios de rol, uso o
exclusión recalculan los conteos de los shards afectados.
Con un millón de filas sintéticas, contar y leer la primera página de 50 filas
tomó 19 ms. Ir a la fila 900.001 tomó 11 ms. Las búsquedas de texto, los demás
órdenes y los contenedores sin resumen usan la consulta general de DuckDB.

La importación de receptores envía hasta cuatro chunks a una tarea del executor
de procesos. Cada chunk conserva su progreso y recibo individual. En la prueba
local de 1.111 PDB, la mediana bajó de 12,88 a 12,11 segundos con ocho workers,
con el mismo SHA-256 de las estructuras originales y activas. Cada estructura
conserva su compresión individual para facilitar la lectura aleatoria en lote.

Las importaciones nuevas de bibliotecas Strata guardan el plan de lectura de
SMILES y SDF en `shards/.range-manifests`. El coordinador lo escribe por rangos
antes de despachar ese archivo y lo reutiliza al reanudar. Se verifica la
identidad local del archivo y los parámetros del job fijan los límites originales.
`shard_ligands(..., span_size=32768)` permite probar chunks más grandes con el
mismo tamaño de shard. El valor predeterminado sigue siendo 1.024 registros.

## Esquema 2

AMDockVS configura las colecciones al abrir o crear un proyecto. Los nuevos contenedores de ligandos y los datos binarios publicados mediante `ms_flow.payloads` se guardan así. Los IDs compactos de nuevas importaciones por shards están activados por defecto.

Folder layout of new projects (2026-12-01; existing projects keep theirs). One folder per
domain: row-store data sits directly in it, the sharded library's under its `library/`. Each
series holds `v1/<bucket>/cNNNNNN.arrows` (`v1` = physical format, buckets of 128 containers).

```text
project.db
data/
  molecules/    small/ peptides/ proteins/ nucleic/ polymers/   (molecule rows, by type)
                state/ models/ representations/
                structures/{ligands,receptors,references}/  sequences/   (payloads)
  library/      records/                         (imported library shards)
  preparation/  ligands/ receptors/              (prep rows)  structures/ (prepared payloads)
                library/<engine>/                (prepared library shards)
  annotations/  binding_sites/ complexes/ activities/
  properties/   fingerprints/{index,data}/ descriptors/{index,data}/ imported/ library/
  docking/      targets/ results/ interactions/ poses/   library/{summary,poses}/<run>/
  qsar/         models/ members/ predictions/ library/<model>/
  diversity/    clustering/
  assets/       models/
```

Hay hasta 128 nombres de contenedor por carpeta numerada. Cada contenedor puede tener hasta 4.096 shards o 4 GiB de datos comprimidos dentro de los límites del escritor existente. El contador de nombres pertenece a la colección. `v1` identifica el formato físico. El catálogo conserva las generaciones, el estado y los conteos por archivo. El índice Arrow del contenedor conserva los offsets y demás datos de cada shard. Los archivos anteriores siguen abriendo desde sus rutas registradas. Los resultados remotos que conserva el ejecutor de campañas mantienen su almacenamiento actual.

Para probar esta rama, usa también `feat/strata-layout` de `ms_flow`. El benchmark del navegador compara el índice anterior con la carga bajo demanda. Abre una copia del catálogo y compara el contenido de páginas de 200 filas en nueve posiciones. En `t2` (3.854.412 ligandos), la mediana desde abrir hasta recibir la primera página fue 50,8 ms antes y 14,5 ms ahora. Con el índice del contenedor cargado, la mediana de la página fue 0,65 ms en ambos casos. La medición cubre el acceso a datos de la tabla. [Resultados por repetición](../test/benchmarks/results/strata_two_level_open.jsonl)

```bash
PYTHONPATH=src:../ms_flow/src python test/benchmarks/bench_strata_open.py \
  ~/molsuite_projects/t2/project.db
```

## Receptores y migración

El catálogo conserva la relación entre el receptor, su modelo y la referencia de estructura. El padre publica los contenedores nuevos en `containers/receptors` y reutiliza la estructura ya comprimida por el worker. Cada estructura completa ocupa una fila. El visor y los jobs leen la estructura por su ID de payload. El índice IPC localiza el shard. Los contenedores registrados en `datos/receptores/modelos` se leen desde sus rutas originales.

La colección admite **hasta 4 filas o 2 MiB de binario sin comprimir** por shard. Una estructura mayor se publica sola. El padre puede agrupar modelos de tareas distintas en una publicación porque cada fila lleva su ID de payload explícito. El catálogo conserva la procedencia individual.

Con los 1.111 PDB de `amdockvs_tests/proteins`, las medianas de tres importaciones con el executor local fueron **10,38 s** en SQLite y volúmenes, **15,99 s** en Strata original y **11,74 s** al reutilizar la compresión del worker y agrupar las escrituras. Las tres rutas dieron el mismo hash de las estructuras originales y activas por nombre. La medición abarca la importación y deja fuera la previsualización de la interfaz. El Monitor recibe el total al empezar cuando cada archivo corresponde a una tarea. Para lotes de ese tipo, la importación puede mantener hasta 96 tareas en vuelo si los 96 archivos más grandes suman como máximo 192 MiB y el proyecto usa el ajuste automático.

Los proyectos que ya tenían volúmenes pueden convertirlos desde el resumen del proyecto en **Structure storage → Migrate volume payloads**. La migración puede reanudarse y conserva los IDs de los modelos y sus referencias. La conversión conserva los archivos antiguos en disco para permitir una comprobación antes de limpiar volúmenes sin referencias. Con una copia de `t4` se compararon los SHA-256 de los 4.481 payloads por ID antes y después.

Esta entrega cubre datos binarios de estructuras, preparados, poses, propiedades importadas, fingerprints, bloques de descriptores y modelos QSAR. Las predicciones de bibliotecas por shards se escriben como una colección IPC por modelo. Los gráficos de clustering y los rankings de sus miembros se guardan como tablas IPC versionadas. Las tablas de datos del VS clásico, las predicciones QSAR sobre filas, las mediciones de actividad y las asignaciones de clustering que todavía consulta SQL conservan su persistencia anterior.
