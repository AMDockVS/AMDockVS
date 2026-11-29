# Disposición física de Strata

Con `shards.strata_ids=true` o `runtime.loader.shard_ligands(..., strata=True)`, AMDockVS configura las colecciones del proyecto. Los nuevos contenedores producidos por los escritores compatibles se guardan así.

```text
project.db
datos/
  ligandos/v1/0000/c000001.arrows
  ligandos/v1/0000/c000001.arrows.index
  ligandos/v1/0001/c000129.arrows
  ligandos/preparados/ad4/v1/0000/…
  docking/resumen/<clave>/v1/0000/…
  docking/poses/<clave>/v1/0000/…
  propiedades/…
  receptores/modelos/…
```

Hay hasta 128 nombres de contenedor por carpeta numerada. Cada contenedor puede tener hasta 4.096 shards o 4 GiB de datos comprimidos dentro de los límites del escritor existente. El contador de nombres pertenece a la colección. `v1` identifica el formato físico. El catálogo conserva las generaciones, el estado y los conteos por archivo. El índice Arrow del contenedor conserva los offsets y demás datos de cada shard. Los archivos anteriores siguen abriendo desde sus rutas registradas. Los resultados remotos que conserva el ejecutor de campañas mantienen su almacenamiento actual.

Para probar esta rama, usa también `feat/strata-layout` de `ms_flow`. El benchmark del navegador compara el índice anterior con la carga bajo demanda. Abre una copia del catálogo y compara el contenido de páginas de 200 filas en nueve posiciones. En `t2` (3.854.412 ligandos), la mediana desde abrir hasta recibir la primera página fue 50,8 ms antes y 14,5 ms ahora. Con el índice del contenedor cargado, la mediana de la página fue 0,65 ms en ambos casos. La medición cubre el acceso a datos de la tabla. [Resultados por repetición](../test/benchmarks/results/strata_two_level_open.jsonl)

```bash
PYTHONPATH=src:../ms_flow/src python test/benchmarks/bench_strata_open.py \
  ~/molsuite_projects/t2/project.db
```

## Perfil propuesto para receptores

Un receptor tiene un `receptor_id` y una lista de modelos consultable desde la UI. Cada modelo es una fila indivisible de la colección de estructuras, con `model_id`, `receptor_id` y el binario. El listado ligero lleva nombre, formato y los identificadores necesarios para abrir la estructura elegida. Un modelo activo se puede referenciar por `model_id`. La ubicación física se resuelve en el índice IPC correspondiente.

Para los modelos del mismo lote, el perfil inicial sería hasta **4 filas o 2 MiB de binario sin comprimir**, el límite que llegue primero. Si una sola estructura supera 2 MiB, ocupa su propio shard. Esto permite que varios modelos del mismo receptor compartan shard cuando caben o que se distribuyan entre shards sin cambiar su relación con el receptor. Para un lote de un archivo y un modelo, se escribe un shard de una fila. Los modelos preparados podrían publicarse en una colección por familia, con sus propios límites de esquema.

Este perfil se midió con los bytes de 1.111 PDB de un solo modelo. La prueba de varios modelos usa datos sintéticos. El importador de receptores sigue usando los volúmenes existentes. El perfil, el índice de búsqueda de modelos y la migración de ese importador quedan por integrar.
