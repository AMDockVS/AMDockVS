# MolSuite Strata

Plan de implementación propuesto · 29 de noviembre de 2026

## Primera entrega

Abrir desde AMDockVS una copia del proyecto de 3.854.412 ligandos, añadir una importación, saltar a cualquier molécula y recuperar su estructura por ID. Los IDs previos deben seguir resolviendo la misma entidad y los contenedores históricos deben conservar sus bytes. El segundo recorrido demostrará la escritura híbrida con tareas grandes y pequeñas, remanentes y recuperación tras una interrupción.

Strata será una API pública de almacenamiento de propósito general en `ms_flow`. AMDockVS definirá los esquemas y perfiles de su dominio. Una futura `ms_library` consumirá esa API para publicar colecciones, componer datasets e intercambiarlos entre proyectos. El motor reutilizará SQLite y Arrow IPC. El proyecto podrá usar SQL puro para una colección, IPC catalogado para otra e IPC independiente para datos autocontenidos. La lectura de páginas y de registros será común donde el modo lo permita. Las relaciones entre colecciones y la coordinación de publicaciones durables se ofrecerán mediante el catálogo.

## Arquitectura

```mermaid
flowchart TD
    App["AMDockVS"] --> API["API pública de Strata en ms_flow"]
    Lib["ms_library · bibliotecas y datasets"] --> API
    API --> SQL["Colección SQLite"]
    API --> Standalone["IPC independiente"]
    API --> Plan["Colección catalogada · esquema, política y lote"]
    Plan --> Worker["Workers de ms_flow"]
    Worker -->|"Grupos que alcanzan el mínimo"| Parts["Parte IPC temporal"]
    Worker -->|"Remanentes o resultados individuales"| Gather["Agrupador del coordinador"]
    Gather -->|"Grupo completo o cierre justificado"| Publish["Escritor de ms_flow"]
    Parts -->|"Recibo de la parte"| Publish
    Publish --> Files["Contenedores append-only e índices por shard"]
    Publish --> Catalog["SQLite · colecciones, relaciones y confirmaciones"]
    Files --> Reader["Lector por ID o ventana de filas"]
    Catalog --> Reader
    Reader --> View["Vista lineal de AMDockVS"]
```

### Contrato de colección e identidad

- Al crear la colección se persisten su ID, versión de esquema, modo y política de escritura. La política queda fija durante la vida de la colección y se reutiliza en cada importación. El lector usa los conteos efectivos del índice. La página de la interfaz, el tamaño de la tarea y la rotación de contenedores son parámetros independientes.
- La política declara la unidad que cuenta, el objetivo por shard y, cuando aplique, el mínimo, el objetivo en bytes sin comprimir y los umbrales de rotación por shards y bytes almacenados. Se distinguen los objetivos de agrupación de los límites físicos del formato. Un registro individual que exceda el objetivo de bytes puede ocupar un shard propio si cabe en los límites físicos. Si los excede, debe producir un error identificable antes de publicar.
- Para los ligandos existentes se conserva la identidad lógica por colección, lote de origen y registro, incluida la numeración de las salidas derivadas cuando una entrada produce varios fragmentos. SQLite registra el lote al importar. La tarea recibe su tramo y reutiliza su identidad en cada reintento. La posición visible, el contenedor físico y el número de shard pueden cambiar al filtrar o compactar.
- SQLite es la autoridad para esquema, procedencia y relaciones. El índice durable de cada contenedor describe los bytes publicados. La recuperación debe reconciliar ambos. Una copia de seguridad coherente incluirá catálogo, datos, índices y ficheros auxiliares referenciados por la generación.

## Mínimo por shard y escritura híbrida

El mínimo decide **cuándo un worker puede cerrar directamente un grupo**. El coordinador intenta llenar el objetivo antes de publicar lo que reúne. Al finalizar una importación debe poder publicar su último grupo parcial. Así se pueden importar incluso una o diez moléculas y verlas inmediatamente después de completarse la operación.

**Configuración.** Se admite un mínimo absoluto o un porcentaje del objetivo. Se acepta una sola representación y se guarda el entero efectivo al crear la colección. El porcentaje se redondea hacia arriba. Con objetivo 256, un mínimo de 100 y uno del 40 % equivalen respectivamente a 100 y 103. Un mínimo configurado debe estar entre 1 y el objetivo, ambos inclusive. Para comparar con la ruta actual se admite desactivar la agrupación de remanentes. El valor 100 es un candidato de prueba.

**Unidad.** El importador actual de ligandos delimita los grupos por posiciones de origen. Para este perfil propongo medir la ocupación por entradas de origen distintas que aportan al menos una salida válida. Un descarte conserva su trazabilidad y un fragmento conserva su ID. Ninguno debe inflar la ocupación. En un perfil de una entidad por fila se cuentan filas válidas. Para estructuras grandes prevalece el presupuesto en bytes. Los benchmarks registrarán entradas, filas de salida y bytes por separado.

| Caso con objetivo 256 y mínimo 100 | Resultado esperado |
|---|---|
| 1025 entradas válidas, una salida por entrada | El worker escribe 4 × 256 y entrega 1 registro al coordinador. El mismo resultado aplica si el planificador reparte las entradas en dos tareas de 1024 y 1. |
| Quedan 99, 100 o 101 entradas válidas al terminar un tramo | Con 99 se envía el remanente. Con 100 o 101 el worker puede cerrar el shard directamente. La misma regla aplica a un grupo intermedio poco poblado por descartes. |
| Llegan cuatro remanentes compatibles de 1, 85, 85 y 85 | El agrupador publica un shard de 256. Cuando llevaba 171, ya superaba el mínimo y aún podía esperar para llenar el objetivo. |
| Un trabajo termina con un solo registro pendiente | Se publica un shard de 1 y se completa el trabajo. Una importación posterior abre su propio ciclo. |
| 1000 tareas unitarias compatibles, sin presión de bytes | El coordinador publica 256 + 256 + 256 + 232. Una tarea cuyos registros fueron todos descartados conserva su resultado administrativo y puede terminar sin crear un shard de datos. |

**Qué se puede mezclar.** La primera implementación agrupará dentro de la misma colección, generación, esquema, política y lote. El índice actual guarda un solo `scope` por shard y representa sus IDs mediante un intervalo y posibles huecos. Incluso dentro del mismo lote, el coordinador debe verificar orden, amplitud e intersecciones con tramos ya publicados. Si un remanente no puede combinarse conservando las garantías de lectura, exclusión y repack, se publica parcial y se registra el motivo. Esto importa con tareas de 1025: dos registros residuales separados por 1024 IDs pueden tener shards completos entre ambos. La segunda implementación evaluará claves de origen explícitas por fila y un índice compatible con ellas para agrupar tareas unitarias de **archivos o lotes distintos**, como los de proteínas. Antes de activar esa ruta deberán pasar lectura por ID, exclusión, repack e intercambio.

**Entrega durable.** Una tarea híbrida devuelve un recibo lógico que identifica la parte escrita y sus remanentes mediante claves reproducibles de tarea y grupo. La cola transporta directamente los resultados pequeños. Para los grandes se aprovechan los artefactos temporales y el transporte de `ms_flow`. El coordinador limita los bytes pendientes y aplica contrapresión. Los remanentes pendientes que necesiten sobrevivir un reinicio se guardan agrupados en almacenamiento temporal durable. La confirmación al motor exige que cada salida esté publicada o registrada duraderamente para su publicación posterior. La importación solo pasa a completada cuando todas están publicadas. La barrera de cierre debe vaciar el agrupador aunque el planificador ya haya entregado su última tarea.

Si cae el proceso después de publicar los cuatro shards y antes de publicar el remanente, la recuperación reconoce los cuatro por sus claves, recupera o reejecuta el remanente y publica una sola copia. Para un agregado que reúne varias tareas se registra qué contribuciones consume y se le asigna una clave de publicación recuperable. El diseño de H3 debe especificar el orden de persistencia de ese registro, datos, índice y catálogo antes de ampliar la deduplicación actual por parte.

## Hitos y tareas

| Hito | Entregable y tareas | Condición medible de cierre |
|---|---|---|
| H0 · Referencias | Fijar versiones, corpus, hardware, sistema de archivos, workers y durabilidad. Repetir importación de ligandos, navegación y lectura de receptores desde SQLite con volúmenes. Guardar comandos, semillas, conteos y resultados crudos. | Dos ejecuciones sobre copias reproducen los mismos IDs, contenidos y conteos. Hay mediciones separadas de apertura, lectura, pintura Qt y miniaturas. |
| H1 · Contrato y API | En `ms_flow`, exponer crear, abrir, describir, escribir y leer colecciones. Versionar catálogo y política. Probar SQL puro, IPC independiente e IPC catalogado. Definir compatibilidad de lectura y error por versión desconocida. | Un script sin Qt, AMDockVS ni workers crea y reabre los tres modos. Rechaza parámetros inválidos y escrituras incompatibles antes de modificar datos. |
| H2 · Primer consumidor | Reutilizar `PartWriter`, `ContainerWriter` y el lector por ventanas. Conectar AMDockVS mediante las APIs de MolSuite. Reconocer proyectos previos y probar copias VS, HTPVS y con volúmenes. Separar página de UI y objetivo del shard. | En el proyecto de 3,85 M se conservan IDs y contenidos, se verifican todas las fronteras y aparece una segunda importación. Los archivos de contenedores históricos sellados conservan su hash. La adopción de metadatos se prueba con reapertura. |
| H3 · Recuperación | Especificar y probar confirmaciones de partes, remanentes y agregados, reintentos, cancelación y falta de espacio. Establecer cómo se elimina un temporal sin perder la única copia recuperable. | Inyectar fallos antes y después de cada publicación de datos, índice, catálogo y confirmación. La reanudación produce los mismos IDs y contenidos que la corrida de control. Cero duplicados y cero registros confirmados perdidos. |
| H4 · Escritura híbrida | Implementar el umbral absoluto o porcentual, agregación compatible, vaciado final y límite global de memoria. Registrar motivo de cierre, ocupación y bytes transferidos. Comparar worker directo, coordinador e híbrido. | Pasan los ejemplos anteriores, incluidos umbral exacto, llegada desordenada, duplicación de recibos, fan-out, lotes incompatibles y un reintento que entrega únicamente el remanente pendiente. El caso de 1000 tareas unitarias compatibles produce cuatro shards. |
| H5 · Proteínas y lotes múltiples | Medir volúmenes frente a IPC. Probar perfil por bytes, metadatos proyectables, registros excepcionalmente grandes y representación de identidad para lotes distintos. Actualizar lectores y exclusiones antes de habilitar ese formato. | Abrir una página de nombres no materializa todas las estructuras. La prueba de tareas de archivos distintos conserva orígenes y relaciones tras compactar y reabrir. Se publica la política elegida con sus resultados. |
| H6 · Intercambio | Inventariar colecciones y dependencias desde el catálogo de origen. Admitir copia persistente con remapeo de IDs y lotes, o referencia directa de solo lectura al catálogo y a las versiones retenidas del proyecto origen. Resolver cada ruta relativa con la raíz de su catálogo. | Importar en un destino vacío y en otro con lotes e IDs coincidentes. La copia sigue disponible sin el origen. El vínculo lee los contenedores del origen sin duplicarlos y conserva sus relaciones tras compactar. Los reintentos no duplican la importación. |

**Orden de entrega.** H0–H2 proporcionan la primera vista utilizable. H3 valida la durabilidad del camino existente y el protocolo que necesita H4. H3–H4 forman la entrega híbrida y se prueban juntos antes de habilitarla. H5 decide el perfil de proteínas. H6 integra el caso entre proyectos.

## Protocolo de rendimiento

Usar el entorno `MSDD_312` y copias de proyectos. Anotar versión de cada repositorio, CPU, RAM, dispositivo, compresión y opciones de sincronización. Usar los mismos datos, orden y garantías de durabilidad al comparar modos. Ejecutar cinco corridas de importación por configuración y 1000 lecturas por patrón. Publicar mediana, p95 donde haya muestras suficientes, bytes leídos/escritos y RSS máxima. Separar caché caliente y fría y documentar el método para obtener cada una.

| Experimento | Matriz y métricas | Objetivo propuesto |
|---|---|---|
| Navegación | Páginas de 20, 200 y 256, secuenciales, aleatorias y cruzando contenedores. Medir construcción del índice, lectura, pintura Qt y miniaturas por separado. | En el equipo de referencia, índice ≤ 200 ms, lectura caliente p95 ≤ 2 ms para 200 y 256, salto hasta pintar las filas p95 ≤ 100 ms. Mantener los límites de búsqueda y ordenación de la vista durante esta comparación. |
| Ingesta de ligandos | 1, 2, 4 y 8 workers. Medir registros/s, MiB/s, espera por confirmación, número y tamaño de contenedores, índices y temporales, y pico de RAM. | Con tramos completos, al menos el 90 % del rendimiento de la ruta IPC actual a igual concurrencia. Al pasar de 1 M a 4 M de entradas el búfer sigue dentro del presupuesto configurado. |
| Valor del mínimo | Misma entrada e IDs en los tres modos. Probar tareas de 1, 255, 256, 257, 1024 y 1025, con y sin descartes. Comparar agrupación desactivada, mínimo absoluto 100 y mínimos del 25 %, 40 % y 75 %. Medir ocupación, cierres excepcionales, nº de shards, tráfico al coordinador, bytes temporales, RAM y tiempo total. | En tareas unitarias compatibles se cumple el conteo de H4. En tramos llenos se cumple el objetivo de ingesta. Elegir el mínimo del perfil según la reducción real de shards, el coste de transporte y la latencia de cierre. |
| Proteínas | Corpus con percentiles de tamaño y el máximo observado. Probar 1, 4, 16 y 64 estructuras con varios objetivos de bytes. Medir lectura aleatoria de una estructura, apertura de metadatos, importación, bytes decodificados, RAM y espacio en disco. | Comparar contra SQLite con volúmenes y fijar los presupuestos con esa línea base antes de elegir el perfil. Verificar el comportamiento del registro individual mayor que el objetivo. |
| Durabilidad y mantenimiento | Fallos inyectados, lectura concurrente durante importación, importaciones sucesivas, exclusión, repack y reapertura. Comparar hashes de contenido por ID y el conjunto de recibos publicados. | Cero cambios de identidad, duplicados o pérdidas. Un lector ve solo datos publicados. Un remanente final se publica aunque no llegue otra tarea o importación. |

**Puntos de partida medidos.** Una corrida previa con 3.854.412 registros tardó 116,55 ms en construir el índice y 0,61 ms de mediana (0,74 ms p95) en leer 200 filas. En otra prueba, 1.001.600 entradas SMILES con shards de 256 se importaron en 19,37 s. H0 convertirá el perfil de navegación en un benchmark reproducible junto al de importación. Las cifras de proteínas y del modo híbrido quedan pendientes de medición. [Resultados existentes de importación](../test/benchmarks/results/shard_size_import_2026-11-26.jsonl)

## Referencias del proyecto

- El importador actual usa tramos de trabajo y cuenta las posiciones de origen por shard. La clave de parte incorpora el tramo. [Planificador](../src/amdockvs/io/jobs.py) · [Escritor de ligandos](../src/amdockvs/io/shards.py)
- El navegador resuelve ventanas mediante el índice y ya muestra moléculas de varios contenedores. [Lector de páginas](../src/amdockvs/molecules/shard_browser.py) · [Pruebas de navegación](../test/test_shard_molecule_browser.py)
- En el repositorio hermano `ms_flow`, los puntos de implementación son `core/data/shard.py` para grupos, `core/data/container.py` para datos e índice, `core/data/catalog.py` para confirmación y rotación, `core/data/repack.py` para generaciones y `payloads.py` para la referencia de volúmenes. Todas esas rutas cuelgan de `src/ms_flow/`.
- El trabajo sobre intercambio y datasets se coordinará con los diseños existentes. [Contenedores IPC](plan_ipc_stream_containers_2026-11-22.md) · [Almacén e intercambio entre proyectos](plan_store_import_export_2026-11-28.md)
