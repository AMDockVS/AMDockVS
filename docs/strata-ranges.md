# Strata · IDs lógicos sobre los contenedores IPC

Se requiere la rama local `feat/strata-ranges` de `ms_flow` junto con la rama homónima de AMDockVS. Strata se habilita para las nuevas importaciones IPC en la configuración del proyecto.

```toml
[shards]
strata_ids = true
```

La API `runtime.loader.shard_ligands(files, strata=True)` activa Strata para una importación. Para comparar, `strata=False` usa la ruta IPC habitual. Si se omite el argumento se aplica la configuración.

## Persistencia y jobs

- SQLite registra únicamente las reservas lógicas en `ms_strata_ranges`. Una fila describe el lote, el tramo local y el primer ID público. Los workers conservan `lote + ID local`. Una estimación insuficiente abre otro tramo según se conoce la entrada. Los reintentos reutilizan las reservas y los descartes dejan huecos.
- Los registros se guardan en `.arrows` y los índices físicos en `.arrows.index`. El número público no se añade a las columnas de datos. Las exclusiones nuevas de Strata quedan en archivos Arrow IPC `.arrow`. Los proyectos que ya tienen exclusiones Parquet pueden seguir leyéndolas.
- El número compacto aparece en la columna ID del navegador. `runtime.shards.molecule_index().by_strata_id(id)` devuelve el registro activo. Devuelve `None` para posiciones descartadas, excluidas o sin datos. Los consumidores internos reciben las claves de IPC habituales.
- Preparación, reescritura química y `repack` conservan lote e ID local. La restricción existente del `repack` sobre generaciones con derivados sigue aplicándose. El intercambio de preparados entre proyectos requiere remapear lotes y referencias de shard, y queda pendiente. Los ligandos IPC anteriores mantienen su ID visible hasta disponer de una migración explícita. Los receptores y las filas del modo VS siguen su propio modelo de identidad.

## Pruebas comparativas

Desde AMDockVS, con `MSDD_312` y `PYTHONPATH=src:../ms_flow/src:../ms_components/src`.

```bash
python test/benchmarks/bench_strata_ranges.py <archivo1.smi> <archivo2.smi> --repeat 3
python test/benchmarks/bench_shard_size.py --smi <entrada.smi> --root <temporal> --out <resultados.jsonl> --sizes 64 256 1024
python test/benchmarks/bench_shard_size.py --smi <entrada.smi> --root <temporal> --out <resultados.jsonl> --sizes 64 256 1024 --strata
```

El ensayo de importación utiliza el executor Compute real y dos archivos de 500.800 ligandos cada uno. Son tres rondas por modo y 500 páginas por ronda. El script verifica el hash de todos los IDs de origen y los contenidos ordenados por lote y posición.

| Medición | IPC | Strata |
|---|---:|---:|
| Importación, mediana | 20,069 s | 20,105 s |
| Tiempo acumulado de commits, mediana | 3,692 s | 3,736 s |
| Abrir el índice del navegador, mediana | 28,67 ms | 30,64 ms |
| Escanear la columna de estructuras, mediana | 121,08 ms | 124,89 ms |
| Leer 200 filas, p95 mediano | 1,010 ms | 1,120 ms |
| Leer por ID Strata, p95 mediano | — | 0,282 ms |
| Reservas en el catálogo | 0 | 2 |

Ambos modos produjeron **1.001.600 registros, 3.914 shards y el mismo hash de contenido**. El coste de la importación completa cambió menos del 1 % en este ensayo. Los tiempos de commits corresponden al escritor. La prueba no instrumenta el tamaño de la cola del executor. [Resultados crudos](../test/benchmarks/results/strata_ranges_import.jsonl)

La prueba de resultados usó 65.536 ligandos y el escritor de pares IPC habitual para resúmenes y poses. Se publicaron los resultados preparados para la prueba, se seleccionaron 1.000 coincidencias y se leyeron sus poses. Una corrida exploratoria por tamaño y modo.

| Shard | Generar y publicar resultados IPC / Strata | Top 1000 IPC / Strata | Leer poses IPC / Strata |
|---:|---:|---:|---:|
| 64 | 2,02 / 1,83 s | 415 / 358 ms | 304 / 297 ms |
| 256 | 0,64 / 0,73 s | 141 / 149 ms | 203 / 238 ms |
| 1024 | 0,51 / 0,52 s | 81 / 62 ms | 147 / 157 ms |

El ensayo ejecuta la ruta de datos con poses de la entrada de prueba. Los resultados generados y cargados tienen los mismos conteos en ambos modos. [Datos crudos de la prueba de resultados](../test/benchmarks/results/strata_ranges_results.jsonl)
