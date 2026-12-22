# Plan de implementación de `ms_library` e intercambio selectivo sobre Strata

> **Sustituido el 2026-12-20:** las bibliotecas viven en `ms_flow.library`, no en un paquete `ms_library` aparte.

**Estado al 2026-12-19.** H0 cerrado: `ms_library` es un paquete hermano (repo local, sin publicar) y el almacén es un catálogo Strata normal. H1 hecho (núcleo agnóstico, `ms_library.Library`). El intercambio entre proyectos tiene una primera implementación para ligandos. H2 en adelante sigue pendiente.
**Documentos relacionados:** [plan_molsuite_strata.md](plan_molsuite_strata.md) · [strata-layout.md](strata-layout.md) · [strata-ranges.md](strata-ranges.md) · [plan_ipc_stream_containers_2026-11-22.md](plan_ipc_stream_containers_2026-11-22.md).

---

## 1. Contexto tras Strata v2 y objetivos

Con la reestructuración a **Strata v2** (`PROJECT_SCHEMA = 3` en `ms_flow >= 0.13.1.dev0` y rama `feat/strata-v2` de AMDockVS), el almacenamiento de proyectos pasó a un modelo unificado tipo **DuckLake**:

- `project.db` contiene solo las tablas de catálogo Strata (`ms_collections`, `ms_collection_versions`, `ms_containers`, `ms_artifacts`, `ms_artifact_capabilities`, `ms_operation_runs`, `ms_project_meta`, `ms_locations`, `ms_strata_ranges` / `ms_payloads`) más 6 tablas de control $O(\text{operaciones})$ de AMDockVS (`codes`, `import_batches`, `docking_runs`, `qsar_models`, `clustering_runs`, `molecule_sets`).
- Los datos de dominio viven bajo `data/` en contenedores Arrow IPC Stream (`.arrows` y `.arrows.index`) y otros datos columnares Arrow IPC gestionados por Strata.
- Los payloads binarios ya se almacenan en contenedores Strata transaccionales (`ms_flow.strata_payloads`).

La biblioteca y el intercambio reutilizan el catálogo SQLite y los contenedores Arrow IPC de `ms_flow.strata`.

### Objetivos del plan

1. **Almacén global agnóstico (`ms_library`)** sobre `ms_flow.strata`, capaz de catalogar, versionar y consultar colecciones, datasets y modelos de cualquier app MolSuite sin conocer el dominio químico en su capa base.
2. **Ingesta y compactación desde proyectos Strata v2.** Copiar contenedores sellados cuando sean compatibles o volver a publicar las filas seleccionadas mediante las APIs de MolSuite.
3. **Separación clara entre Colecciones raíz, Capas (*facets*) y Datasets**:
   - **Colección raíz**: almacena las entidades/nodos base (moléculas por clase, receptores, complejos, etc.) en contenedores Strata con versiones inmutables (`ms_collection_versions`).
   - **Capa (*facet*)**: sub-colección Strata hija (`ms_collections.parent_collection_id`) enlazada a su colección raíz — p. ej. blobs estructurales, `descriptors.basic`, `descriptors.rdkit_2d`, `representations`, `fingerprints.*`, `binding_sites`, `prepared.*`, `embeddings.*`.
   - **Dataset**: selección nombrada sobre 1..N colecciones raíz (modo **`view`** como overlay `entity_set` `.arrow` + capas propias como `splits` o `activities`, consultado con DuckDB sin duplicar blobs; o modo **`materialized`** autocontenido).
4. **Registro de modelos ML y grafo de relaciones**: modelos (QSAR, embeddings como DrugCLIP, scoring) con sus métricas KV, artefactos y referencias a los datasets de entrenamiento/evaluación; más relaciones entre receptores, sitios de unión, complejos (incl. cross-docking), actividades y ligandos.
5. **Intercambio selectivo entre catálogos Strata.** Inventariar el origen, elegir secciones y capas, resolver sus dependencias e incorporar la selección a un proyecto nuevo o existente mediante copia persistente o referencia directa al proyecto de origen.
6. **Reutilización de colecciones precaracterizadas.** Publicar una versión de una colección con sus preparados y descriptores. Los proyectos pueden vincularla en solo lectura sin duplicar los contenedores. La biblioteca asigna IDs propios y conserva los identificadores externos con su fuente.
7. **Migración *read-only* de proyectos anteriores** (tanto **Esquema 1 / 0.14.x** con SQLite + `.vol` + Parquet shards, como **Esquema 2** de `feat/ipc-containers`, que Strata v2 rechaza al abrir) hacia `ms_library` o a un proyecto Strata v2 limpio.

### Qué se puede trabajar ya vs qué depende de cerrar Strata v2

Como Strata / IPC aún está terminando de estabilizarse en `ms_flow`, el plan separa explícitamente el trabajo desacoplado de las piezas dependientes:

| Bloque | Estado respecto a Strata v2 |
|---|---|
| **H0** (contratos) y **H1** (núcleo agnóstico de biblioteca) | La API actual expone `ProjectStore` y `Table`. Falta verificar con ellas el contrato de apertura, publicación y registro de versiones necesario para la biblioteca. |
| **H2** (identidad de biblioteca, colecciones de ligandos y lectura por referencia) y **H3** (datasets `view` con DuckDB + materialización) | El preparado local y la lectura de ubicaciones ya existen. La referencia persistente a una colección de biblioteca y su uso desde otro catálogo son parte de H2. |
| **H4** (receptores), **H5** (complejos, actividades, modelos) y **H6** (transferencia selectiva entre proyectos) | El remapeo de IDs y dependencias se coordina con H6 de [`plan_molsuite_strata.md`](plan_molsuite_strata.md). |
| **H7** (migrador *read-only* de Esquema 1 y Esquema 2) | **Independiente de escritura híbrida**; solo requiere las APIs de publicación de H1–H5. |

---

## 2. Glosario unificado y fronteras del ecosistema

Los tipos de catálogo `StrataCollection`, `CollectionVersion` y `StrataContainer` pertenecen a `ms_flow`. La biblioteca añade convenciones de publicación y AMDockVS aporta los perfiles químicos.

| Término | Capa | Significado exacto en Strata |
|---|---|---|
| **Strata (`ms_flow.strata`)** | `ms_flow` | Motor de almacenamiento tipo DuckLake: tablas `ms_*` en SQLite + contenedores `.arrows`/`.arrows.index` en buckets `data/<serie>/v1/0000/` + overlays `.arrow` + payloads transaccionales. **100 % libre de dominio.** |
| **`ms_library`** | Paquete hermano sobre `ms_flow` | Gestor del almacén externo global (catálogos, KV, colecciones raíz, capas/facets, datasets, modelos, manifiestos e intercambio). **Agnóstico de dominio** (no conoce química; sí puede usar la palabra *library* al vivir fuera de `ms_flow`). |
| **Catálogo (`lib_catalogs`)** | `ms_library` | Carpeta/taxonomía lógica jerárquica (`parent_id`) con metadatos clave-valor generales (`lib_catalog_kv`) que agrupa colecciones, datasets y modelos. |
| **Colección raíz** | `ms_library` + `ms_collections` | `StrataCollection` (`parent_collection_id = NULL`) que define un conjunto versionado de entidades primarias (p. ej. `amdockvs.molecules:small_molecule` o `amdockvs.molecules:protein`). |
| **Capa / Facet** | `ms_library` + `ms_collections` | `StrataCollection` hija (`parent_collection_id = <root_id>`) que añade un aspecto concreto a las entidades de la raíz (blobs estructurales, `descriptors.basic`, `descriptors.rdkit_2d`, `representations`, `fingerprints.*`, `binding_sites`, `prepared.*`, `embeddings.*`). |
| **Dataset (`lib_datasets`)** | `ms_library` + `overlays` | Selección nombrada sobre 1..N colecciones raíz: en modo **`view`** guarda un `entity_set` Arrow IPC (`members.arrow`) + capas propias del dataset (`splits`, `activities`); en modo **`materialized`** contiene su propia copia compactada. |
| **Modelo (`lib_models`)** | `ms_library` | Registro explícito de un modelo ML/QSAR/embeddings con métricas `lib_model_kv`, artefacto en Strata y referencias en `lib_model_datasets` a sus datasets de entrenamiento/evaluación. |
| **Manifiesto (`manifest.json`)** | `ms_library` | Metadatos internos de respaldo de una colección, dataset o modelo. El intercambio de proyectos se describe a partir de sus catálogos Strata. |
| **Perfiles / Adaptadores de dominio** | `AMDockVS` (`amdockvs.library`, extraíble luego a `ms_chem_schemas`) | Mapeo entre los 16 stores de `strata_store.py` / 6 tablas `amd_*` y los manifiestos de `ms_library`, plus export/import selectivo y migrador legacy. |

---

## 3. Reglas e invariantes (`S1`–`S13`)

Reglas vigentes que no se rompen:
- **`ms_flow` libre de dominio** ([`test/test_msflow_domain_free.py`](../test/test_msflow_domain_free.py)).
- **Escrituras mediante MolSuite.** Las escrituras de datos Strata pasan por las APIs de `ms_flow`, conforme a M7b. [Verificación de escrituras](../test/test_no_storage_writes.py).
- **Nunca habrá dos proyectos abiertos simultáneamente** (supuesto confirmado por Mario): el almacén no necesita arquitectura multi-escritor distribuida; basta SQLite WAL + lock de escritura (`journal.own`) para proteger contra corrupción accidental.
- **Sin capa `properties` duplicada**: todos los descriptores calculados (`mw`, `logp`, `hbd`, `hba`, `tpsa`, `rotatable_bonds`, `pains_matches`, etc. — definidos en [`MolecularDescriptors`](../src/amdockvs/core/record_fields.py#L5-L22)) viven únicamente en la capa `descriptors.basic`, al mismo nivel que `descriptors.rdkit_2d` o `descriptors.mordred`. El estado intrínseco no calculado (`has_3d`, `has_hs`, `is_minimized`, protonación, minimización) vive en `intrinsic_state`, y las etiquetas crudas importadas de SDF en `source_tags`.

### Invariantes de diseño

- **S1. Catálogo SQLite 100 % agnóstico de dominio.** `store.db` usa las tablas `ms_*` de Strata más las tablas genéricas `lib_*` (con `*_kv` tipadas). Nunca contiene tablas ni columnas químicas (`compounds`, `targets`, `complexes`, `mw`, `smiles`, etc.).
- **S2. Formato físico homogéneo Strata + separación blobs/columnas (hereda I13).** Todo dato estructurado y binario del almacén vive en contenedores Strata `.arrows` + `.arrows.index` y overlays `.arrow` bajo `data/`. Los blobs pesados (estructuras, preparados, poses congeladas) nunca comparten contenedor con capas columnares consultables (descriptores, representaciones, embeddings, sitios).
- **S3. DuckDB sobre Arrow como motor de consulta y filtrado.** Las consultas entre capas, filtros por descriptores y resolución de datasets `view` se ejecutan en DuckDB sobre las tablas Arrow de Strata, sin cargar blobs ni duplicar datos en SQLite.
- **S4. Catálogo para el intercambio.** La selección y la importación se resuelven desde los catálogos Strata de origen y destino. Los manifiestos internos de la biblioteca pueden respaldar la verificación y reconstrucción de `store.db` junto con `catalogs.json` y los índices `.arrows.index`.
- **S5. Publicación atómica.** Toda publicación (colección, versión, capa añadida, dataset o modelo) se construye en `staging/` con `fsync`, valida checksums, se promueve atómicamente a `data/` y cierra en una sola transacción de `store.db`.
- **S6. Versiones inmutables + capas aditivas.** Una `CollectionVersion` sellada nunca modifica sus contenedores existentes. Añadir una capa nueva (ej. `embeddings.drugclip_bs` o `prepared.ad4`) crea una sub-colección hija y actualiza el manifiesto de forma aditiva; cambiar entidades crea una nueva `CollectionVersion`.
- **S7. Datasets por referencia.** Las entidades base viven en colecciones raíz. Un dataset `view` conserva referencias a versiones concretas y a las entidades de la biblioteca en un overlay Arrow IPC. La materialización es una operación explícita.
- **S8. Dependencias explícitas entre capas (`depends_on`).** Ninguna exportación o importación puede emitir una capa sin incluir sus dependencias transitivas (o verificar su presencia en destino).
- **S9. Integridad verificable.** Cada lectura de contenedor verifica CRC32 por shard (hereda I16); la verificación del almacén valida `sha256` de cada archivo listado en `manifest.json`.
- **S10. Identidad estable y remapeo local.** Cada entidad publicada tiene un `library_entity_id` único en la biblioteca, independiente de su fuente y ubicación física. Sus identificadores externos conservan el espacio de nombres de la fuente. La copia asigna IDs y lotes en el destino y remapea relaciones. La referencia conserva los IDs del origen, identificados por su catálogo y versión. Los IDs de biblioteca y de procedencia se conservan en ambos casos.
- **S11. Separación de origen en actividades.** Toda actividad del dominio AMDockVS declara `origin_kind` (`experimental` | `predicted` | `docking_score`) para impedir contaminación de conjuntos de entrenamiento.
- **S12. Migración estrictamente *read-only*.** El migrador legacy (Esquema 1 y Esquema 2) abre el proyecto origen en `SQLite mode=ro&immutable=1` y nunca instancia `PayloadStore` ni escritores Strata sobre el proyecto viejo.
- **S13. Alcance de la transferencia.** Se transfieren datos seleccionados, dependencias y metadatos necesarios. `executor.db`, cachés, temporales, logs y locks quedan fuera de la selección.

---

## 4. Decisiones de diseño

| ID | Pregunta | Opciones | Recomendación |
|---|---|---|---|
| **D1** | Ubicación del paquete `ms_library` | **A)** Repositorio/paquete hermano `ms_library` (depende de `ms_flow`, alineado con `plan_molsuite_strata.md` línea 9 y libre de la deny-list `librar` de `ms_flow`).<br>**B)** Submódulo en `ms_flow` con otro nombre (`ms_flow.vault`). | **A (`ms_library`)**: ya está nombrado así en `plan_molsuite_strata.md`, mantiene `ms_flow` enfocado en orquestación + motor Strata, y permite que `ms_components` / Control Center y futuras apps lo consuman directamente. |
| **D2** | Ruta por defecto del almacén global | **A)** `~/.molsuite/library` (override por `$MOLSUITE_LIBRARY_HOME` y setting en `AppSettingsPanel`).<br>**B)** Carpeta elegida por el usuario en primera ejecución (default `~/.molsuite/library`). | **B** (default `~/.molsuite/library`, override por `$MOLSUITE_LIBRARY_HOME` para discos secundarios/HPC). |
| **D3** | API de transferencia y resolución de referencias | Identificar qué operaciones se pueden componer con `ProjectStore` y `Table` y cuáles requieren una ampliación de Strata. | Mantener en MolSuite el registro de contenedores y el remapeo físico reutilizable. AMDockVS interpreta y remapea las relaciones de su dominio. |
| **D4** | Acceso a colecciones de la biblioteca | Vincular una versión sellada en solo lectura o materializar una copia local cuando se necesite autonomía. | H2 incluye la vinculación para reutilizar preparados desde varios proyectos. |
| **D5** | Intercambio entre proyectos | Copiar la selección al catálogo y contenedores de destino o vincularla directamente al catálogo del proyecto origen en solo lectura. | Ambos modos admiten un proyecto nuevo o existente. La copia a un proyecto Strata ordinario permite trasladar la selección. |
| **D6** | `MOLECULE_SCHEMA` vs capa `descriptors.basic` al exportar | Hoy `StrataMoleculeStore` almacena las 13 columnas de [`MolecularDescriptors`](../src/amdockvs/core/record_fields.py#L5-L22) junto a los metadatos de molécula en `amd_molecules` por rapidez de vista. Al publicar en `ms_library`: **A)** Separarlas limpiamente en la capa `descriptors.basic` (sin duplicarlas en `intrinsic_state` ni `structures`).<br>**B)** Mantenerlas duplicadas en la colección raíz. | **A**: cumple estrictamente tu criterio de que MW/LogP/TPSA/PAINS viven solo en descriptores y permite importar moléculas con o sin descriptores elegidos. |

### Decisiones cerradas en H0 (2026-12-19)

Verificadas con `tmp_probe/probe_library_contract.py` y `tmp_probe/probe_library_layers.py` contra `ms_flow` 0.13.1.dev61.

- **D1 = A.** Repositorio hermano `ms_library` (`~/PycharmProjects/ms_library`), que solo depende de `ms_flow`, sin Qt ni química. Mario lo confirmó el 2026-12-19.
- **D2 = B.** Por defecto `$MOLSUITE_HOME/library` (`~/.molsuite/library`), override con `$MOLSUITE_LIBRARY_HOME` (`ms_library.library_home()`). El ajuste visible va en **Toolbox → Settings → MolSuite** (ver H8.1).
- **D3. El almacén es un catálogo Strata normal**, no un `store.db` propio: `<home>/project.db` + `data/`, marcado con `claim_layout("ms_library", "1")` (`ms_library.open_library()`). Así se reutiliza, sin reimplementarlo:
  - publicación atómica y limpieza al fallar: `ProjectStore.publish()` (la sonda confirma que un fallo antes del commit deja el catálogo intacto). `staging/` y el `fsync` manual de H1.2 sobran;
  - lectura desde una app: `open_library(readonly=True)` → `ProjectStore.open_readonly` + `Table`;
  - vinculación desde un proyecto: `ContainerReferences` funciona con la biblioteca abierta en solo lectura y con el proyecto en **otro sistema de archivos**, porque los hard links se crean dentro de la carpeta de la biblioteca (`.strata-references/`);
  - copia: volver a publicar con `Table.upsert` en el destino. La copia cruda de contenedores (H1.6) se deja para cuando una medición la pida.
- **D6 = A** (descriptores solo en `descriptors.basic`).
- **ID de biblioteca = `id` int64 de la tabla raíz**, asignado por `strata.allocate` en el catálogo de la biblioteca (nunca reutilizado, marca de agua alta). Una **capa** es su propia `Table` con filas indexadas por ese mismo `id` (`folder=collections/<uid>/layers/<capa>`). Añadir un grupo a una tabla ya publicada también funciona, pero una tabla por capa permite borrarla o vincularla por separado y mantiene S2. La copia a un proyecto asigna IDs locales y guarda `(library uuid, library_entity_id)` como procedencia. La referencia conserva los IDs de la biblioteca.

**Huecos encontrados (no bloquean H1):**
- **G1.** `ProjectStore.open_readonly` falla si la carpeta no admite escritura (`attempt to write a readonly database`: WAL necesita `-shm`). Una biblioteca compartida en un montaje de solo lectura (HPC) necesitaría en `ms_flow` un respaldo con `immutable=1`. Se arregla cuando exista ese caso.
- **G2.** Vincular requiere permiso de escritura en la carpeta de la biblioteca (`.strata-references/`). En una biblioteca ajena o de solo lectura, solo se puede copiar.
- **G3.** Las colecciones que registra `Table` (`<tabla>:<grupo>`, dominio `grouped`) quedan con `parent_collection_id = NULL`. La relación raíz ↔ capa la registra `ms_library` (en H1, `lib_layers`).

### Identidad y procedencia

| Identificador | Alcance y uso |
|---|---|
| `library_entity_id` | ID asignado al publicar, único en toda la biblioteca, también al combinar tipos, fuentes y colecciones. Persiste para la misma entidad al añadir capas, compactar o publicar otra versión que la conserve. Los valores asignados no se reutilizan. |
| `(entity_kind, source, source_id)` | Identificador externo consultable, por ejemplo `(small_molecule, chembl, CHEMBL941)`. La entidad puede tener varios identificadores externos. La versión de la fuente, cuando se conoce, se conserva como procedencia. |
| ID local de Strata o del proyecto | Identifica una fila, lote, contenedor o relación dentro de su catálogo. Una transferencia puede reasignarlo y debe actualizar las referencias que dependan de él. |

Guardar el ID de biblioteca en la tabla raíz y los IDs externos en una capa columnar Strata que se pueda consultar por identificador y por fuente sin abrir estructuras ni preparados. El catálogo guarda las referencias a esas colecciones. Quedan por decidir la representación física del ID, el índice de búsqueda si hace falta y la política de deduplicación química. InChIKey puede servir como señal cuando se defina esa política. Importar dos veces la misma selección y reconocer dos registros químicos como equivalentes son operaciones distintas.

---

## 5. Arquitectura y modelo de datos sobre Strata (estilo DuckLake)

### 5.1 Disposición física del almacén global (`ms_library`)

Reutiliza el layout bucketed de `ms_flow.strata_layout` (hasta 128 contenedores por carpeta `0000/`, 4096 shards o 4 GiB por contenedor):

```text
<MOLSUITE_LIBRARY_HOME>/
├── store.db                                        # SQLite WAL: tablas Strata (ms_*) + catálogo agnóstico (lib_*)
├── store.lock                                      # Lock de escritura (ms_flow.engine.journal.own)
├── catalogs.json                                   # Respaldo legible de la jerarquía de catálogos y sus KV
├── data/
│   ├── collections/
│   │   └── <collection_uid>/
│   │       ├── manifest.json                       # Modelo de datos completo: raíz + capas + esquemas + sha256 + kv
│   │       ├── root/v1/0000/c000001.arrows         # Entidades base con library_entity_id
│   │       ├── root/v1/0000/c000001.arrows.index
│   │       └── layers/
│   │           ├── source_identifiers/v1/0000/...          # IDs externos por fuente
│   │           ├── structures/v1/0000/c000001.arrows        # Blobs (S2 / I13: siempre separados de columnas)
│   │           ├── structures/v1/0000/c000001.arrows.index
│   │           ├── intrinsic_state/v1/0000/c000001.arrows   # Estado (protonación, minimización, has_3d, etc.)
│   │           ├── representations/v1/0000/c000001.arrows   # SMILES, InChIKey, SELFIES, secuencias
│   │           ├── descriptors.basic/v1/0000/c000001.arrows # MW, LogP, HBD, HBA, TPSA, PAINS...
│   │           ├── descriptors.rdkit_2d/v1/0000/...
│   │           ├── fingerprints.ecfp4_2048/v1/0000/...
│   │           ├── binding_sites/v1/0000/...
│   │           ├── prepared.ad4/v1/0000/...                 # Blobs derivados preparados por familia
│   │           └── embeddings.drugclip_bs/v1/0000/...       # Vectores float32 + model_id generador
│   ├── datasets/
│   │   └── <dataset_uid>/
│   │       ├── manifest.json                       # Fuentes (collection_uid, version_id), filtro, capas propias, links
│   │       ├── members.arrow                       # Overlay Arrow IPC: (member_id, collection_uid, version, library_entity_id)
│   │       └── layers/                             # Capas propias del dataset (splits, activities, labels, weights...)
│   │           ├── splits.scaffold_5fold/v1/0000/...
│   │           └── activities/v1/0000/...
│   └── models/
│       └── <model_uid>/
│           ├── manifest.json                       # Engine, task, métricas KV, refs a datasets train/test, sha256
│           ├── artifact/v1/0000/c000001.arrows     # Payload Strata del modelo (o archivos en artifact/ con sha256)
│           └── layers/
│               └── members/v1/0000/...             # Opcional: diagnóstico train/test/OOF (QSARModelMember)
└── staging/                                        # Área temporal atómica (barrida al abrir el almacén)
```

El catálogo registra cada contenedor en `ms_collections`, `ms_collection_versions` y `ms_containers`. DuckDB puede consultar capas Arrow IPC y cruzarlas con la tabla raíz por su clave declarada. Los cruces entre colecciones y los datasets de biblioteca usan `library_entity_id`.

### 5.2 Esquema de `store.db`: Strata (`ms_*`) + Catálogo agnóstico (`lib_*`)

`store.db` inicializa primero las tablas estándar de Strata (`ms_collections`, `ms_collection_versions`, `ms_containers`, `ms_artifacts`, `ms_project_meta`, `ms_strata_ranges`, `ms_payloads`) y añade únicamente las tablas de catálogo agnóstico `lib_*`:

```sql
-- Metadatos del almacén (complementa ms_project_meta)
-- Claves en ms_project_meta: 'lib_schema_version', 'store_uuid', 'created_at'

-- 1. Catálogos jerárquicos con metadatos generales clave-valor
CREATE TABLE lib_catalogs (
    id          TEXT PRIMARY KEY,
    parent_id   TEXT REFERENCES lib_catalogs(id) ON DELETE SET NULL,
    name        TEXT NOT NULL,
    description TEXT NOT NULL DEFAULT '',
    created_at  TEXT NOT NULL,
    updated_at  TEXT NOT NULL,
    UNIQUE(parent_id, name)
);

CREATE TABLE lib_catalog_kv (
    catalog_id TEXT NOT NULL REFERENCES lib_catalogs(id) ON DELETE CASCADE,
    key        TEXT NOT NULL,
    val_type   TEXT NOT NULL, -- 'str' | 'num' | 'bool' | 'json'
    val_str    TEXT,
    val_num    REAL,
    val_json   TEXT,
    PRIMARY KEY (catalog_id, key)
);
CREATE INDEX idx_lib_catalog_kv_str ON lib_catalog_kv(key, val_str);
CREATE INDEX idx_lib_catalog_kv_num ON lib_catalog_kv(key, val_num);

-- Pertenencia N:M de colecciones raíz, datasets y modelos a catálogos
CREATE TABLE lib_catalog_items (
    catalog_id TEXT NOT NULL REFERENCES lib_catalogs(id) ON DELETE CASCADE,
    item_kind  TEXT NOT NULL, -- 'collection' | 'dataset' | 'model'
    item_uid   TEXT NOT NULL,
    added_at   TEXT NOT NULL,
    PRIMARY KEY (catalog_id, item_kind, item_uid)
);
CREATE INDEX idx_lib_catalog_items_lookup ON lib_catalog_items(item_kind, item_uid);

-- 2. Metadatos de catálogo sobre colecciones raíz de Strata (ms_collections.id)
CREATE TABLE lib_collections (
    uid                 TEXT PRIMARY KEY,
    strata_collection_id INTEGER NOT NULL UNIQUE REFERENCES ms_collections(id) ON DELETE RESTRICT,
    name                TEXT NOT NULL,
    version             TEXT NOT NULL DEFAULT '1.0.0',
    kind                TEXT NOT NULL,       -- opaco, ej. 'amdockvs.ligand_collection'
    entity_type         TEXT NOT NULL,       -- opaco, ej. 'small_molecule', 'protein', 'complex'
    schema_version      INTEGER NOT NULL,
    origin              TEXT NOT NULL DEFAULT '',
    rel_path            TEXT NOT NULL,       -- 'data/collections/<uid>'
    manifest_sha256     TEXT NOT NULL,
    n_entities          INTEGER NOT NULL DEFAULT 0,
    total_bytes         INTEGER NOT NULL DEFAULT 0,
    sealed              INTEGER NOT NULL DEFAULT 1,
    created_at          TEXT NOT NULL
);
CREATE INDEX idx_lib_collections_kind ON lib_collections(kind, entity_type);

CREATE TABLE lib_collection_kv (
    collection_uid TEXT NOT NULL REFERENCES lib_collections(uid) ON DELETE CASCADE,
    key            TEXT NOT NULL,
    val_type       TEXT NOT NULL,
    val_str        TEXT,
    val_num        REAL,
    val_json       TEXT,
    PRIMARY KEY (collection_uid, key)
);
CREATE INDEX idx_lib_collection_kv_str ON lib_collection_kv(key, val_str);
CREATE INDEX idx_lib_collection_kv_num ON lib_collection_kv(key, val_num);

-- Índice de capas (facets) apuntando a su StrataCollection hija (ms_collections.parent_collection_id)
CREATE TABLE lib_layers (
    owner_kind           TEXT NOT NULL,      -- 'collection' | 'dataset' | 'model'
    owner_uid            TEXT NOT NULL,
    layer_id             TEXT NOT NULL,      -- ej. 'structures', 'descriptors.basic', 'embeddings.drugclip_bs'
    strata_collection_id INTEGER REFERENCES ms_collections(id) ON DELETE RESTRICT,
    semantic_type        TEXT NOT NULL,      -- ej. 'amdockvs.descriptors.block.v1'
    storage_kind         TEXT NOT NULL,      -- 'strata_blobs' | 'strata_table' | 'strata_delta' | 'overlay'
    cardinality          TEXT NOT NULL,      -- '1:1' | '1:N'
    required             INTEGER NOT NULL DEFAULT 0,
    depends_on_json      TEXT NOT NULL DEFAULT '[]',
    n_rows               INTEGER NOT NULL DEFAULT 0,
    n_bytes              INTEGER NOT NULL DEFAULT 0,
    sha256               TEXT NOT NULL,
    provenance_json      TEXT NOT NULL DEFAULT '{}',
    PRIMARY KEY (owner_kind, owner_uid, layer_id)
);
CREATE INDEX idx_lib_layers_semantic ON lib_layers(semantic_type);

-- 3. Datasets agnósticos (selecciones/vistas sobre 1..N colecciones raíz, o materializados)
CREATE TABLE lib_datasets (
    uid             TEXT PRIMARY KEY,
    name            TEXT NOT NULL,
    version         TEXT NOT NULL DEFAULT '1.0.0',
    kind            TEXT NOT NULL,           -- opaco, ej. 'amdockvs.qsar_dataset', 'amdockvs.screening_subset'
    mode            TEXT NOT NULL,           -- 'view' | 'materialized'
    schema_version  INTEGER NOT NULL,
    origin          TEXT NOT NULL DEFAULT '',
    rel_path        TEXT NOT NULL,           -- 'data/datasets/<uid>'
    manifest_sha256 TEXT NOT NULL,
    n_members       INTEGER NOT NULL DEFAULT 0,
    total_bytes     INTEGER NOT NULL DEFAULT 0,
    sealed          INTEGER NOT NULL DEFAULT 1,
    created_at      TEXT NOT NULL
);
CREATE INDEX idx_lib_datasets_kind ON lib_datasets(kind, mode);

CREATE TABLE lib_dataset_kv (
    dataset_uid TEXT NOT NULL REFERENCES lib_datasets(uid) ON DELETE CASCADE,
    key         TEXT NOT NULL,
    val_type    TEXT NOT NULL,
    val_str     TEXT,
    val_num     REAL,
    val_json    TEXT,
    PRIMARY KEY (dataset_uid, key)
);
CREATE INDEX idx_lib_dataset_kv_str ON lib_dataset_kv(key, val_str);
CREATE INDEX idx_lib_dataset_kv_num ON lib_dataset_kv(key, val_num);

-- Qué colecciones (y qué CollectionVersion) componen un dataset
CREATE TABLE lib_dataset_sources (
    dataset_uid       TEXT NOT NULL REFERENCES lib_datasets(uid) ON DELETE CASCADE,
    collection_uid    TEXT NOT NULL REFERENCES lib_collections(uid) ON DELETE RESTRICT,
    strata_version_id INTEGER REFERENCES ms_collection_versions(id) ON DELETE RESTRICT,
    alias             TEXT NOT NULL DEFAULT '',
    n_selected        INTEGER NOT NULL DEFAULT 0,
    PRIMARY KEY (dataset_uid, collection_uid, alias)
);

-- Enlaces explícitos entre colecciones y datasets (complejos <-> receptores/ligandos, actividades, etc.)
CREATE TABLE lib_item_links (
    id          TEXT PRIMARY KEY,
    source_kind TEXT NOT NULL,               -- 'collection' | 'dataset'
    source_uid  TEXT NOT NULL,
    target_kind TEXT NOT NULL,
    target_uid  TEXT NOT NULL,
    relation    TEXT NOT NULL,               -- ej. 'receptors', 'ligands', 'complexes', 'activities'
    layer_id    TEXT NOT NULL DEFAULT '',
    meta_json   TEXT NOT NULL DEFAULT '{}'
);
CREATE INDEX idx_lib_links_source ON lib_item_links(source_kind, source_uid, relation);
CREATE INDEX idx_lib_links_target ON lib_item_links(target_kind, target_uid, relation);

-- 4. Registro de modelos (QSAR, embeddings, scoring, etc.)
CREATE TABLE lib_models (
    uid             TEXT PRIMARY KEY,
    name            TEXT NOT NULL,
    version         TEXT NOT NULL DEFAULT '1.0.0',
    app_id          TEXT NOT NULL,           -- ej. 'amdockvs'
    kind            TEXT NOT NULL,           -- ej. 'qsar', 'embedding', 'scoring'
    task            TEXT NOT NULL DEFAULT '',-- ej. 'regression', 'classification', 'representation'
    engine          TEXT NOT NULL DEFAULT '',-- ej. 'sklearn', 'xgboost', 'torch', 'onnx'
    algorithm       TEXT NOT NULL DEFAULT '',
    rel_path        TEXT NOT NULL,           -- 'data/models/<uid>'
    artifact_sha256 TEXT NOT NULL,
    manifest_sha256 TEXT NOT NULL,
    total_bytes     INTEGER NOT NULL DEFAULT 0,
    created_at      TEXT NOT NULL
);
CREATE INDEX idx_lib_models_kind ON lib_models(app_id, kind, task);

CREATE TABLE lib_model_kv (
    model_uid TEXT NOT NULL REFERENCES lib_models(uid) ON DELETE CASCADE,
    key       TEXT NOT NULL,
    val_type  TEXT NOT NULL,
    val_str   TEXT,
    val_num   REAL,
    val_json  TEXT,
    PRIMARY KEY (model_uid, key)
);
CREATE INDEX idx_lib_model_kv_str ON lib_model_kv(key, val_str);
CREATE INDEX idx_lib_model_kv_num ON lib_model_kv(key, val_num);

-- Relación entre un modelo y sus datasets de entrenamiento / validación / evaluación
CREATE TABLE lib_model_datasets (
    model_uid   TEXT NOT NULL REFERENCES lib_models(uid) ON DELETE CASCADE,
    dataset_uid TEXT NOT NULL REFERENCES lib_datasets(uid) ON DELETE RESTRICT,
    role        TEXT NOT NULL,               -- 'train' | 'test' | 'validation' | 'cv_members' | 'reference'
    layer_id    TEXT NOT NULL DEFAULT '',
    meta_json   TEXT NOT NULL DEFAULT '{}',
    PRIMARY KEY (model_uid, dataset_uid, role, layer_id)
);
```

### 5.3 Contrato de `manifest.json` (modelo de datos autodescriptivo sobre Strata)

```json
{
  "format": "ms_library-collection-v1",
  "strata_format_version": 1,
  "uid": "col_egfr_receptors_v1",
  "name": "EGFR Kinase Structures",
  "version": "1.0.0",
  "kind": "amdockvs.receptor_collection",
  "schema_version": 1,
  "origin": "PDB + AlphaFold",
  "created_at": "2026-11-30T23:00:00Z",
  "sealed": true,
  "primary_entity": {
    "type": "protein",
    "id_column": "entity_id",
    "library_id_column": "library_entity_id",
    "shard_policy": {"target_rows": 4, "max_uncompressed_bytes": 2097152},
    "n_entities": 42
  },
  "kv": {
    "target_family": "Kinase",
    "has_binding_sites": true,
    "prepared_families": ["ad4"],
    "embedding_models": ["mdl_drugclip_v1"]
  },
  "layers": {
    "structures": {
      "label": "3D Models / Structures",
      "semantic_type": "amdockvs.receptor.models.v1",
      "storage": "strata_blobs",
      "strata_collection": "col_egfr_receptors_v1:structures",
      "rel_dir": "layers/structures/v1",
      "containers": [
        {"path": "0000/c000001.arrows", "index": "0000/c000001.arrows.index", "sha256": "...", "n_rows": 68, "n_bytes": 18400120}
      ],
      "cardinality": "1:N",
      "key_columns": ["entity_id", "model_idx"],
      "required": true,
      "depends_on": [],
      "provenance": {"sources": ["imported", "alphafold_db", "protonated", "minimized"]}
    },
    "intrinsic_state": {
      "label": "Intrinsic State (Protonation, Minimization, Metadata)",
      "semantic_type": "amdockvs.receptor.state.v1",
      "storage": "strata_table",
      "strata_collection": "col_egfr_receptors_v1:intrinsic_state",
      "rel_dir": "layers/intrinsic_state/v1",
      "containers": [{"path": "0000/c000001.arrows", "index": "0000/c000001.arrows.index", "sha256": "...", "n_rows": 68}],
      "cardinality": "1:N",
      "key_columns": ["entity_id", "model_idx"],
      "required": false,
      "depends_on": ["structures"],
      "provenance": {"protonation": "pdb2pqr@pH7.4", "minimization": "openmm"}
    },
    "binding_sites": {
      "label": "Binding Sites",
      "semantic_type": "amdockvs.receptor.binding_sites.v1",
      "storage": "strata_table",
      "strata_collection": "col_egfr_receptors_v1:binding_sites",
      "rel_dir": "layers/binding_sites/v1",
      "cardinality": "1:N",
      "key_columns": ["entity_id", "site_id"],
      "required": false,
      "depends_on": ["structures"],
      "provenance": {"generators": ["p2rank", "ligand", "manual"]}
    },
    "prepared.ad4": {
      "label": "Prepared Receptors (AD4 rigid / flex per BS)",
      "semantic_type": "amdockvs.receptor.prep.v1",
      "storage": "strata_blobs",
      "strata_collection": "col_egfr_receptors_v1:prepared.ad4",
      "rel_dir": "layers/prepared.ad4/v1",
      "cardinality": "1:N",
      "key_columns": ["entity_id", "site_id"],
      "required": false,
      "depends_on": ["structures", "binding_sites"],
      "provenance": {"family": "ad4", "tool": "ms_adtools"}
    },
    "embeddings.drugclip_bs": {
      "label": "DrugCLIP Pocket Embeddings",
      "semantic_type": "amdockvs.embeddings.v1",
      "storage": "strata_table",
      "strata_collection": "col_egfr_receptors_v1:embeddings.drugclip_bs",
      "rel_dir": "layers/embeddings.drugclip_bs/v1",
      "cardinality": "1:N",
      "key_columns": ["entity_id", "site_id"],
      "required": false,
      "depends_on": ["binding_sites"],
      "provenance": {"model_uid": "mdl_drugclip_v1", "dim": 512, "dtype": "float32"}
    }
  },
  "links": [
    {"relation": "complexes", "target_kind": "collection", "target_uid": "col_egfr_complexes_v1"}
  ]
}
```

### 5.4 Mapeo de dominio AMDockVS (Strata v2 `strata_store.py` ↔ `ms_library`)

Los adaptadores viven en AMDockVS (`src/amdockvs/library/`) y mapean directamente desde los 16 stores de [`strata_store.py`](../src/amdockvs/project/strata_store.py) + las 6 tablas de control `amd_*`:

#### A. Nodos principales: Moléculas / Ligandos (`amdockvs.ligand_collection`, particionables por `MoleculeType`)
| Capa (`layer_id`) | Tipo Strata | Cardinalidad | `depends_on` | Origen en AMDockVS Strata v2 |
|---|---|---|---|---|
| `structures` | `strata_blobs` (`.arrows`) | `1:1` o `1:N` | `[]` | `StrataMoleculeStore` (`record` / `stored_payload_id` / `current_payload_id`) + `MoleculeModelStore` (`source`, `is_active`, `data_payload_id`) |
| `source_identifiers` | `strata_table` (`.arrows`) | `1:N` | Raíz | Identificadores capturados al importar con la fuente identificada, por ejemplo ChEMBL o ZINC |
| `intrinsic_state` | `strata_table` (`.arrows`) | `1:1` / `1:N` | `["structures"]` | `name`, `molecule_type`, `usage_class`, `role_mask`, `n_atoms`, `has_3d`, `has_hs`, `is_minimized`, `conformer_count`, metadatos de protonación/minimización, `extra_data_json` |
| `source_tags` | `strata_table` (`.arrows`) | `1:1` | `["structures"]` | Tags SDF / propiedades crudas de importación (`properties_payload_id` en `strata_payloads`) |
| `representations` | `strata_table` (`.arrows`) | `1:N` | `["structures"]` | `MoleculeRepresentationStore` (`smiles_canonical`, `smiles_isomeric`, `inchikey`, `inchi`, `selfies`, `helm`, `sequence_*`) |
| `descriptors.basic` | `strata_table` (`.arrows`) | `1:1` | `["structures"]` | Las 13 columnas de [`MolecularDescriptors`](../src/amdockvs/core/record_fields.py#L5-L22) (`mw`, `logp`, `hbd`, `hba`, `tpsa`, `rotatable_bonds`, `fragment_count`, `ring_count`, `aromatic_ring_count`, `hetero_atom_count`, `heavy_atom_count`, `formal_charge`, `fraction_csp3`) + `pains_matches_json` |
| `descriptors.<block>` | `strata_table` (`.arrows`) | `1:1` | `["structures"]` | `DescriptorBlockStore` (`rdkit_2d`, `mordred`, etc., en columnas tipadas o JSON) |
| `fingerprints.<name>` | `strata_table` (`.arrows`) | `1:1` | `["structures"]` | `FingerprintStore` (`fp_binary`, con `fp_type`, `nbits`, `radius` en `provenance`) |
| `prepared.<family>` | `strata_blobs` (`.arrows`) | `1:1` | `["structures"]` | `LigandPrepStore` o contenedores derivados `ligandos/preparados/<family>` (con drops preservados en el contenedor) |
| `embeddings.<model>` | `strata_table` (`.arrows`) | `1:1` | `["structures"]` | Vectores densos (`fixed_size_list<float32>`), p. ej. DrugCLIP ligando, con `model_uid` en `provenance` |

#### B. Nodos principales: Receptores (`amdockvs.receptor_collection`)
| Capa (`layer_id`) | Tipo Strata | Cardinalidad | `depends_on` | Origen en AMDockVS Strata v2 |
|---|---|---|---|---|
| `structures` | `strata_blobs` (`.arrows`, shard ≤ 4 filas / 2 MiB) | `1:N` | `[]` | `StrataMoleculeStore` (`molecules:protein` / `role_mask & ROLE_RECEPTOR`) + `MoleculeModelStore` (PDB/CIF/PQR + `ModelSource` + pLDDT/pTM/PAE) |
| `intrinsic_state` | `strata_table` (`.arrows`) | `1:N` | `["structures"]` | `name`, `target_uid`, `sequence_aa`, estado de reparación/protonación/minimización y sus metadatos |
| `binding_sites` | `strata_table` (`.arrows`) | `1:N` | `["structures"]` | `BindingSiteStore` (`site_id`, `name`, `source`, `source_ref`, caja `center_*`/`size_*`, `score`, `flex_residues_json`, `is_active`, `extra_data_json`) |
| `prepared.<family>` | `strata_blobs` (`.arrows`) | `1:N` | `["structures", "binding_sites"]` | `ReceptorPrepStore` (rígido global `site_id=0` o rígido+flex por `site_id` + `warnings` + `error`) |
| `embeddings.<model>` | `strata_table` (`.arrows`) | `1:N` | `["binding_sites"]` | Vectores por bolsillo (`entity_id`, `site_id`, `vector`), p. ej. DrugCLIP BS, con `model_uid` en `provenance` |

#### C. Entidades relacionales, resultados y modelos
- **`amdockvs.complex_collection`** (`ComplexStore` + `InteractionStore`):
  - La raíz incluye `complex_id`, `name`, `receptor_ref`, `site_id`, `ligand_ref`, `purpose`, `is_native` y `metadata_json`. Las referencias a entidades de biblioteca se anclan a la versión de colección y al `library_entity_id`.
  - Capa `frozen_poses` (`strata_blobs`): `reference_receptor_payload_id` + `reference_ligand_payload_id` congelados (crítico para RMSD de redocking/cross-docking).
  - Capa opcional `interactions` (`strata_table`): `InteractionStore` (`ms_contactmap`).
  - `lib_item_links` enlaza la colección de complejos con sus colecciones de receptores, ligandos y datasets de actividad.
- **`amdockvs.activity_dataset`** (`ActivityStore`):
  - Capa `activities` (`strata_table`): `activity_id`, `ligand_inchikey`, `ligand_ref`, `target_uid`, `receptor_ref`, `site_id` (opcional), `complex_id` (opcional), `value`, `unit`, `activity_type`, `kind` (`continuous` | `categorical`), `origin_kind` (`experimental` | `predicted` | `docking_score`, **S11**), `model_uid` (si `predicted`), `source`, `description`.
- **`amdockvs.docking_results_dataset`** (para intercambio selectivo o publicación de campañas):
  - `runs` (`DockingRun` + protocolo JSON) + `summary` (`DockingResultStore` / `summary:<key>`) + `poses` (`payload:<key>` / `pose_payload_id`, respetando I13) + `interactions` opcional.
- **Modelos (`lib_models`)**:
  - **QSAR** (`QSARModel` + `QSARModelMemberStore`): artefacto del modelo serializado, métricas en `lib_model_kv` (`test_r2`, `test_rmse`, `q2`, `test_mcc`, `test_roc_auc`, `cv_mcc`), referencias en `lib_model_datasets` a los datasets `train`/`test` y capa opcional `members` con `observed`/`predicted`/`oof_*`.
  - **Embeddings / Scoring** (ej. DrugCLIP): registro en `lib_models` con `kind="embedding"`, `dim`, `modality` (`binding_site` | `ligand`) y artefacto o referencia de pesos.

---

## 6. Hitos y tareas de implementación

Flujo de trabajo: **un hito (o sub-hito) por sesión, tests primero viéndolos fallar, verificación contra las deny-list y gate medible antes de pasar al siguiente.**

---

### H0 — Cierre de decisiones y contrato de frontera (`ms_flow` ↔ `ms_library` ↔ `AMDockVS`)

**Objetivo.** Cerrar las decisiones técnicas que siguen abiertas y confirmar la superficie mínima de las APIs de MolSuite para catálogo, transferencia y referencias.

- [x] **H0.1** Resolver las decisiones técnicas pendientes de D1–D3 y D6 y elegir la representación física del ID de biblioteca. → §4 "Decisiones cerradas en H0".
- [x] **H0.2** Verificar el contrato de lectura y publicación de `ms_library` sobre `ProjectStore` y `Table`, incluyendo apertura del origen en solo lectura, adopción de contenedores y resolución de referencias, según M7b. → sondas en `tmp_probe/`; huecos G1–G3.
- [x] **H0.3** Crear el esqueleto del paquete `ms_library` (si D1 = A) con `pyproject.toml`, tests base y configuración `pytest` en `MSDD_312`. → `library_home()`, `open_library()`, 7 tests (incluye S1: sin palabras de dominio), instalado editable en `MSDD_312`.

**Criterio de cierre de H0.** Contrato de IDs y APIs acordado y esqueleto de `ms_library` importable en `MSDD_312`.

---

### H1 — Núcleo agnóstico de `ms_library` sobre Strata (`store.db`, manifiestos, KV, DAG de capas y reconstrucción)

**Objetivo.** Implementar el almacén genérico sobre `ms_flow.strata` con el contrato de acceso y publicación que confirme H0.

**Hecho 2026-12-19 — cómo quedó (difiere del borrador de abajo):**
- Una clase `Library` (`ms_library/library.py`) en lugar de `LibraryStore` + funciones sueltas. Item = colección, dataset o modelo (`item_kind`); uid `col_`/`ds_`/`mdl_`/`cat_` + uuid4.
- Esquema consolidado en 6 tablas: `lib_items`, `lib_kv` (owner, key; tipos str/int/float/bool/json), `lib_layers` (esquema Arrow en IPC con el grupo en los metadatos del campo; n_rows, n_bytes, sha256), `lib_links` (también cubrirá fuentes de datasets y datasets de modelos), `lib_catalogs` (árbol por `parent`), `lib_catalog_items`. Sin `lib_schema_version`: lo cubre `claim_layout("ms_library", "1")`. Sin lock propio: lo da `publish()`.
- Cada capa es un `Table` propio (`<uid>.<capa>`, carpeta `<kind>s/<uid>/<capa>/`) con el `id` de la raíz. Capas aditivas (`extend`); una capa existente no se reescribe nunca.
- Sin Pydantic: `manifest.json` se deriva de las filas y se escribe dentro de la publicación (atómico con `os.replace`; un rollback restaura el anterior). Su sha256 va en `lib_items`. `catalogs.json` guarda catálogos y pertenencias.
- `sha256` por capa = hash de las líneas `ruta:sha256` de sus contenedores vivos + `.arrows.index`.
- `rebuild_index()` reconstruye solo `lib_*`; las filas `ms_*` de Strata no (hueco G4b).
- `duckdb(uid)` registra en memoria las capas sin columnas binarias (ponytail: pasar a `scan()` cuando no quepan).
- `remove(uid)` rechaza si otro item lo enlaza; borra filas, roles Strata y carpeta.
- Gate: `examples/gate_h1.py` — 1M filas, 3 capas: publicar 0,82 s, join DuckDB 0,20 s, verify completo 0,15 s, byte corrupto detectado, índice reconstruido. 18 tests verdes.
- H1.6 (copia cruda) no se hizo: `GroupedTable.copy_group_from` ya cubre el caso cuando una medición lo pida.
- **G4.** `ms_flow` no tiene `Table.drop` público: `remove` usa el interno `catalog.remove(db, role)` y deja las filas de `ms_collections`. **G4b.** Reconstruir las filas `ms_*` desde disco necesitaría soporte en `ms_flow`.

**Tareas (borrador original):**
- [x] **H1.1 — `LibraryStore` y esquema `store.db`:**
  - Abrir o inicializar el catálogo con las APIs confirmadas en H0 y registrar sus tablas ligeras `lib_*`.
  - Versionado de esquema (`lib_schema_version = 1`), rechazo explícito de versiones futuras y lock de escritura único (`store.lock` vía `ms_flow.engine.journal.own`).
- [x] **H1.2 — Contratos Pydantic de `manifest.json` y publicación atómica:**
  - Modelos `CollectionManifest`, `DatasetManifest`, `ModelManifest`, `LayerSpec`, `ContainerRef`, `ItemLinkSpec`.
  - Publicación atómica desde `staging/` (`fsync`, `sha256` por archivo incluyendo companions `.arrows` + `.arrows.index`, `os.replace`, `dir fsync`, commit único en `store.db`).
  - Registro automático de las capas como `StrataCollection` hijas (`parent_collection_id`) en `ms_collections` + `lib_layers`.
- [x] **H1.3 — Resolvedor del DAG de capas (`resolve_layer_plan`)**
  - A partir del catálogo y las `layer_id` seleccionadas por el usuario, el resolvedor realiza estas operaciones.
    - Incluye `required=True` y la clausura transitiva de `depends_on`.
    - Detecta ciclos o dependencias faltantes.
    - Devuelve orden topológico, contenedores implicados y bytes totales estimados.
- [x] **H1.4 — API de Catálogos, KV y consultas con DuckDB:**
  - CRUD de `lib_catalogs` (árbol jerárquico + respaldo en `catalogs.json`) y `*_kv` tipadas (`str`, `num`, `bool`, `json`).
  - Buscador agnóstico de colecciones/datasets/modelos por `kind`, `origin`, filtros KV (`eq`, `in`, `gte`, `lte`, `contains`) y presencia de capas en `lib_layers` (`has_layer`, `semantic_type`).
  - Helper `open_library_duckdb(store, ...)` que expone cualquier conjunto de colecciones/capas Arrow IPC como vistas DuckDB bajo demanda.
- [x] **H1.5 — Verificación (`verify_store`) y reconstrucción (`rebuild_index`):**
  - `verify_store(full=False|True)`: comprueba presencia de archivos, `sha256` del manifiesto y (si `full=True`) CRC32 de shards en `.arrows`.
  - `rebuild_index()`: reconstruye `store.db` (`ms_*` + `lib_*`) escaneando `catalogs.json` y todos los `manifest.json` en `data/`.
- [ ] **H1.6 — Primitiva de copia/exportación de colecciones en `ms_flow.strata` (D3 / coordinado con H6 de Strata):**
  - Exponer en `ms_flow.strata` copia cruda de contenedores sellados (`copy_sealed_containers` / `export_collection`) y registro de contenedores adoptados sin decodificar bytes, preservando CRC32 y cumpliendo **M7b**.

**Tests (escribir primero):**
- `test_ms_flow_holds_no_domain_word` sigue verde tras H1.6.
- `test_library_store_creates_strata_catalog_and_lib_tables_domain_free` (S1).
- `test_manifest_roundtrip_and_sha256_tamper_detected` (S4, S9).
- `test_atomic_publish_survives_crash_before_db_commit` (S5).
- `test_layer_dag_resolves_transitive_deps_and_rejects_cycles` (S8).
- `test_kv_and_layer_queries_filter_numeric_ranges_and_semantics` (S1, S3).
- `test_rebuild_index_restores_identical_store_db_from_disk` (S4).

**Gate H1:** Script standalone (sin Qt ni AMDockVS) crea catálogos, publica una colección sintética multi-capa en Strata, consulta con DuckDB, corrompe un byte (detectado), borra `store.db` y lo reconstruye idéntico. Suites `ms_library` y `ms_flow` verdes.

---

### H2 — Colecciones base de moléculas/ligandos (AMDockVS Strata v2 ↔ `ms_library`)

**Objetivo:** Exportar moléculas/ligandos desde proyectos Strata v2 (tanto colecciones `StrataMoleculeStore` como bibliotecas HTPVS por rangos/shards) hacia `amdockvs.ligand_collection`, e importar selectivamente por capas.

**Tareas:**
- [ ] **H2.1 — Contratos de capas de `amdockvs.ligand_collection` (`amdockvs/library/schemas.py`):**
  - Definir el ID estable en la tabla raíz y el esquema Arrow de `source_identifiers` con `library_entity_id`, `entity_kind`, `source`, `source_id` y versión de la fuente cuando se conozca. Mantener un vínculo explícito de la raíz con cada capa, aunque se copien sus contenedores sin decodificar.
  - Definir esquemas Arrow explícitos para `structures`, `intrinsic_state`, `source_tags`, `representations`, `descriptors.basic`, `descriptors.<block>`, `fingerprints.<name>`, `prepared.<family>`, `embeddings.<model>`.
  - Conservar los identificadores disponibles como parte de la procedencia de cada entidad publicada, independientemente de las capas de caracterización elegidas. El descargador de ChEMBL ya devuelve el ID junto al SMILES. El adaptador debe conservar la fuente explícitamente y admitir entidades sin ID externo. [Descargador de ChEMBL](../src/amdockvs/io/downloads.py#L280)
  - Asegurar **D6**: las 13 columnas de [`MolecularDescriptors`](../src/amdockvs/core/record_fields.py#L5-L22) + `pains_matches` van **solo** en `descriptors.basic` (nunca duplicadas en `intrinsic_state`).
  - Generador de resumen estadístico para `lib_collection_kv` (`n_entities`, `molecule_type`, `source_format`, `has_3d`, percentiles `mw`/`logp`/`tpsa` si existe `descriptors.basic`, `prepared_families`).
- [ ] **H2.2 — Exportación desde biblioteca HTPVS Strata (rangos/shards) → Colección:**
  - **Camino rápido (zero-decode):** si no hay exclusiones activas, huecos ni shards retirados, copiar contenedores `.arrows` sellados directamente vía `ms_flow.strata` (H1.6).
  - **Camino compactado.** Si hay exclusiones activas o shards dispersos, usar las APIs de MolSuite en los workers para publicar contenedores densos y alinear las capas seleccionadas con las filas resultantes.
- [ ] **H2.3 — Exportación desde `StrataMoleculeStore` (moléculas con estado/deltas) → Colección:**
  - Compactar/leer la vista vigente (respetando `role_override` y `exclusions`) y escribir en streaming por workers:
    - `structures` (blobs desde `record` / `strata_payloads` + `MoleculeModelStore`), separado de columnas (**S2 / I13**).
    - Capas seleccionadas en `ExportPlan`: `intrinsic_state`, `source_tags`, `representations`, `descriptors.basic`, `descriptors.<block>`, `fingerprints.<name>`, `prepared.<family>`, `embeddings.<model>`.
- [ ] **H2.4 — Importación selectiva de `ligand_collection` → Proyecto AMDockVS Strata v2:**
  - Leer únicamente las capas del `ImportPlan` resuelto por `resolve_layer_plan` (las capas no elegidas ni se abren).
  - **Vincular.** Registrar en el catálogo del proyecto la biblioteca, la colección y la versión sellada con sus capas seleccionadas. Cuando se seleccionen entidades concretas, guardar los IDs de biblioteca en una selección columnar Strata. Resolver el preparado por entidad, versión y familia con las APIs de MolSuite. Aprovechar la lectura por ubicación que ya usan [`LigandPrepStore`](../src/amdockvs/project/strata_store.py#L2213) y el [repositorio de docking](../src/amdockvs/docking/repository.py#L104). Informar si la biblioteca o la versión ya no se puede abrir.
  - **Materializar.** Adoptar contenedores sellados cuando sean compatibles o escribir las filas elegidas con las APIs de Strata. Aplicar el remapeo de H6 y conservar los IDs de biblioteca y de procedencia.
- [ ] **H2.5 — Adición incremental de capas a colecciones selladas (S6):**
  - API `add_layer(collection_uid, layer_spec, data_or_containers)` para anexar `descriptors.rdkit_2d`, `prepared.ad4` o `embeddings.drugclip_lig_v1` sobre una colección existente sin reescribir `structures`.

**Tests (escribir primero):**
- `test_export_htpvs_clean_copies_sealed_arrows_without_decoding`.
- `test_export_htpvs_with_exclusions_compacts_dense_and_realigns_layers`.
- `test_export_strata_molecules_separates_blobs_and_puts_mw_logp_only_in_descriptors_basic` (S2, D6).
- `test_import_selective_layers_never_opens_unselected_containers`.
- Publicar una muestra de ChEMBL y registros de otra fuente con IDs externos que se solapen. Verificar que se pueden consultar por fuente y que cada entidad tiene un ID de biblioteca distinto. Repetir tras añadir una capa o compactar.
- Vincular la misma versión con preparados desde dos proyectos, reabrirlos y verificar que ambos leen los mismos contenedores sin copias persistentes en sus carpetas.
- `test_add_layer_to_sealed_collection_preserves_structures_sha256` (S6).
- `test_no_storage_writes.py` y `test_msflow_domain_free.py` verdes.

**Criterio de cierre de H2.** Publicar una muestra preparada de ChEMBL y consumirla desde dos proyectos por referencia. Verificar la identidad tras reabrir y el round-trip materializado con 10k moléculas y 100k ligandos HTPVS con exclusiones.

---

### H3 — Datasets (vistas DuckDB por descriptores, selecciones multi-colección y materialización)

**Objetivo:** Implementar **Datasets** como entidades de primera clase distintas de las colecciones raíz: filtrar 1..N colecciones usando DuckDB sobre capas columnares sin abrir blobs, guardar vistas ligeras (`members.arrow`) y materializar cuando se necesite.

**Tareas:**
- [ ] **H3.1 — Motor de selección columnar con DuckDB sobre Strata (`query_collection_entities`):**
  - Evaluar predicados SQL/estructurados sobre `descriptors.*`, `representations` e `intrinsic_state` directamente sobre sus contenedores `.arrows` vía DuckDB **sin abrir `structures`** (**S2, S3**).
  - Soportar cruces con varias colecciones y resolver sus miembros por ID de biblioteca.
- [ ] **H3.2 — Creación de Dataset en modo `view`:**
  - Escribir `members.arrow` con `member_id`, `collection_uid`, referencia a la versión sellada y `library_entity_id` usando las APIs de MolSuite.
  - Registrar `manifest.json` (`mode="view"`, `sources`, `selection_criteria`, `kv` con estadísticas del subconjunto), `lib_datasets`, `lib_dataset_sources` (anclado a `strata_version_id` con `ON DELETE RESTRICT`) y `lib_dataset_kv`.
  - Permitir añadir capas propias del dataset (`splits.<name>`, `labels`, `weights`, `activities`) indexadas por `member_id`.
- [ ] **H3.3 — Materialización de Dataset (`materialize_dataset`):**
  - Resolver los miembros de `members.arrow` en sus versiones de origen y extraer únicamente sus filas en las capas seleccionadas.
- [ ] **H3.4 — Importación de Dataset a Proyecto AMDockVS:**
  - Importar un dataset `view` leyendo solo los shards/filas que cubren `members.arrow` y las capas marcadas en `ImportPlan`.
  - Opcionalmente crear automáticamente un `MoleculeSet` en el proyecto destino con el nombre del dataset (p. ej. `SetPurpose.QSAR` o `CUSTOM`).

**Tests (escribir primero):**
- `test_create_view_dataset_by_descriptor_filter_opens_no_structures_blobs` (parchear lectura de `structures` para fallar, **S2/S3**).
- `test_view_dataset_combines_multiple_collections_without_duplicating_blobs` (S7).
- `test_delete_collection_refused_while_referenced_by_view_dataset` (S7).
- `test_materialize_dataset_produces_self_contained_strata_containers`.
- `test_import_view_dataset_brings_only_selected_members_and_layers`.

**Gate H3:** Filtrar 1M ligandos por `descriptors.basic` (MW, LogP, PAINS) con DuckDB y crear dataset `view` en < 1 s sin abrir `structures`; importación selectiva verde en AMDockVS.

---

### H4 — Colecciones de receptores y sus capas

**Objetivo:** Soportar el segundo nodo principal (`receptor`) con múltiples modelos 3D, procedencia, estado intrínseco, sitios de unión, preparados rígido/flex y embeddings de bolsillo (ej. DrugCLIP).

**Tareas:**
- [ ] **H4.1 — Contratos de capas de `amdockvs.receptor_collection`:**
  - Usar política de shard para proteínas de Strata (`≤ 4` filas o `2 MiB` sin comprimir por shard; estructuras mayores en shard propio, alineado con [strata-layout.md](strata-layout.md#L66)).
  - Esquemas Arrow para `structures` (`MoleculeModelStore` + `ModelSource` + `data_payload_id` pLDDT/pTM/PAE), `intrinsic_state` (reparación, protonación, minimización + metadatos), `binding_sites` (`BindingSiteStore`), `prepared.<family>` (`ReceptorPrepStore`: rígido global `site_id=0` y rígido+flex por `site_id`), `embeddings.<model>` (`entity_id`, `site_id`, `vector`).
- [ ] **H4.2 — Exportación de receptores desde Proyecto AMDockVS Strata v2 → `ms_library`:**
  - Extraer receptores (`role_mask & ROLE_RECEPTOR`) y las capas elegidas en `ExportPlan`.
  - Validar DAG de dependencias: `prepared.<family>` con `site_id > 0` exige `binding_sites` + `structures`; `embeddings.<model>` de BS exige `binding_sites`.
- [ ] **H4.3 — Importación selectiva de receptores → Proyecto AMDockVS Strata v2:**
  - Remapear `entity_id` y `BindingSite.id` locales manteniendo mapa `(collection_uid, store_entity_id, store_site_id) → (local_molecule_id, local_site_id)` para reconstruir `ReceptorPrepStore` y futuras referencias de complejos (**S10**).
  - Detección de duplicados por `target_uid` / hash estructural con política explícita (`skip` | `rename` | `merge_layers`).

**Tests (escribir primero):**
- `test_receptor_roundtrip_preserves_multiple_models_provenance_and_intrinsic_state`.
- `test_receptor_binding_sites_and_flex_prepared_remap_site_ids_cleanly` (S10).
- `test_receptor_selective_import_skips_unselected_prepared_and_embedding_layers`.
- `test_receptor_embedding_layer_enforces_binding_site_dependency_and_model_provenance`.

**Gate H4:** Round-trip de receptores con varios modelos (`imported` + `protonated` + `minimized`), múltiples sitios de unión (rígido global + flex por BS) y embeddings simulados tipo DrugCLIP; cero FKs/IDs rotos.

---

### H5 — Complejos (incl. cross-docking), Actividades y Registro de Modelos

**Objetivo:** Completar el grafo de datos relacionados entre receptores, ligandos, complejos, bioactividades y modelos ML/QSAR/embeddings.

**Tareas:**
- [ ] **H5.1 — `amdockvs.complex_collection` (redocking, rescoring y cross-docking):**
  - Exportar la tabla raíz de complejos desde `ComplexStore` y `strata_payloads` con referencias al receptor, sitio y ligando mediante el contrato de identidad. Incluir la capa `frozen_poses` y, si se selecciona, `interactions`.
  - Soportar explícitamente N ligandos asociados a un mismo `(receptor, site_id)` para cross-docking sin duplicar el receptor ni sus capas.
  - Registrar `lib_item_links` hacia las colecciones de receptores y ligandos; al importar/exportar permitir modo *enlazado* o *autocontenido*.
- [ ] **H5.2 — `amdockvs.activity_dataset` (actividad por ligando, target y complejo):**
  - Exportar desde `ActivityStore` exigiendo/infiriendo `target_uid` y declarando `origin_kind` (`experimental` | `predicted` | `docking_score`, **S11**), con enlace opcional a `complex_id` y `model_uid`.
  - Al importar a AMDockVS, resolver el ligando por su referencia de origen o de biblioteca e importar la dependencia si hace falta. Escribir en `ActivityStore` y remapear `ComplexStore.activity_id` cuando corresponda.
- [ ] **H5.3 — Registro de Modelos (`lib_models` + `lib_model_datasets`):**
  - Exportación de `QSARModel` (tabla `amd_qsar_models` + artefacto en `strata_payloads` / `models/` + `QSARModelMemberStore`):
    - Guardar artefacto con `sha256`, metadatos en `lib_models`, métricas (`test_r2`, `test_rmse`, `q2`, `test_mcc`, `test_roc_auc`, `cv_mcc`) en `lib_model_kv`.
    - Enlazar o crear el dataset de entrenamiento/test (`lib_model_datasets` con roles `train`, `test`, `cv_members`) y capa opcional `members`.
  - Importación de modelo a AMDockVS:
    - *Modo solo inferencia:* restaura el artefacto y fila en `amd_qsar_models` listo para predecir.
    - *Modo completo:* trae además el dataset de entrenamiento/test y `QSARModelMemberStore` para inspección completa de diagnósticos.
  - Soporte de registro para modelos de embeddings/scoring (ej. DrugCLIP) referenciados desde `provenance.model_uid` en capas `embeddings.*`.

**Tests (escribir primero):**
- `test_complex_collection_roundtrip_preserves_frozen_poses_and_crossdocking_links`.
- `test_activity_dataset_requires_target_uid_and_enforces_origin_kind` (S11).
- `test_qsar_model_export_registers_metrics_kv_and_training_dataset_refs`.
- `test_qsar_model_import_inference_only_vs_full_diagnostics`.
- `test_delete_training_dataset_refused_while_referenced_by_model`.

**Gate H5:** Flujo e2e completo: exportar receptores + ligandos + complejos (redocking y cross-docking) + actividades + modelo QSAR → importar selectivamente en un proyecto Strata v2 vacío → predecir con el modelo QSAR y comprobar RMSD de redocking contra la pose congelada.

---

### H6 — Intercambio selectivo entre proyectos Strata

**Objetivo.** Importar las secciones y capas elegidas en un proyecto nuevo o sumarlas a uno existente. La importación ofrece **Copiar datos** para persistirlos en el destino y **Vincular al proyecto origen** para leerlos donde están. El proyecto origen puede ser cualquier proyecto Strata compatible. Para trasladar una copia a otra máquina se usa una carpeta de proyecto Strata ordinaria.

- [ ] **H6.1 — Inventario y selección.** Leer el catálogo de origen en solo lectura. Mostrar secciones, capas, versiones, conteos y dependencias. Permitir elegir receptores, ligandos, complejos, sets, actividades, QSAR, resultados de docking y otras secciones disponibles. Resolver las dependencias transitivas con la versión adecuada del origen o con una referencia compatible ya disponible en el destino.
- [ ] **H6.2 — Validación común.** Verificar antes de publicar la compatibilidad del esquema y la disponibilidad de las versiones, contenedores y dependencias de la selección. Publicar juntos los cambios del destino. Un fallo debe preservar sus datos previos y permitir un reintento sin volver a aplicar la misma operación.
- [ ] **H6.3 — Copiar datos.** Persistir en el proyecto destino las capas y dependencias que necesita para abrir la selección y usarla por sí solo. Materializar también las dependencias que en el origen estén vinculadas a otro proyecto o a la biblioteca. Reservar IDs locales y mapear desde el catálogo, colección y versión del origen, además del tipo e ID local, donde correspondan. Aplicar el mapa a las relaciones, exclusiones y claves internas. Guardar mapas de gran volumen en Strata Arrow IPC. Adoptar copias de contenedores sellados cuando sean compatibles con el remapeo. Para selecciones parciales o claves que deban reescribirse, publicar las filas correspondientes con las APIs de MolSuite.
- [ ] **H6.4 — Vincular al proyecto origen.** Registrar en el destino la identidad y ubicación del catálogo origen, las colecciones y versiones retenidas, y la selección de capas o filas. Guardar las selecciones grandes en Strata Arrow IPC. Abrir el origen en solo lectura mediante MolSuite. Resolver sus contenedores e índices con la raíz del origen y sus entidades con la identidad del catálogo, la colección, la versión y el ID de origen. De esta forma, dos proyectos pueden usar el mismo ID local sin ambigüedad. Los contenedores siguen perteneciendo al origen.
- [ ] **H6.5 — Ciclo de vida del vínculo.** MolSuite debe poder retener las versiones y dependencias seleccionadas al compactar o publicar otras versiones en el origen. La baja de un vínculo en el destino solo elimina su registro y su selección. Si la carpeta de origen se mueve, permitir actualizar su ubicación comprobando que corresponde al mismo catálogo y a las versiones esperadas. Si falta el origen o una versión, identificar la referencia que no se pudo resolver.

**Resolución de rutas.** Strata ya recibe el catálogo al resolver rutas y usa como raíz la carpeta de su base de datos. El vínculo puede conservar las rutas relativas del origen y leerlas en ese contexto. La ubicación del catálogo sirve para encontrarlo. La identidad y las versiones permiten comprobar qué se está leyendo y qué debe retener el origen. [Resolución de rutas en MolSuite](../../ms_flow/src/ms_flow/strata_layout.py#L15) · [Retiro de versiones y contenedores](../../ms_flow/src/ms_flow/core/data/catalog.py#L263)

**Implementación para ligandos.** **Add project** añade el catálogo a la lista de **Import Ligands**. La primera pestaña, **Project selection**, permite elegir copia o vínculo, IDs y rangos inclusivos, estructuras originales y actuales, preparados, descriptores, propiedades y actividades. El origen usa las opciones de **Filters** y **Prepare** cuando se habilitan para ese proyecto. **Import** encola el trabajo y su progreso aparece en la vista de ligandos y el monitor. El destino conserva los IDs de origen que puede adoptar y asigna nuevos IDs para las colisiones y las moléculas transformadas. Las copias reutilizan los bloques Arrow compatibles y reagrupan las filas de moléculas según el tamaño de shard del destino. Strata rota los contenedores al llegar a sus límites de shards o bytes. Los binarios vinculados se leen desde entradas Arrow retenidas mediante enlaces duros en el origen. Los resultados nuevos se escriben en el destino. La API de MolSuite permite actualizar la ubicación tras mover el origen. El retiro automático de archivos retenidos queda pendiente. [Adaptador de AMDockVS](../src/amdockvs/project/interchange.py) · [Retención de contenedores en MolSuite](../../ms_flow/src/ms_flow/core/data/references.py)

**Criterios de cierre de H6.**

- Exportar una selección a un proyecto Strata ordinario y reabrirlo con AMDockVS. Verificar que solo se publicaron las secciones elegidas y sus dependencias.
- Probar ambos modos en un proyecto vacío y en otro que ya tenga IDs locales y lotes coincidentes. Verificar que las relaciones apuntan a las filas correctas y que se conservó el contenido previo.
- Repetir la operación tras un fallo antes de publicar. Verificar una sola aplicación de la transferencia y la ausencia de relaciones huérfanas.
- Reabrir una copia con el proyecto origen fuera de alcance y comprobar que conserva las capas y relaciones elegidas.
- Reabrir una selección vinculada, comprobar que lee los contenedores del origen y que no existen copias persistentes en el destino. Compactar el origen, mover su carpeta y volver a vincular la ubicación conservando la misma versión. Verificar que quitar el vínculo en el destino deja intactos los datos del origen.

---

### H7 — Migración *read-only* de proyectos legacy (Esquema 1 y Esquema 2 → `ms_library` / Strata v2)

**Objetivo:** Rescatar proyectos AMDockVS anteriores que Strata v2 (`PROJECT_SCHEMA = 3`) rechaza al abrir, sin reintroducir migraciones in-place en `ms_flow`.

**Tareas:**
- [ ] **H7.1 — Detector y lectores *read-only* (`amdockvs/migration/legacy_reader.py`):**
  - Abrir `project.db` exclusivamente con SQLite `URI mode=ro&immutable=1` (**S12**).
  - Detectar automáticamente la generación del proyecto origen:
    - **Esquema 1 (0.14.x):** tablas SQLite clásicas (`molecules`, `binding_sites`, etc.) + `volumes/*.vol` + shards Parquet legacy (`PAR1`/`MSHARD`).
    - **Esquema 2 (`feat/ipc-containers`):** tablas SQLite clásicas + `volumes/*.vol` (o primeros contenedores `strata_payloads`) + contenedores `.arrows` de shards IPC.
  - Lector *read-only* ligero de `volumes/*.vol` (sin instanciar `PayloadStore`, cuyo constructor escribe) y lector *read-only* de shards Parquet/IPC antiguos.
- [ ] **H7.2 — Diagnóstico previo (`inspect_legacy_project`):**
  - Generar `MigrationReport` con inventario rescatable y advertencias sobre sitios sin caja válida, residuos flexibles huérfanos, preparados obsoletos o payloads faltantes o corruptos.
- [ ] **H7.3 — Volcado a `ms_library` (`migrate_legacy_to_library`):**
  - Reutilizar directamente los writers y contratos de **H2, H4 y H5** para publicar en `ms_library`:
    - Ligandos (desde filas SQLite + `.vol`, Parquet shards v1 o IPC shards v2) → `amdockvs.ligand_collection` Strata.
    - Receptores + modelos + sitios válidos → `amdockvs.receptor_collection`.
    - Complejos, actividades y modelos QSAR → colecciones/datasets/modelos correspondientes.
  - Registrar trazabilidad (`origin="migrated_from:<legacy_project>@schema_<N>"`) en `*_kv`.

**Tests (escribir primero):**
- `test_legacy_reader_never_modifies_source_directory_bytes` (SHA-256 del directorio entero antes y después, **S12**).
- `test_migrate_schema1_rows_and_volumes_project_to_library`.
- `test_migrate_schema1_parquet_shards_project_to_library`.
- `test_migrate_schema2_ipc_project_to_library`.
- `test_inspect_legacy_reports_invalid_sites_and_continues_cleanly`.

**Gate H7:** Ejecutar sobre copias temporales de proyectos reales Esquema 1 y Esquema 2 en `HOME` temporal: carpeta origen byte-a-byte intacta, colecciones verificadas con `verify_store(full=True)` e importables en un proyecto Strata v2 nuevo.

---

### H8 — Integración UI (AMDockVS + explorador reutilizable en `ms_components`)

**Objetivo:** Exponer todo el flujo en UI sin bloquear Qt (`run_async` + jobs `ms_flow` + `JobFollower`), manteniendo los widgets del navegador de catálogos/datasets/modelos agnósticos de dominio en `ms_components` para poder reutilizarlos en el Toolbox (`ms_toolbox`).

**Tareas:**
- [ ] **H8.1 — La biblioteca en MolSuite Toolbox (`ms_toolbox`):**
  - Pestaña **Libraries** junto a Projects, Apps y Settings: colecciones, datasets y modelos con su tamaño, versión y ubicación; renombrar y borrar, con aviso si algún proyecto conocido la vincula. Toolbox no gana química: la creación y publicación desde datos de una app siguen en esa app.
  - `library_home` (default D2) en **Settings → MolSuite**, con las acciones de mantenimiento (*Verify library*, *Rebuild index*, espacio usado).
  - Las apps siguen sin depender de Toolbox: leen la misma ubicación con `ms_library.library_home()`.
- [ ] **H8.2 — Intercambio selectivo entre proyectos**
  - Árbol de secciones/nodos y capas disponibles en el proyecto Strata v2 actual con conteos y tamaño estimado.
  - Checkboxes con resolución automática del DAG `depends_on` y explicación visual de dependencias añadidas.
  - Elegir como destino un catálogo de proyecto Strata nuevo o existente, o publicar la selección en el almacén global `ms_library`.
  - Al importar desde otro proyecto, mostrar **Copiar datos** y **Vincular al proyecto origen**. Mostrar el proyecto y las versiones a las que se vinculará la selección y permitir actualizar la ubicación si el origen se movió.
- [ ] **H8.3 — Explorador de `ms_library` e Importación Selectiva (`LibraryBrowser` en `ms_components` + adaptador AMDockVS):**
  - Navegador por **Catálogos**, **Colecciones**, **Datasets** y **Modelos** alimentado por `store.db`.
  - Filtros dinámicos por `*_kv` (origen, tipo, tags, rangos numéricos) y presencia de capas en `lib_layers`.
  - Constructor interactivo de Dataset `view` con vista previa instantánea del conteo vía DuckDB sobre `descriptors.*` (sin abrir blobs).
  - Seleccionar capas y elegir si se vinculan en solo lectura o se materializan. Mostrar el origen y la versión de lo que se reutiliza.
- [ ] **H8.4 — Asistente "Migrate legacy project..." en AMDockVS:**
  - Seleccionar carpeta legacy (Esquema 1 o 2) → mostrar `MigrationReport` → elegir qué publicar en `ms_library` → ejecutar en segundo plano con progreso.

**Tests (escribir primero, Qt offscreen):**
- `test_export_dialog_auto_checks_layer_dependencies`.
- `test_library_browser_filters_by_kv_and_layer_presence`.
- `test_import_dialog_passes_exact_layer_subset_to_api`.
- `test_legacy_migration_dialog_shows_report_before_running`.

**Gate H8:** Suite UI (`-m ui`, `QT_QPA_PLATFORM=offscreen`) verde; smoke test interactivo sin lag en GUI exportando/importando 100k ligandos.

---

## 7. Matriz de fallos y verificaciones críticas

| Fallo / Riesgo | Comportamiento esperado | Invariante | Hito |
|---|---|---|---|
| Crash durante publicación en `ms_library` | `staging/` barrido al reabrir; `store.db` sin filas huérfanas | S5 | H1, H2 |
| Archivo `.arrows`/`.arrow` alterado o truncado | `verify_store` y apertura fallan con error explícito (CRC32 / SHA-256) | S9 | H1 |
| Pérdida o corrupción de `store.db` | `rebuild_index()` reconstruye tablas `ms_*` y `lib_*` desde manifiestos y `catalogs.json` | S4 | H1 |
| Palabra de dominio (`ligand`, `library`, etc.) filtrada en `ms_flow` | `test_msflow_domain_free.py` falla | S1 | H1 |
| Escritura directa de Arrow/Parquet fuera de `ms_flow` | `test_no_storage_writes.py` falla | M7b | H2 |
| Selección de capa sin su `depends_on` | `resolve_layer_plan` la incluye o rechaza plan inválido | S8 | H1, H2, H4 |
| Filtro de dataset por descriptores abre `structures` | Test falla si se abre contenedor de blobs; solo DuckDB sobre capas columnares | S2, S3 | H3 |
| Borrado de colección referenciada por dataset `view` o modelo | Rechazado por `ON DELETE RESTRICT` listando dependientes | S7 | H3, H5 |
| Colisión de IDs locales o lotes al copiar a otro proyecto | Nueva asignación en destino y remapeo de relaciones y capas de la selección | S10 | H2, H4, H6 |
| Dos catálogos vinculados usan los mismos IDs locales | Resolver cada referencia con la identidad de su origen y versión | S10 | H6 |
| Compactación o traslado de un proyecto origen vinculado | Retener las versiones referenciadas y permitir actualizar la ubicación tras verificar la identidad | S6 | H6 |
| Coinciden IDs externos de distintas fuentes | Cada fuente conserva su espacio de nombres y cada entidad su ID de biblioteca | S10 | H2 |
| Mezcla de predicciones como actividad experimental | Bloqueado por `origin_kind` obligatorio | S11 | H5 |
| Migrador modifica bytes del proyecto legacy | Bloqueado por `mode=ro&immutable=1`; verificado por SHA-256 del directorio | S12 | H7 |
| La selección incluye datos operativos como `executor.db` o `logs/` | Se excluyen del inventario transferible | S13 | H6 |

---

## 8. Tabla de progreso

| Hito | Estado | Fecha | Evidencia / Gate |
|---|---|---|---|
| H0 | hecho | 2026-12-19 | D1–D3, D6 e ID cerrados (§4); sondas `tmp_probe/probe_library_*.py`; `ms_library` importable en `MSDD_312`, 7 tests verdes |
| H1 | hecho | 2026-12-19 | `ms_library.Library`; 18 tests verdes; gate `examples/gate_h1.py` (1M filas: publicar 0,82 s, DuckDB 0,20 s, byte corrupto detectado, índice reconstruido); H1.6 aplazado |
| H2 | pendiente | — | Identidad, procedencia y prueba con ChEMBL definidos en el plan |
| H3 | pendiente | — | — |
| H4 | pendiente | — | — |
| H5 | pendiente | — | — |
| H6 | parcial | 2026-12-15 | Copia y referencia de ligandos, con preparados opcionales y resultados locales |
| H7 | pendiente | — | — |
| H8 | parcial | 2026-12-19 | H8.1: pestaña Libraries en `ms_toolbox` (rama local `feat/libraries-tab`: listar, renombrar, borrar, verificar, reconstruir índice, abrir carpeta); ajuste `home` de `ms_library` (`library.toml`) en Settings → MolSuite |
