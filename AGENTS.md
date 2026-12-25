## Dev environment tips
- Use `MSDD_312` conda environment to run any command with python.
- Answers to questions related to functionalities should be checked against the code before responding.
- AMDock (or AMDockVS, it's the same thing) uses Molsuite (orchestrator at ../molsuite_flow, Qt UI widgets at ../molsuite_components) as its task orchestrator, executors, and data flow manager. Anything related to this must use the Molsuite APIs.
- AMDock is chemical-based and uses multiple dependencies to resolve tasks.

## Project storage
- Always use Strata for AMDockVS project storage, including intermediate job data and cached results.
- Keep the project database limited to the catalog, references, and lightweight metadata.
- Store large or high-volume data in Strata Arrow IPC containers using the Molsuite APIs.
