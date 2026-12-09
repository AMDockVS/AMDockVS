<p align="center">
  <img src="src/amdockvs/ui/resources/icons/logo.svg" width="80" alt="AMDockVS logo">
</p>
<h1 align="center">AMDockVS</h1>

<p align="center"><strong>From molecules to docking results, in one workspace.</strong></p>

<p align="center">
  <a href="https://amdockvs.github.io/AMDockVS/latest/">Documentation</a> ·
  <a href="https://amdockvs.github.io/AMDockVS/latest/overview/#tutorial">First docking tutorial</a> ·
  <a href="https://amdockvs.github.io/AMDockVS/latest/runtime_api/">Python API</a> ·
  <a href="https://github.com/AMDockVS/AMDockVS/issues">Report an issue</a>
</p>

<p align="justify">
AMDockVS is a desktop application and Python API for molecular docking and virtual
screening. Prepare structures, explore compound libraries, run docking, and inspect
poses and interactions. Following the original
<a href="https://doi.org/10.1186/s13062-020-00267-2">AMDock</a> approach, each project
keeps your molecules, settings, jobs, and results in one place.
</p>

## Cite us

<a href="https://www.scimagojr.com/journalsearch.php?q=5800173376&amp;tip=sid&amp;clean=0" title="SCImago Journal &amp; Country Rank"><img border="0" align="right" src="https://www.scimagojr.com/journal_img.php?id=5800173376" alt="SCImago Journal &amp; Country Rank" /></a>

If you use AMDock or AMDockVS in your research, please cite the original paper:

Valdés-Tresanco, M.S., Valdés-Tresanco, M.E., Valiente, P.A. and Moreno E.
**AMDock: a versatile graphical tool for assisting molecular docking with Autodock
Vina and Autodock4**. _Biology Direct_, 2020 15, 12.
[https://doi.org/10.1186/s13062-020-00267-2](https://doi.org/10.1186/s13062-020-00267-2)

[![Citation Badge](https://img.shields.io/endpoint?color=22CDA8&url=https%3A%2F%2Fapi.juleskreuer.eu%2Fcitation-badge.php%3Fdoi%3D10.1186%2Fs13062-020-00267-2%26shield)](https://juleskreuer.eu/projects/citation-badge)

<br clear="right">

## What you can do

Use the desktop interface for interactive work or the
[Python API](https://amdockvs.github.io/AMDockVS/latest/runtime_api/) to:

- **Prepare your molecules.** Import receptors and ligands, generate 3D structures,
  and prepare docking inputs.
- **Shape your screening library.** Filter compounds by molecular properties,
  cluster similar molecules, and select representatives.
- **Find where to dock.** Predict candidate pockets with P2Rank or define a search
  box around a reference ligand.
- **Run docking.** Use AutoDock Vina, QuickVina 2, gnina, AutoDock-GPU, or Uni-Dock
  through Docking Studio, with background job monitoring.
- **Inspect your results.** Browse scores and poses, view complexes in PyMOL, and
  explore protein-ligand contacts in 2D.
- **Work with activity data.** Train and evaluate QSAR models, then predict
  activities for other compounds.

![Docking Studio with ranked poses and a selected protein-ligand complex in PyMOL](docs/images/AMDockVS_docking_studio_results.png)

## Get started

With [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html#linux-and-macos)
installed:

```bash
curl -LO https://raw.githubusercontent.com/AMDockVS/AMDockVS/main/environment.yml
micromamba create -n amdockvs -f environment.yml
micromamba activate amdockvs
amdockvs
```

Using conda? Replace the create and activate commands with
`conda env create -f environment.yml` and `conda activate amdockvs`.

On the welcome screen, choose **Your first docking** to work through the included
Vps34-SAR405 example, from importing molecules to submitting a docking run.
[Watch the walkthrough](https://www.youtube.com/watch?v=HjT4PxUy0yg).

<details>
<summary>Optional features and installation details</summary>

Install all optional Python dependencies, or select the features you need:

```bash
pip install "AMDockVS[all]"
# Individual extras: bblean, pockets, qsar
```

- `bblean`: BitBIRCH clustering through its command-line tool.
- `pockets`: the Java runtime used by P2Rank.
- `qsar`: scikit-learn for model training and prediction.

Additional programs can be installed from **Settings → External tools**.
Availability depends on the operating system and hardware; some docking engines
require a compatible GPU. See the
[Docking Studio guide](https://amdockvs.github.io/AMDockVS/latest/docking_studio/) for
program requirements.

The environment combines conda-forge and pip packages. To change its conda
dependencies, edit `environment.yml` and recreate the environment instead of
installing conda packages into it afterwards.

For an existing Python environment, `pip install AMDockVS` is also available.
AMDockVS requires Python 3.12 or newer; Vina can be installed through the
application's Programs step.

</details>

## A closer look

### Run docking and inspect poses

[Docking Studio guide](https://amdockvs.github.io/AMDockVS/latest/docking_studio/)

Choose a docking engine, prepare ligands and receptors, define the search box,
and launch a run in Docking Studio. Browse ranked poses alongside their 3D
structures and 2D interaction diagrams.

![Docking results with ranked poses, a PyMOL view, and a protein–ligand interaction diagram](docs/images/AMDockVS_2D_interactions.png)

### Explore chemical diversity

[Diversity guide](https://amdockvs.github.io/AMDockVS/latest/diversity/)

Group similar compounds, inspect their distribution, and choose representatives
for your next screening run.

![Diversity clustering with representative compounds and a chemical-space plot](docs/images/AMDockVS_diversity_cluster.png)

### Connect structures with activity

[QSAR guide](https://amdockvs.github.io/AMDockVS/latest/qsar/)

Build QSAR models from measured activities and inspect model performance,
predictions, and applicability to new compounds.

![QSAR model analysis with training and test metrics and an observed-versus-predicted plot](docs/images/AMDockVS_QSAR_workflow_Analysis1.png)

## Molecular artwork

We thank **Dr. Francisco J. “Paco” Enguita** for sharing his molecular artwork
with AMDockVS. A molecular biologist and artist, he leads the Laboratory of
Genetics at the Lisbon School of Medicine, University of Lisbon. His
illustrations draw on experimentally determined structures to show how proteins
and small molecules interact.

<p align="center">
  <img src="src/amdockvs/ui/resources/images/1.webp" width="240" height="240" alt="A ball-and-stick model of PPSC-002 surrounded by ribbons of the BAF60A protein">
  <br>
  <em>BAF60A bound to PPSC-002. Illustration by Paco Enguita.</em>
</p>

**Works shared with AMDockVS**

- [BAF60A (SMARCD1) bound to PPSC-002 (9PSR)](https://www.instagram.com/p/Db0sdrLiMBC/?img_index=1)
- [Galectin-3 bound to a small-molecule inhibitor (8RRC)](https://www.instagram.com/paco.enguita/p/DFZfS0PIHsW/)
- [SARS-CoV-2 main protease bound to bofutrelvir (8Y4E)](https://www.instagram.com/paco.enguita/p/DEkUnM-o5uX/)
- [Flavin-dependent thymidylate synthase with FAD (8REN)](https://www.instagram.com/paco.enguita/p/DEUmoW5oPcD/)
- [Designed apixaban-binding protein (8VFQ)](https://www.instagram.com/paco.enguita/p/DEHMPIvICMy/)
- [Human PD-L1 bound to a small-molecule inhibitor (9ERY)](https://www.instagram.com/paco.enguita/p/C-AvD_GIYSA/?img_index=1)
- [Mouse antibody bound to cocaine (1Q72)](https://www.instagram.com/paco.enguita/p/C7HIdlWoZjV/?img_index=3)

Explore more of his work on [Instagram (@paco.enguita)](https://www.instagram.com/paco.enguita/) and [Behance](https://www.behance.net/fenguita).

## License

The AMDockVS software is released under the [MIT License](https://github.com/AMDockVS/AMDockVS/blob/main/LICENSE).
The splash-screen illustrations are covered by [separate artwork terms](src/amdockvs/ui/resources/images/LICENSE.txt).
