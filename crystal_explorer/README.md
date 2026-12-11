<p align="center">
  <img src="viewer/static/viewer/crystal-explorer-mark.png" width="110" alt="Crystal Explorer logo">
</p>

<h1 align="center">Crystal Explorer: A Django Web Application for Mining Protein Crystallization Conditions from the PDB</h1>

<p align="center">
  <a href="../LICENSE"><img src="https://img.shields.io/github/license/RitAreaSciencePark/Protein_Crystallization_Data_Extraction" alt="License: MIT"></a>
  <img src="https://img.shields.io/badge/python-3.12-blue" alt="Python 3.12">
  <img src="https://img.shields.io/badge/django-6.1-darkgreen" alt="Django 6.1">
  <img src="https://img.shields.io/badge/docker-ready-2496ED" alt="Docker ready">
  <a href="https://doi.org/10.5281/zenodo.20613857"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20613857-blue" alt="DOI"></a>
  <a href="../CITATION.cff"><img src="https://img.shields.io/badge/cite-CFF-lightgrey" alt="CFF"></a>
</p>

X-ray crystallography remains one of the main ways to determine the three-dimensional structure of a protein, but it only works once the protein has been crystallized, and finding conditions that produce good crystals is still largely trial and error. Laboratories routinely screen hundreds of chemical cocktails (buffers, salts, precipitants and additives at different concentrations, pH values and temperatures) before a single usable crystal appears.

A useful shortcut already exists in the public record. The RCSB Protein Data Bank (PDB) holds hundreds of thousands of X-ray structures, and for most of them the depositors reported the conditions that produced the crystal. Proteins that are similar in sequence often crystallize under similar conditions, so the conditions used for a protein's closest relatives are a natural starting point for a new screen. In practice, though, this information is hard to use: it is scattered across individual entries and mostly written as free text (for example *"0.1 M HEPES pH 7.5, 20% PEG 3350, 0.2 M NaCl"*) rather than as structured, comparable data.

**Crystal Explorer** closes that gap, with no programming required. Paste a protein, DNA or RNA sequence into a web form and the app:

1. searches the PDB for X-ray structures of similar sequences,
2. collects the reported crystallization metadata (method, pH, temperature, free-text details),
3. parses the free text into individual reagents and concentrations, using a curated dictionary of **436 reagents and 1,693 aliases**, each classified as Buffer, Salt, Precipitant or Additive,
4. groups identical conditions and presents them as interactive plots, a linked conditions table and downloadable files, with FAIR-compliant metadata describing every output.

| Stage | Module | What it does |
|---|---|---|
| 1. Search | `pipeline/pdb_sequence_search.py` | RCSB sequence search (X-ray only) and per-hit mmCIF metadata |
| 2. Extract | `pipeline/compound_extraction.py` | Free-text `pdbx_details` → reagent + concentration pairs |
| 3. Visualize | `pipeline/plot.py` | Groups conditions; pH-vs-PEG and pH-vs-Temperature plots; PDF table |
| 4. Describe | `pipeline/metadata_generator.py` | FAIR-compliant metadata JSON for every output file |

The platform is built with Django 6.1 and runs searches in the background, so the browser is never blocked while the PDB is queried. Results open as two interactive Plotly plots next to a conditions table: click a point and the matching row is highlighted; every row links out to RCSB, UniProt, PubMed and PubChem, and a Mol\* viewer shows the 3D structure without leaving the page. Every search is kept in a per-browser history, so you can come back to it at any time.

> 📚 **Further documentation.** The following companion resources live alongside this README:
>
> - [`../README.md`](../README.md) describes the full Protein Crystallization Data Extraction project, including the standalone command-line pipeline.
> - [`Dockerfile`](Dockerfile) and [`compose.yaml`](compose.yaml) build and run the containerized application (see [Step 7](#7-run-with-docker)).
> - [`k8s/`](k8s/) contains the Kubernetes manifests for the Orfeo cluster (see [Production deployment](#production-deployment)).
> - [`Extraction_Eval/`](Extraction_Eval/) evaluates the compound extractor against manually audited PDB entries.

---

## 🎯 Production Status & Reproducibility

> 🌐 **Live Platform Deployment:** Crystal Explorer will soon be hosted and available online at: https://crystal-explorer.areasciencepark.it/

Identify your exact use case below to run or update the local application instance:

### Scenario 1: First-Time Setup (New User)

Follow all steps (1 to 6) in order, as outlined in the [Table of Contents](#table-of-contents) below. This will clone the repository, install dependencies, set up the database and get the application running. Prefer containers? Jump to [Step 7](#7-run-with-docker) instead.

### Scenario 2: Rerunning the App (Daily Use)

If you have already completed the first-time setup and just want to restart the application locally, open your terminal in the `crystal_explorer/` folder and run:

```bash
# 1. Activate your virtual environment
source .venv/bin/activate

# 2. Run the server
python3 manage.py runserver
```

Then visit http://127.0.0.1:8000/ in your browser. You are already familiar with the rest.

> 💬 Should you have feedback for improving Crystal Explorer, we genuinely want to hear from you. Jump to [Hints for Common Situations](#hints-for-common-situations) to get in touch.

### Scenario 3: Syncing Changes (Returning User Updates)

If you are returning to the project after a while and need to pull down the latest code, migrations or dependency changes, then, welcome back! Run these quick steps:

1. Move to the app directory:
   ```bash
   cd Protein_Crystallization_Data_Extraction/crystal_explorer
   ```
2. Pull the latest changes:
   ```bash
   git pull
   ```
   > ⚠️ Should you experience any issue after pulling the latest changes, please check out our [Hints for Common Situations](#hints-for-common-situations) section before going further.
3. Activate your virtual environment:
   ```bash
   source .venv/bin/activate
   ```
4. Install any new dependencies:
   ```bash
   pip install -r requirements.txt
   ```
5. Sync the database:
   ```bash
   python3 manage.py migrate
   ```
6. Run the server:
   ```bash
   python3 manage.py runserver
   ```

Then visit http://127.0.0.1:8000/ in your browser.

- **To stop the server:** press `Ctrl+C`.

---

## Table of Contents

- [1. Prerequisites](#1-prerequisites)
- [2. Clone the Repository](#2-clone-the-repository)
- [3. Installation](#3-installation)
- [4. Database Initialization](#4-database-initialization)
- [5. Run the Server](#5-run-the-server)
- [6. Usage](#6-usage)
- [7. Run with Docker](#7-run-with-docker)
- [Production deployment](#production-deployment)
- [Architecture](#architecture)
  - [Pipeline](#pipeline)
  - [Project layout](#project-layout)
  - [Background searches](#background-searches)
- [Features](#features)
- [Hints for Common Situations](#hints-for-common-situations)
- [References](#references)
- [Acknowledgments](#-acknowledgments)

---

## 1. Prerequisites

![Ubuntu](https://img.shields.io/badge/Ubuntu-24.04-E95420?logo=ubuntu&logoColor=white)
![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)
![Django](https://img.shields.io/badge/Django-6.1-092E20?logo=django&logoColor=white)
![Git](https://img.shields.io/badge/Git-2.43-F05032?logo=git&logoColor=white)
![Docker](https://img.shields.io/badge/Docker-optional-2496ED?logo=docker&logoColor=white)

Our development environment runs smoothly on:

- **Ubuntu 24.04 LTS** (*Required:* or any modern Linux system)
- **Python 3.12** (*Required:* check with `python3 --version`)
- **Git 2.43** (*Required:* check with `git --version`)
- **Docker + Docker Compose v2** (*Optional:* only for [Step 7](#7-run-with-docker))
- **An internet connection** (*Required:* every search queries `search.rcsb.org`, `data.rcsb.org` and `files.rcsb.org`)

> **Note:** If you are missing Git, or `venv` support for Python, you can install them on Ubuntu with:
> ```bash
> sudo apt update && sudo apt install -y git python3-venv
> ```

No separate database server is needed: Crystal Explorer stores its data in a single SQLite file.

**Expected file tree.** After your first search, the app's data will be organized as follows. Everything is created automatically; you do not need to create anything by hand.

```text
crystal_explorer/
├── db.sqlite3                        # Search history (SQLite)
├── pipeline/
│   └── .pdb_cache/                   # Cached mmCIF files (pruned to the newest 1,000)
└── pipeline_outputs/
    └── <run>/                        # One folder per search, e.g. 1DOR_20261119-111958
        ├── <run>.fasta                       # Input sequence
        ├── Output.csv                        # Raw PDB hits and metadata
        ├── Output_compounds.csv              # Extracted reagents and concentrations
        ├── Grouped_conditions.csv            # One row per unique condition
        ├── <run>_Cryst_cocktail_Table.pdf    # Colored summary table
        ├── <run>_PEG.png · <run>_TEMP.png    # Static pH-vs-PEG and pH-vs-Temperature plots
        └── <run>_metadata.json               # FAIR-compliant metadata
```

---

## 2. Clone the Repository

```bash
git clone https://github.com/RitAreaSciencePark/Protein_Crystallization_Data_Extraction
cd Protein_Crystallization_Data_Extraction/crystal_explorer
```

---

## 3. Installation

![pip](https://img.shields.io/badge/pip-requirements.txt-3775A9?logo=pypi&logoColor=white)
![venv](https://img.shields.io/badge/venv-.venv-lightgrey)

1. Create and activate a virtual environment:
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   ```
2. Install Python dependencies:
   ```bash
   pip install -r requirements.txt
   ```

> **Note:** For local use no configuration is needed. All settings have safe local defaults and can be overridden with `CE_*` environment variables (`CE_SECRET_KEY`, `CE_ALLOWED_HOSTS`, `CE_DEBUG`, `CE_HISTORY_MAX_RUNS`, …). These matter only when you deploy the app; see [Step 7](#7-run-with-docker).

---

## 4. Database Initialization

![SQLite](https://img.shields.io/badge/SQLite-3-003B57?logo=sqlite&logoColor=white)

All Django migrations are already included in the repository. Just run:

```bash
python3 manage.py migrate
```

This creates `db.sqlite3` with an empty search history. There is no dataset to download: all data is fetched live from the PDB when you search.

Optionally, create an admin account to reach the admin panel at `/admin/`:

```bash
python3 manage.py createsuperuser
```

---

## 5. Run the Server

![localhost](https://img.shields.io/badge/localhost-8000-green)

```bash
python3 manage.py runserver
```

---

## 6. Usage

Open your browser and go to:

```text
http://127.0.0.1:8000/
```

1. Click **Launch Explorer →**.
2. Enter a **protein name** (used to name the output folder) and paste a **sequence**, raw or as a full FASTA record.
3. Choose the **sequence type** (Protein / DNA / RNA) and, if you like, adjust the **minimum identity**, **maximum E-value** and **maximum number of PDB entries** (default 25, up to 200).
4. Click **Run search**. The results page follows the progress and updates by itself when the search completes.

> **Note:** Congratulations, you made it! 🎉
>
> - **To stop the server,** press `Ctrl+C`.

If you find a bug or have feedback, please [open an issue](https://github.com/RitAreaSciencePark/Protein_Crystallization_Data_Extraction/issues) on our GitHub page.

> Thank you for trying out Crystal Explorer, your feedback is greatly appreciated!
>
> Should you run into a problem at any point, check out our [Hints for Common Situations](#hints-for-common-situations) section; it is the right place to start.

---

## 7. Run with Docker

![Docker](https://img.shields.io/badge/Docker-Compose-2496ED?logo=docker&logoColor=white)
![GHCR](https://img.shields.io/badge/image-ghcr.io-181717?logo=github)

The application also ships as a container image. It runs with Gunicorn as a non-root user, and keeps all runtime data (SQLite database, search outputs and PDB cache) in a persistent volume mounted at `/data`.

1. Create a `.env` file next to `compose.yaml` (it is ignored by Git; never commit it):
   ```bash
   echo "CE_SECRET_KEY=$(python3 -c 'import secrets; print(secrets.token_urlsafe(50))')" > .env
   echo "CE_ALLOWED_HOSTS=localhost,127.0.0.1" >> .env
   ```
2. Build and start the container:
   ```bash
   docker compose up -d --build
   ```
3. Visit http://localhost:8000/.

| Task | Command |
|---|---|
| Follow the logs | `docker compose logs -f` |
| Stop (data is kept in the `ce-data` volume) | `docker compose down` |
| Restart | `docker compose restart` |

> **Note:** On Ubuntu's `docker.io` package, Compose is a separate install: `sudo apt install docker-compose-v2`.

A prebuilt image is published automatically on every push to `main` that changes `crystal_explorer/`:

```bash
docker pull ghcr.io/ritareasciencepark/crystal-explorer:latest
```

---

## Production deployment

![Kubernetes](https://img.shields.io/badge/Kubernetes-Orfeo-326CE5?logo=kubernetes&logoColor=white)

The production instance runs on the Orfeo Kubernetes cluster at Area Science Park. The manifests are in [`k8s/`](k8s/):

| File | Creates |
|---|---|
| `pvc.yaml` | 10 GiB ReadWriteOnce volume for `/data` |
| `deployment.yaml` | The app: one replica, `Recreate` strategy, TCP health probes |
| `service.yaml` | In-cluster address (port 80 → 8000) |
| `ingress.yaml` | Public hostname with an automatic TLS certificate |

The secret key is created directly on the cluster and is never stored in Git:

```bash
kubectl -n crystal-explorer create secret generic crystal-explorer-secret \
  --from-literal=CE_SECRET_KEY="$(python3 -c 'import secrets; print(secrets.token_urlsafe(50))')"
kubectl apply -f k8s/
```

To roll out a newly published image:

```bash
kubectl -n crystal-explorer rollout restart deploy/crystal-explorer
```

> ⚠️ **Keep exactly one replica.** Searches run as threads inside the web process and the database is SQLite on a ReadWriteOnce volume, so two pods must never run at the same time.

---

## Architecture

### Pipeline

```mermaid
flowchart TD
    A["Sequence input\n(protein / DNA / RNA)"] --> B["pipeline/pdb_sequence_search.py\nRCSB sequence search (X-ray only)\n+ per-hit mmCIF metadata extraction"]
    B --> C["filter_experimental_conditions()\nkeep only entries with real\npH / temp / method / pdbx_details"]
    C --> D["pipeline/compound_extraction.py\nparse pdbx_details into\nreagent + concentration pairs"]
    D --> E["pipeline/plot.py\ngroup by shared condition,\nbuild pH-vs-PEG / pH-vs-Temp plots\n+ colored PDF table"]
    E --> F["pipeline/metadata_generator.py\nFAIR-compliant metadata JSON\nfor every output file"]
    F --> G["viewer/data.py\nGrouped_conditions.csv →\nPlotly figures + table rows"]
    G --> H["explorer.html\ninteractive plot + table,\nclick-to-highlight, downloads"]
```

### Project layout

```mermaid
flowchart TB
    subgraph CE["crystal_explorer/"]
        direction LR
        manage["manage.py"]
        reqs["requirements.txt"]
        dbfile["db.sqlite3"]
        docker["Dockerfile · compose.yaml"]
        k8s["k8s/ — Kubernetes manifests"]
    end

    subgraph CFG["config/  —  Django settings"]
        direction LR
        settings["settings.py"]
        urlsconf["urls.py"]
        wsgi["asgi.py · wsgi.py"]
    end

    subgraph PIPE["pipeline/  —  4-stage pipeline package"]
        direction TB
        s1["1 · pdb_sequence_search.py — RCSB search + mmCIF metadata"]
        s2["2 · compound_extraction.py — reagent/compound parsing"]
        s3["3 · plot.py — grouping, plots, PDF table"]
        s4["4 · metadata_generator.py — FAIR metadata JSON"]
        cache[".pdb_cache/ — cached mmCIF files"]
    end

    subgraph VIEW["viewer/  —  Django app (the web UI)"]
        direction TB
        models["models.py — SearchRun"]
        forms["forms.py — SequenceSearchForm"]
        views["views.py — index / results / history / download"]
        data["data.py — CSV to Plotly + table rows"]
        mgmt["management/commands/ — mark_interrupted_runs"]
        migr["migrations/"]
        static["static/viewer/ — logo, background"]
        subgraph TPL["templates/viewer/"]
            direction LR
            base["base.html"]
            home["home.html"]
            expl["explorer.html"]
            hist["history.html"]
            org["Organization.html"]
        end
    end

    subgraph OUT["pipeline_outputs/  —  created at runtime"]
        direction TB
        run["&lt;protein&gt;_&lt;timestamp&gt;/"]
        files["fasta · Output.csv · Output_compounds.csv<br/>Grouped_conditions.csv · PDF · PNG · metadata.json"]
        run --- files
    end
```

### Background searches

The search view hands stages 1–4 of the pipeline to a background Python thread and redirects to the results page immediately, so the browser tab is not blocked while the RCSB search, the per-hit mmCIF downloads and the plotting run. The results page shows a "Search running…" panel with a progress bar that refreshes every few seconds until the run completes, or shows the error message if it failed.

This uses `threading` rather than a task queue (Celery, Django-Q, …), which keeps deployment to a single process: one Gunicorn worker with eight threads in production. Two consequences follow:

- **Exactly one process must serve the app.** A thread is invisible to other processes, so the app must not be scaled to several workers or replicas. Moving to a real task queue would be the next step if that ever becomes necessary.
- **A restart interrupts running searches.** At startup, the container runs `python manage.py mark_interrupted_runs`, which marks any search left "running" as failed with the message *"Interrupted by a server restart. Please run the search again."*. Submitting the same search again starts a new run.

---

## Features

### Home
- Landing page introducing the tool, with no forms or backend interaction.
- "Mission" panel: 3-step explainer (Search & parse → Visualize & export → Revisit anytime).
- "Launch Explorer →" button linking to the search page.
- "How it works" panel: 3-card overview (Search / Extract / Visualize).

### Explorer

**Search form**
- Protein name (required text field, used to name the output folder/files).
- Sequence field accepting raw text or a full FASTA record (header lines and blank lines stripped automatically).
- Sequence type selector: Protein / DNA / RNA.
- Minimum identity (0–1) and max E-value thresholds.
- Max PDB entries to fetch (default 25, capped at 200).
- Optional "Lab / institution" field (self-reported, shown in the run's FAIR metadata).
- Inline field validation errors; the submit button disables and shows a "Running…" note while the pipeline executes.
- Smart re-run handling: an identical search redirects straight to its existing results (or to the search still in progress) with no re-run; the same protein/sequence with different thresholds reuses and overwrites that same run instead of piling up duplicates in History; a search that failed or was interrupted is run again.
- Friendly error messages on failure (e.g. a plain-language "bad sequence format" message instead of a raw HTTP error).

**Results**
- Two interactive Plotly plots: pH vs. PEG concentration, and pH vs. Temperature, colored by sequence identity, shaped by crystallization method, with a shared legend.
- Click a point on either plot to scroll to and highlight its row in the table below.
- Conditions table with one row per unique crystallization condition:
  - PDB ID(s) linking out to RCSB, UniProt accession(s) linking out to UniProt (the accession matching your query sequence is bolded; a complex's differing accessions per merged PDB ID are color-coded to show which belongs to which).
  - PubMed ID linking to the publication.
  - Each extracted compound linking to its PubChem page, with concentration shown alongside.
  - "3D View" button(s) that load the structure into an in-page Mol\* viewer without leaving the page (still openable in a new tab via middle-click).
- "No hits found" message (with a suggestion to loosen thresholds) shown when a search matches nothing, instead of an empty table.
- Static export downloads (only shown if generated): input FASTA, compounds CSV, PDF summary table, PEG/temperature plots (PNG), and a FAIR-compliant metadata JSON.

### History
- Paginated list (25 per page) of past searches from your browser, newest first; the newest 1,000 searches are kept.
- Per run: protein name + sequence preview, sequence type, search parameters (identity/E-value/max hits), status pill (Completed/Failed/Running; failed runs show their error message), matched-condition count, submission time, and runtime.
- "View results" link for completed runs.
- Delete button (with a confirmation prompt) that removes both the history entry and its output files from disk.
- Empty state with a link back to Explorer when no searches exist yet.

### Organization
- About page for Area Science Park, the institution behind the project.

---

## Hints for Common Situations

> These tips assume you have already cloned the repository and gone through the first-time setup at least once.

### A search stays "running" forever

This happens when the server was stopped or restarted while the search was running: the search thread died with it. The Docker image fixes this automatically at startup. When running locally with `runserver`, run this once before starting the server:

```bash
python3 manage.py mark_interrupted_runs
```

The search is then shown as failed, and submitting it again starts a new run.

### A search fails right away

Every search contacts `search.rcsb.org`, `data.rcsb.org` and `files.rcsb.org`. Check your internet connection (and your proxy or firewall, if any), then submit the search again. A search with very strict thresholds may also simply find nothing; try lowering the minimum identity or raising the E-value.

### Port 8000 is already in use

Another server (often an old Docker container) is using the port. Either stop it, or run on a different port:

```bash
docker ps                               # is a container using 8000?
python3 manage.py runserver 8001        # or use another port
```

### Starting with an empty history (clean reset)

To delete every saved search and start from scratch, stop the server and run:

```bash
rm -f db.sqlite3
rm -rf pipeline_outputs/
python3 manage.py migrate
```

With Docker, remove the data volume instead (⚠ this deletes all searches): `docker compose down -v`.

### Recovering from a broken local clone

If `git pull` throws merge conflicts or your local copy is out of sync, the cleanest fix is to start from scratch:

```bash
# 1. Remove the local clone (⚠ this deletes everything in the folder, including your search history)
cd ../..
rm -rf Protein_Crystallization_Data_Extraction

# 2. Clone again
git clone https://github.com/RitAreaSciencePark/Protein_Crystallization_Data_Extraction
cd Protein_Crystallization_Data_Extraction/crystal_explorer
```

Then follow the first-time setup from [Step 3](#3-installation) onwards.

### Found a wrongly parsed reagent?

The compound extractor relies on a curated dictionary, and free-text crystallization notes vary a lot. If you spot a reagent that is missing, misclassified or given the wrong concentration, please [open an issue](https://github.com/RitAreaSciencePark/Protein_Crystallization_Data_Extraction/issues) and include:

- the **PDB ID** of the entry,
- the original **`pdbx_details`** text,
- what you expected the extractor to return.

Every correction makes the dictionary better for everyone.

---

## References

### How to Cite This Work

If you use Crystal Explorer in your work, please cite the software:

> Nana Njantang, R., Dalle Vedove, A., & Piomponi, V. (2026). *Protein Crystallization Data Extraction Tool* [Software]. Zenodo. https://doi.org/10.5281/zenodo.20613857

This concept DOI always resolves to the latest release; version 1.0.1 has its own DOI, [10.5281/zenodo.20613858](https://doi.org/10.5281/zenodo.20613858). Citation metadata is also available in [`CITATION.cff`](../CITATION.cff).

### Underlying Resources and Methods

Crystal Explorer builds on the following works; please cite them where relevant.

- **Crystallization cocktail database:** Lynch, M. L., Dudek, M. F., & Bowman, S. E. J. (2020). A searchable database of crystallization cocktails in the PDB: analyzing the chemical condition space. *Patterns*, 1(4), 100024. https://doi.org/10.1016/j.patter.2020.100024
- **Protein Data Bank:** Burley, S. K., et al. (2023). RCSB Protein Data Bank (RCSB.org): delivery of experimentally-determined PDB structures alongside one million computed structure models of proteins from artificial intelligence/machine learning. *Nucleic Acids Research*, 51(D1), D488–D508. https://doi.org/10.1093/nar/gkac1077
- **3D viewer:** Sehnal, D., et al. (2021). Mol\* Viewer: modern web app for 3D visualization and analysis of large biomolecular structures. *Nucleic Acids Research*, 49(W1), W431–W437. https://doi.org/10.1093/nar/gkab314

---

## 📜 Acknowledgments

This work was carried out at Area Science Park, Trieste, Italy.

<!-- TODO: add the funding programme(s) and grant codes, as in the DPCexplorer README. -->

This project is released under the [MIT licence](../LICENSE).
