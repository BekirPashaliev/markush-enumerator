# Markush Enumerator — KhimRar Task (2024)

**Goal:** enumerate synthesizable molecules from **Markush cores** described in an SDF with a free-text *Radicals* field, using curated libraries of groups and SMILES.

**What this code does (high level):**
- Parses SDF records, maps R-groups to atom indices, reads `Radicals` text and converts it into a structured dictionary.
- Expands radicals via curated libraries (Excel sheets **Mark/Name/SMILES**) and generates **isotopically tagged** fragments to control attachment points.
- Creates bonds to the core, removes tags, and computes **SA score** (Ertl), Lipinski descriptors (MW, LogP, HBA, HBD).
- Writes per‑core results to `molecule_*.csv.gz` and a small `combinations_info.csv`; logs to `output.txt`.
- Uses **multiprocessing** and sampling to cap the combinatorial explosion.

> This repo contains the **runner script** `Testing_Task_finish.py` you shared. No client data is bundled.

---

## Quick start

### 0) Environment (recommended: conda)
```bash
conda create -n markush python=3.10 -y
conda activate markush
conda install -c conda-forge rdkit -y   # includes SA_Score contrib
pip install -r requirements.txt
```

### 1) Prepare inputs in the project root
```
library.xlsx          # Excel with sheets: Mark, Name, SMILES
Libraries_8517.sdf    # SDF with fields: Structure/Library_ID/Radicals (per task spec)
Number_SDF.txt        # (optional) one-based indices of SDF records to process, one per line
```

**library.xlsx (schema):**
- `Mark`  — columns: `Key`, `...` values (group membership, e.g., Aryl, Alkyl, etc.)
- `Name`  — columns: `Key`, `...` values (composite groups/components)
- `SMILES`— columns: `Key`, `...` values (primitive fragments with SMILES)

> Your `Testing_Task_finish.py` loads those sheets and builds three dicts: `group_dict`, `radical_components`, `radical_db`.

### 2) Run
```bash
python Testing_Task_finish.py
```
Outputs will appear as:
```
molecule_{i}.csv.gz      # enumerated molecules with SA & Lipinski
combinations_info.csv    # per-core combination counts (human-readable)
output.txt               # rolling log
```

---

## Tuning (important knobs)
Inside `Testing_Task_finish.py` you can change:
- **Sampling cap:** `combination_limit = 500`  → increase for full enumeration (disk/time heavy).
- **Multiprocessing:** defaults to all CPUs (`multiprocessing.Pool()`).
- **Merging:** `merge_files()` can stitch `molecule_*.csv.gz` into large shards (100 GB target size).

## Notes
- The code relies on `RDConfig.RDContribDir/SA_Score`, so **use conda RDKit** or vendor `sascorer.py` locally.
- Inputs are not provided here for IP reasons; use your cleaned `library.xlsx` and SDF locally or on a private server.
- All outputs are CSV.GZ; they contain: `SMILES, SA_Score, MW, LogP, HBA, HBD, Library_ID`.

## License
MIT — see `LICENSE`.
