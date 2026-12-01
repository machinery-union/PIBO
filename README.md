# PIBO: Panel-In, Breadth-Out

PIBO predicts whether a dengue (DENV) antibody neutralizes a target strain from a small panel of IC₅₀ measurements and the target strain's E-protein GenBank accession. It does not require antibody sequences or structures.

This repository contains the frozen model, inference code, a 282-strain demonstration cache, and utilities for retrieving public E-protein records and generating six-epitope-bin ESM-2 embeddings.

## Included files

```text
.
├── README.md
├── LICENSE
├── requirements.txt
├── SHA256SUMS.txt
├── pibo_inference.py
├── predict_anchor_panel.py
├── fetch_ncbi_eprotein.py
├── generate_epitope_bin_embeddings.py
└── data/
    ├── final_model_rf49.joblib
    ├── final_model_config_49d.json
    ├── center_mu.npz
    └── eprotein/
        ├── bin_pooled.npz
        └── e_coords_all.csv
```

The demonstration cache covers 282 strains (DENV1 71, DENV2 78, DENV3 69, DENV4 64). Inference is limited to accessions in this cache unless a compatible embedding is generated separately.

## Installation

Python 3.12 is recommended.

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

## Run inference

### Fixed four-anchor panel

Provide four IC₅₀ values in DENV1–DENV4 order and one or more cached target accessions:

```bash
python3 predict_anchor_panel.py \
    --ic50-ug-ml 0.01 0.1 1.0 10.0 \
    --target ACF49259.1 AAC59275.1 \
    --out anchor_panel_predictions.csv
```

The fixed anchors are:

```text
DENV1  ACF49259.1
DENV2  AAC59275.1
DENV3  ALS05358.1
DENV4  AAX48017.1
```

Use `--all-cached` to score every cached strain. The output includes the predicted neutralization probability and the label at a threshold of 0.5.

### General panel and target CSVs

```bash
python3 pibo_inference.py \
    --model data/final_model_rf49.joblib \
    --config data/final_model_config_49d.json \
    --bin-pooled data/eprotein/bin_pooled.npz \
    --center-mu data/center_mu.npz \
    --coords data/eprotein/e_coords_all.csv \
    --panel panel.csv \
    --target target.csv \
    --out predictions.csv
```

Input columns:

```text
panel.csv:   antibody_id, eprotein_id, log10_ic50_ug_ml
target.csv:  antibody_id, eprotein_id
```

Strains absent from the cache are skipped. The model uses 49 features: 23 panel IC₅₀ summary statistics, 18 epitope-bin cosine similarities, 4 nearest-neighbour terms, and 4 target-serotype indicators. Their names and order are listed in `data/final_model_config_49d.json`.

## Retrieve E-protein source records

`fetch_ncbi_eprotein.py` reads the accession manifest supplied as Supplementary Data 1, downloads available NCBI records, and extracts explicitly annotated E proteins.

```bash
python3 fetch_ncbi_eprotein.py \
    --manifest /path/to/SD_E_full_8487_accession_manifest.csv \
    --output-dir rebuild/eprotein
```

Outputs:

- `e_proteins.fasta`: retrieved and extracted E proteins;
- `retrieval_report.csv`: record-level status and extraction details;
- `retrieval_summary.json`: aggregate counts;
- `source_cache.jsonl`: cached responses for resumable retrieval.

Literature-derived variants and suppressed records are reported as expected skips rather than replaced with parent records. Other failures are listed in the retrieval report.

Rerun the same command to resume. Use `--offline` to assemble cached responses without network access or `--max-records N` for a small run. Optional NCBI credentials can be supplied through the `NCBI_EMAIL` and `NCBI_API_KEY` environment variables.

## Generate six-bin ESM-2 embeddings

The script computes ESM-2 650M layer-33 residue representations, aligns each sequence to the best-scoring of the four anchor references using BLOSUM62 (gap open -10, gap extension -0.5), and mean-pools residues into six bins: `EDI`, `EDII`, `FL`, `EDE`, `EDIII`, and `EDIII_LR`.

```bash
python3 generate_epitope_bin_embeddings.py \
    --fasta rebuild/eprotein/e_proteins.fasta \
    --reference-fasta rebuild/eprotein/e_proteins.fasta \
    --model-path /path/to/esm2_t33_650M_UR50D.pt \
    --output-dir rebuild/esm2_bins \
    --device auto \
    --batch-size 2
```

The reference FASTA must contain the four anchor accessions listed above. Embedding generation additionally requires compatible `torch` and `fair-esm` installations and the local `esm2_t33_650M_UR50D.pt` weights, which are not bundled. See the [ESM repository](https://github.com/facebookresearch/esm) for the model implementation and weights.

Outputs:

- `bin_pooled.npz`: raw `(6,1280)` float32 array per successful strain;
- `q2ref_cache.npz`: query-to-reference coordinate mappings;
- `e_coords_all.csv`: strain-to-serotype lookup;
- `generation_report.csv` and `summary.json`: run reports;
- `checkpoints/`: per-strain checkpoints.

Rerun the same command to resume from checkpoints. Use `--assemble-only` to rebuild the final files from checkpoints without loading ESM-2. The script does not regenerate the separately supplied frozen `center_mu.npz` used during inference.

## Data availability

The manuscript's Supplementary Data provide:

1. `SD_E_full_8487_accession_manifest.csv`: accession-level sources for the 8,487 E-protein entries;
2. `PIBO_train_859.csv`: curated training measurements;
3. `PIBO_blind1_82.csv`: Blind-1 measurements;
4. `PIBO_blind2_40.csv`: censored Blind-2 IC₅₀ classes and derived binary labels, without continuous IC₅₀ measurements.

No new protein sequences were generated in the study. The original NCBI records remain the primary sequence sources. The complete 8,487-strain embedding cache and other derived feature and prediction files are available from the corresponding author on reasonable request.

## Integrity and licence

From the repository root:

```bash
sha256sum -c SHA256SUMS.txt
```

The code and documentation are distributed under the MIT License. Third-party models, dependencies, and source databases remain subject to their own terms.
