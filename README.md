# DeepRBP
## Inferring RBP–gene regulatory links from bulk RNA-seq via deep learning and model attributions

**DeepRBP** is a deep learning–based framework designed to prioritize regulatory relationships between RNA-binding proteins (RBPs) and genes/transcripts from RNA-seq data.  
It combines:
- a **prediction module** that estimates transcript-specific relative factors from RBP expression and combines them with gene TPM to reconstruct transcript abundances and relative isoform usage, and
- an **explainability module** that uses DeepLIFT attributions to prioritize candidate RBP–transcript and RBP–gene associations.

Attribution scores support candidate prioritization, not causal proof of regulation.

---

## Table of Contents
- [Overview](#overview)
- [Installation](#installation)
- [Quick start: use the pretrained DeepRBP model](#quick-start-use-the-pretrained-deeprbp-model)
  - [1. Download the pretrained model bundle](#1-download-the-pretrained-model-bundle)
  - [2. Recommended local layout](#2-recommended-local-layout)
  - [3. Do I need data preparation or training?](#3-do-i-need-data-preparation-or-training)
- [Run the pretrained DeepRBP predictor on your data](#run-the-pretrained-deeprbp-predictor-on-your-data)
  - [Required input files](#required-input-files)
  - [Feature compatibility](#feature-compatibility)
  - [Step 1. Run the pretrained predictor](#step-1-run-the-pretrained-predictor)
  - [Step 2. Run the explainer](#step-2-run-the-explainer)
  - [Expected outputs](#expected-outputs)
- [Data preparation](#data-preparation)
  - [When this section is needed](#when-this-section-is-needed)
  - [Using DeepRBP with your own RNA-seq data](#using-deeprbp-with-your-own-rna-seq-data)
  - [Standard pipeline: kallisto → DeepRBP inputs](#standard-pipeline-kallisto--deeprbp-inputs)
- [Training a model from scratch (advanced)](#training-a-model-from-scratch-advanced)
- [Additional module-specific documentation](#additional-module-specific-documentation)
- [Citation](#citation)

---

## Overview
Alternative splicing is a key regulatory mechanism in many biological processes and diseases, particularly cancer. RNA-binding proteins (RBPs) play a central role in this regulation, but experimentally identifying RBP–target interactions (e.g. via CLIP-based assays) is costly and limited in scope.

**DeepRBP** provides a computational alternative to prioritize putative RBP–gene and RBP–transcript regulatory relationships from bulk RNA-seq data.

This repository provides:
- the full DeepRBP pipeline,
- scripts to preprocess RNA-seq data,
- a pretrained model,
- and tools to compute explainability scores.

For most users, the recommended workflow is:

1. **Download the pretrained model**
2. **Prepare RBP expression (log2(TPM+1)) and gene expression (TPM) matrices**
3. **Run label-free inference** to obtain transcript abundance and isoform-usage predictions
4. **Prepare and run the DeepLIFT explainer**, if your goal is to prioritize candidate RBP–target associations (a separate workflow with its own inputs)

---

## Installation

### Requirements
Validated with Python 3.9 and CPU inference on Linux. Other configurations have not yet been verified.

### Install DeepRBP
```bash
git clone https://github.com/ML4BM-Lab/DeepRBP.git
cd DeepRBP

conda create -n DeepRBP python=3.9
conda activate DeepRBP
pip install -e .
```

## Quick start: use the pretrained DeepRBP model
We provide a pretrained DeepRBP predictor hosted on Hugging Face.

🔗 **Model repository**
https://huggingface.co/ML4BM-Lab/DeepRBP

The pretrained model consists of four required files:
- `model.ckpt` — trained DeepRBP predictor checkpoint
- `scaler.joblib` — fitted input scaler
- `sigma.npy` — part of the scaling of RBP input features
- `DeepRBP_feature_spec.xlsx` — feature manifest (RBPs/genes/transcripts + exact order)

**Important:** Keep the four pretrained-model files together. New-sample inference also requires a compatible transcript–gene mapping (`data/annotation/getBM_gencode_v23.csv`), specified separately with `--mapping_csv`. Its availability in the public distribution has not yet been confirmed.

### 1. Download the pretrained model bundle

**Option A (recommended): download from Hugging Face using Git LFS**
The model checkpoint is stored using **Git Large File Storage (Git LFS)**.

**Install and initialize Git LFS**
```bash
git lfs install
```

If `git lfs` is not available, install it first:
- **macOS**: `brew install git-lfs`
- **Ubuntu/Debian**: `sudo apt install git-lfs`

**Clone the pretrained model repository**
```bash
git clone https://huggingface.co/ML4BM-Lab/DeepRBP pretrained_model
```

After cloning, verify that the four files above are present and that Git LFS has downloaded the checkpoint contents.

If the repository is private, Hugging Face may ask for credentials.
Use your Hugging Face username and an access token (not your password).

**Option B: manual download**
If you prefer not to use Git LFS:

1. Open: `https://huggingface.co/ML4BM-Lab/DeepRBP`
2. Download:
  - `model.ckpt`
  - `scaler.joblib`
  - `sigma.npy`
  - `DeepRBP_feature_spec.xlsx`
3. Place them together in a local folder.

---

### 2. Recommended local layout
```text
DeepRBP/
├── pretrained_model/
│   ├── model.ckpt
│   ├── scaler.joblib
│   ├── sigma.npy
│   └── DeepRBP_feature_spec.xlsx
├── data/
│   ├── my_dataset/
│   │   ├── RBPs_log2p_tpm.csv
│   │   ├── gn_tpm.csv
│   │   ├── trans_log2p_tpm.csv          # optional: supervised evaluation
│   │   └── phenotype_metadata.csv      # optional: other workflows
│   └── annotation/
│       └── getBM_gencode_v23.csv       # required for new-sample inference
├── output/
└── src/
```

---

### 3. Do I need data preparation or training?
Use this rule of thumb:

- For inference on new samples, you need `RBPs_log2p_tpm.csv` (log2(TPM+1)) and `gn_tpm.csv` (TPM) with matching sample IDs and the exact features in `DeepRBP_feature_spec.xlsx`.
- Observed `trans_log2p_tpm.csv` is **not required** to predict new samples; it is needed for supervised evaluation and some historical workflows.
- `phenotype_metadata.csv` is not required for new-sample inference.
- If you need to generate compatible matrices, go to [Data preparation](#data-preparation).
- To change the pretrained feature set or train a model, see [Training a model from scratch (advanced)](#training-a-model-from-scratch-advanced).
---

## Run the pretrained DeepRBP predictor on your data
For new samples, use the label-free pretrained predictor: no retraining, observed transcript abundances or tumor metadata are required.

The predictor aligns sample IDs and feature columns, applies the matching pretrained scaler, and exports transcript abundances and isoform-usage percentages. For RBP–target prioritization, the DeepLIFT explainer is a separate workflow with its own input requirements (Step 2).

## Required input files
For **label-free inference**, provide two CSV matrices with sample IDs in the first column and features in subsequent columns:

- **`RBPs_log2p_tpm.csv`** — samples × RBPs, in `log2(TPM+1)`.
- **`gn_tpm.csv`** — samples × genes, in untransformed TPM.

The two matrices must contain the same sample identifiers. Observed `trans_log2p_tpm.csv` (samples × transcripts, `log2(TPM+1)`) is needed only for **supervised evaluation** or workflows that explicitly require it. `phenotype_metadata.csv` is not required for this predictor.

## Feature compatibility
DeepRBP expects your matrices to match the feature manifest used during training:
```text
DeepRBP_feature_spec.xlsx
```

This file defines:
- the list of RBPs, genes, and transcripts,
- and their **exact order**.

**Feature compatibility:** The pretrained checkpoint expects **1,348 RBPs**, **1,037 genes** and produces **11,459 transcript predictions**. The interface reorders RBP and gene columns by their exact identifiers and aligns gene rows to the RBP sample order.

Missing, additional or duplicate identifiers, non-finite values and negative TPM are rejected. Ensembl version suffixes are not removed automatically, and missing features are not imputed. A different feature set requires a separately trained compatible model.

---

### Annotation mapping (`getBM_gencode_v23.csv`)

New-sample inference requires the transcript–gene mapping compatible with the pretrained feature manifest (GENCODE v23 / Ensembl 81 / GRCh38.p3):

```text
data/annotation/getBM_gencode_v23.csv
```

Supply its actual location using `--mapping_csv`. The predictor aligns the mapping by `Transcript_ID`, checks the gene assignments and does not depend on row order.

**Distribution note:** this mapping is separate from the four pretrained-model files listed above. Its availability to external users still needs confirmation; do not assume that a `pretrained_model/getBM.csv` file exists.

### Step 1. Run the pretrained predictor
For **new samples without observed transcript abundances**, run the validated CPU-compatible module:

```bash
python -m deeprbp.training_module.predict_new_samples \
    --rbp_csv data/my_dataset/RBPs_log2p_tpm.csv \
    --gene_csv data/my_dataset/gn_tpm.csv \
    --model_checkpoint pretrained_model/model.ckpt \
    --scaler_dir pretrained_model \
    --feature_spec pretrained_model/DeepRBP_feature_spec.xlsx \
    --mapping_csv data/annotation/getBM_gencode_v23.csv \
    --output_dir output/new_samples \
    --trusted_checkpoint
```

The output directory must **not already exist**. Use `--trusted_checkpoint` only with a checkpoint from a trusted source; the historical Lightning checkpoint requires this explicit acknowledgement. Inference runs on CPU by default, without transcript labels. Do not refit the pretrained scaler.

**Optional: supervised evaluation (requires observed transcript abundances).** The existing `run-deeprbp-evaluator` workflow computes performance metrics and is **not a prerequisite** for predicting new samples.

**Example supervised evaluator config (YAML)**
```yaml
# src/deeprbp/configs/config_model_eval.yaml
test_path_files: "data/my_dataset"

getBM_path: "data/annotation/getBM_gencode_v23.csv"
gene_col_name: "Gene_ID"
trans_col_name: "Transcript_ID"
sample_category: "detailed_category"   # optional; remove if not needed
cuda: True
val_batch_size: 256
plot_results: True
seed: 42

# IMPORTANT: use the scaler bundled with the pretrained model
scaler_dir: "pretrained_model"
```

**Run locally**
```bash
run-deeprbp-evaluator \
  --config_path src/deeprbp/configs/config_model_eval.yaml \
  --model_checkpoint pretrained_model/model.ckpt \
  --output_dir output/results/eval_pretrained \
  --num_workers 4 \
  --verbose 1
```

This optional supervised evaluator computes performance metrics using observed transcript abundances; it is not the label-free prediction command.

**Run on HPC / SLURM**
```bash
sbatch slurm/training_module/run_evaluate_predictor.sh
```

**Bundled scaler (required for pretrained inference and evaluation)**
With `pretrained_model/model.ckpt`, use its matching `scaler.joblib` and `sigma.npy` from `pretrained_model`. Do not fit a new scaler.

---

### Step 2. Run the explainer
DeepLIFT attributions support prioritization of candidate RBP–transcript and RBP–gene associations. The explainer has its own input and configuration requirements: see the [Explainability module README](src/deeprbp/explainability_module/README.md). The three label-free prediction CSVs are not guaranteed to be direct explainer inputs.

DeepRBP computes:
- **TxRBP scores**: transcript × RBP scores
- **GxRBP scores**: gene × RBP scores obtained by collapsing transcript scores to genes

By default, the explainer uses `DeepLIFT`.

**Minimal explainer config (single-run mode)**
Use this when:
- your dataset has no TCGA-like categories, or
- you do not provide `phenotype_metadata.csv`, or
- you simply want one run over all samples.

```yaml 
# src/deeprbp/configs/config_model_explain.yaml
test_path_files: "data/my_dataset"
getBM_path: "data/annotation/getBM_gencode_v23.csv"
gene_col_name: "Gene_ID"
trans_col_name: "Transcript_ID"
explanation_method: "DeepLIFT"
reference_data: "knockout_reference"
batch_reduction_method: "t-statistic"
gene_collapse_method: "max_absolute_value"
save_per_sample_scores: false
```

**Run locally**
```bash
run-deeprbp-explainer \
  --config_path src/deeprbp/configs/config_model_explain.yaml \
  --model_ckpt_path pretrained_model/model.ckpt \
  --scaler_dir pretrained_model \
  --output_dir output/results/explainer_all_samples
```

**Optional: hidden-layer attributions**
You can also compute attributions to the last hidden layer (HL × RBP) by adding:

```bash
run-deeprbp-explainer \
  --config_path src/deeprbp/configs/config_model_explain.yaml \
  --model_ckpt_path pretrained_model/model.ckpt \
  --scaler_dir pretrained_model \
  --output_dir output/results/explainer_all_samples \
  --analyze_hidden_layer
```

**Run on HPC / SLURM**
```bash
cd slurm/explainability_module

# Standard run
sbatch run_explainer.sh

# Hidden-layer attributions
ANALYZE_HL=true sbatch run_explainer.sh
```

### Expected outputs
**Label-free predictor** (`--output_dir`; gzip-compressed CSVs, samples in rows and modelled transcripts in canonical column order):

| File | Contents |
| --- | --- |
| `pred_trans_log2p_tpm.csv.gz` | Predicted transcript abundance in `log2(TPM+1)` |
| `pred_trans_tpm.csv.gz` | Reconstructed transcript abundance in TPM |
| `pred_isoform_usage_pct.csv.gz` | Within-gene isoform-usage percentage among modelled transcripts |

For sample $s$ and transcript $t$, with $T_{g(t)}$ denoting only the transcripts of gene $g(t)$ modelled by DeepRBP:

$$
\widehat U_{st}=100\frac{\widehat{\mathrm{TPM}}_{st}}{\sum_{k\in T_{g(t)}}\widehat{\mathrm{TPM}}_{sk}}.
$$

Percentages sum to approximately 100% per gene when the predicted transcript-TPM sum is positive; otherwise the percentages are `NaN`. This is **not** `100 ×` the original Sigmoid factor. Predicted transcript TPMs are not renormalized to force their sum to equal observed gene TPM.

**Optional supervised evaluator:** reports performance metrics and, when enabled, plots/diagnostics; it additionally requires observed transcript abundances.

**Explainer**
Single-run mode typically produces:
```bash
<output_dir>/
  df_scores_TxRBP.csv
  df_scores_GxRBP.csv
  result_table.csv
  df_scores_TxRBP_per_sample.csv   # only if save_per_sample_scores: true
  df_scores_HLxRBP.csv             # only with --analyze_hidden_layer
```

---

## Data preparation
### When this section is needed
Use this section when you need to create DeepRBP-compatible expression matrices. **New-sample inference** needs only `RBPs_log2p_tpm.csv` (log2(TPM+1)) and `gn_tpm.csv` (TPM). It does not require observed `trans_log2p_tpm.csv` or `phenotype_metadata.csv`.

Some preprocessing, supervised evaluation and explainability workflows have additional requirements. This section describes one way to prepare data from RNA-seq quantifications.

### Using DeepRBP with your own RNA-seq data
DeepRBP can be applied to any RNA-seq dataset, including:
- custom cancer cohorts,
- in-vitro experiments,
- RBP knockdown or perturbation studies.

At a high level, the required steps are:
1. **Quantify expression**
  - transcript-level TPMs,
  - gene-level TPMs (e.g. Salmon, Kallisto, or equivalent)

2. **Build DeepRBP input matrices**
  - transcript TPM matrix,
  - gene TPM matrix,
  - RBP expression matrix (subset of genes),
  - optional sample metadata

3. **Apply standard DeepRBP transformations**
  - `log2(TPM + 1)` where required

4. **Export files using the expected filenames**
  - `RBPs_log2p_tpm.csv`
  - `trans_log2p_tpm.csv`
  - `gn_tpm.csv`
  - `phenotype_metadata.csv`

### Standard pipeline: kallisto → DeepRBP inputs
If your samples were quantified with kallisto, DeepRBP provides a preprocessing pipeline that converts abundance.tsv files into DeepRBP-ready inputs using the same preprocessing logic as model training.

The pipeline expects:
- one folder per sample under kallisto_output/, each containing abundance.tsv,
- a metadata CSV with a Run column (sample IDs),
- the DeepRBP feature specification file.

#### Basic execution
```bash
preprocess-user-data \
  --kallisto_output <DATASET_DIR>/kallisto_output \
  --metadata_csv   <DATASET_DIR>/metadata.csv \
  --feature_spec   pretrained_model/DeepRBP_feature_spec.xlsx \
  --output_dir     <DATASET_DIR>/deeprbp_inputs \
  --group_col tissue_type
```

This command creates one output folder per group (e.g. per tissue or condition), each containing:
- `RBPs_log2p_tpm.csv`
- `trans_log2p_tpm.csv`
- `gn_tpm.csv`
- `phenotype_metadata.csv`

Optional arguments allow further splitting (e.g. by tumor stage or cell line). The label-free predictor consumes only `RBPs_log2p_tpm.csv` and `gn_tpm.csv` from these outputs; other workflows may use transcript abundances and metadata.

#### Execution on HPC systems (optional)
```bash
sbatch preprocess_datauser.sh \
  --kallisto_output <DATASET_DIR>/kallisto_output \
  --metadata_csv   <DATASET_DIR>/metadata.csv \
  --feature_spec   pretrained_model/DeepRBP_feature_spec.xlsx \
  --output_dir     <DATASET_DIR>/deeprbp_inputs \
  --group_col      tissue_type
```

This is functionally equivalent to direct execution and is recommended for large-scale preprocessing.

---

## Training a model from scratch (advanced)
Most users do **not** need to train a model.

Training from scratch is only needed if you want to:
- reproduce the full training workflow,
- train on a large cohort such as TCGA,
- change the feature specification,
- or optimize a new architecture.

For that workflow, see the [Training module README](src/deeprbp/training_module/README.md).

That documentation covers:
- TCGA download,
- feature specification,
- preprocessing for training,
- train/test splits,
- predictor training,
- and optional hyperparameter optimization.

---

## Additional module-specific documentation

The repository also includes documentation for specialized workflows:
- [Training module](src/deeprbp/training_module/README.md)
- [Explainability module / DeepLIFT](src/deeprbp/explainability_module/README.md)
- [POSTAR validation](src/deeprbp/explainability_module/postar_validation/README.md)
- [Real knockdowns](src/deeprbp/explainability_module/real_knockdowns/README.md)
- [Complex analysis / CORUM](src/deeprbp/explainability_module/complex_analysis/README.md)

If you want to reproduce the **TCGA experiments reported in the manuscript**, including tumor-type/category runs and downstream validations, please follow the module-specific documentation in: `src/deeprbp/explainability_module/README.md`

## Citation
If you use DeepRBP in your work, please cite:

DeepRBP: A novel deep neural network for inferring splicing regulation
https://doi.org/10.1101/2024.04.11.589004
