"""Predict transcript abundance and modelled isoform usage without observed transcripts."""

import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd
import torch

from deeprbp.data_loading.data_loader import Scaler
from deeprbp.data_preprocessing.feature_spec_utils import (
    enforce_feature_order,
    load_feature_spec,
)
from deeprbp.training_module.evaluation import calculate_isoform_usage_percentages
from deeprbp.training_module.model import PredictorModel


def read_expression_matrix(path, label):
    with Path(path).open("r", encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle), [])
    if len(header) < 2:
        raise ValueError(f"{label}: expected a sample-ID column and feature columns")
    if not all(feature.strip() for feature in header[1:]):
        raise ValueError(f"{label}: empty feature identifier")
    if len(header[1:]) != len(set(header[1:])):
        raise ValueError(f"{label}: duplicate feature identifiers")

    data = pd.read_csv(path, index_col=0, dtype=str, encoding="utf-8-sig")
    if data.empty or data.index.isna().any() or not data.index.is_unique:
        raise ValueError(f"{label}: missing, empty or duplicate sample identifiers")
    if any(not str(sample).strip() for sample in data.index):
        raise ValueError(f"{label}: blank sample identifier")
    try:
        data = data.apply(pd.to_numeric, errors="raise")
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{label}: expression values must be numeric") from exc

    values = data.to_numpy(dtype=np.float64)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{label}: values must be finite and non-negative")
    return data.astype(np.float64)


def align_features(data, expected, label):
    if len(expected) != len(set(expected)):
        raise ValueError(f"{label}: duplicate identifiers in feature specification")
    missing = sorted(set(expected) - set(data.columns))
    extra = sorted(set(data.columns) - set(expected))
    if missing or extra:
        raise ValueError(
            f"{label}: {len(missing)} missing, {len(extra)} extra features; "
            f"missing examples: {missing[:3]}, extra examples: {extra[:3]}"
        )
    return enforce_feature_order(
        data.T, expected, name=label, fill_missing=False
    ).T


def main():
    parser = argparse.ArgumentParser(
        description="Predict DeepRBP transcript abundances from RBPs and gene TPM."
    )
    parser.add_argument("--rbp_csv", required=True)
    parser.add_argument("--gene_csv", required=True)
    parser.add_argument("--model_checkpoint", required=True)
    parser.add_argument("--scaler_dir", required=True)
    parser.add_argument("--feature_spec", required=True)
    parser.add_argument("--mapping_csv", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--batch_size", type=int, default=16)
    parser.add_argument(
        "--trusted_checkpoint", action="store_true",
        help="Acknowledge that this Lightning checkpoint is from a trusted source."
    )
    args = parser.parse_args()

    if args.batch_size <= 0:
        parser.error("--batch_size must be positive")
    if not args.trusted_checkpoint:
        parser.error(
            "--trusted_checkpoint is required for the known DeepRBP checkpoint; "
            "never use it for checkpoints of unknown provenance"
        )

    output_dir = Path(args.output_dir)
    if output_dir.exists():
        raise FileExistsError(f"Output path already exists: {output_dir}")

    rbp_ids, gene_ids, transcript_ids = load_feature_spec(args.feature_spec)
    if (len(rbp_ids), len(gene_ids), len(transcript_ids)) != (1348, 1037, 11459):
        raise ValueError("Feature specification dimensions do not match the pretrained model")
    for name, ids in (
        ("RBPs", rbp_ids), ("Genes", gene_ids), ("Transcripts", transcript_ids)
    ):
        if len(ids) != len(set(ids)) or any(not x or x == "nan" for x in ids):
            raise ValueError(f"{name}: invalid feature specification identifiers")

    rbps = read_expression_matrix(args.rbp_csv, "RBPs")
    genes = read_expression_matrix(args.gene_csv, "Genes")

    if set(rbps.index) != set(genes.index):
        raise ValueError("Sample identifiers differ between RBP and gene matrices")
    genes = genes.loc[rbps.index]

    rbps = align_features(rbps, rbp_ids, "RBPs")
    genes = align_features(genes, gene_ids, "Genes")

    mapping = pd.read_csv(
        args.mapping_csv,
        usecols=["Transcript_ID", "Gene_ID"],
        dtype=str,
    )
    if (mapping["Transcript_ID"].isna().any()
            or mapping["Transcript_ID"].duplicated().any()
            or mapping["Gene_ID"].isna().any()):
        raise ValueError("Mapping contains missing or duplicate transcript identifiers")
    if not pd.Index(transcript_ids).isin(mapping["Transcript_ID"]).all():
        raise ValueError("Mapping is missing modelled transcripts")

    aligned_mapping = mapping.set_index("Transcript_ID").loc[transcript_ids]
    expanded_gene_ids = aligned_mapping["Gene_ID"].tolist()
    if not pd.Index(expanded_gene_ids).isin(genes.columns).all():
        raise ValueError("Mapping requires genes absent from the feature specification")

    gene_expr = genes.loc[:, expanded_gene_ids]
    if gene_expr.shape[1] != len(transcript_ids):
        raise ValueError("Expanded gene expression does not match transcript output")

    scaler = Scaler.load(args.scaler_dir)
    if scaler.scaler.n_features_in_ != len(rbp_ids):
        raise ValueError("Pretrained scaler feature count differs from the manifest")
    stored_names = getattr(scaler.scaler, "feature_names_in_", None)
    if stored_names is not None and list(map(str, stored_names)) != rbp_ids:
        raise ValueError("Pretrained scaler feature order differs from the manifest")
    if (not np.isfinite(np.asarray(scaler.sigma)).all()
            or not (np.asarray(scaler.sigma) > 0).all()):
        raise ValueError("Invalid pretrained scaler sigma")

    scaled_rbps = scaler.transform(rbps)
    if not np.isfinite(scaled_rbps.to_numpy(dtype=np.float64)).all():
        raise ValueError("Non-finite values produced by the pretrained scaler")

    # Lightning checkpoints may contain Python objects in hyperparameters.
    # Restricted loading failed for the historical checkpoint during D1.4.
    # This load is permitted only after the explicit trusted-source flag.
    model = PredictorModel.load_from_checkpoint(
        args.model_checkpoint,
        map_location="cpu",
        weights_only=False,
    )

    if model.input_size != len(rbp_ids) or model.output_size != len(transcript_ids):
        raise ValueError("Checkpoint input/output dimensions differ from the manifest")
    if list(map(str, model.trans_names)) != transcript_ids:
        raise ValueError("Checkpoint transcript order differs from the manifest")
    if list(map(str, model.gene_names)) != gene_ids:
        raise ValueError("Checkpoint gene IDs/order differ from the manifest")

    checkpoint_mapping = getattr(model, "getBM", None)
    if isinstance(checkpoint_mapping, pd.DataFrame):
        if {"Transcript_ID", "Gene_ID"}.issubset(checkpoint_mapping.columns):
            if (checkpoint_mapping["Transcript_ID"].duplicated().any()
                    or not pd.Index(transcript_ids).isin(
                        checkpoint_mapping["Transcript_ID"]
                    ).all()):
                raise ValueError("Checkpoint transcript-to-gene mapping is incomplete")
            checkpoint_genes = (
                checkpoint_mapping.set_index("Transcript_ID")
                .loc[transcript_ids, "Gene_ID"].astype(str).tolist()
            )
            if checkpoint_genes != expanded_gene_ids:
                raise ValueError("Checkpoint transcript-to-gene mapping differs")

    model.cpu()
    model.eval()

    rbp_tensor = torch.tensor(scaled_rbps.to_numpy(), dtype=torch.float32)
    gene_tensor = torch.tensor(gene_expr.to_numpy(), dtype=torch.float32)

    parts = []
    with torch.inference_mode():
        for start in range(0, len(rbps), args.batch_size):
            batch = model(
                rbp_tensor[start:start + args.batch_size],
                gene_tensor[start:start + args.batch_size],
            )
            parts.append(batch.detach().cpu().numpy())

    log_values = np.concatenate(parts, axis=0)
    if log_values.shape != (len(rbps), len(transcript_ids)):
        raise ValueError("Unexpected model prediction dimensions")
    if not np.isfinite(log_values).all() or (log_values < 0).any():
        raise ValueError("Model produced non-finite or negative log2(TPM+1)")

    pred_log = pd.DataFrame(
        log_values.astype(np.float64), index=rbps.index, columns=transcript_ids
    )
    pred_tpm = pd.DataFrame(
        np.exp2(log_values.astype(np.float64)) - 1.0,
        index=rbps.index,
        columns=transcript_ids,
    )
    usage = calculate_isoform_usage_percentages(pred_tpm, mapping)

    output_dir.mkdir(parents=True, exist_ok=False)
    pred_log.to_csv(
        output_dir / "pred_trans_log2p_tpm.csv.gz", compression="gzip"
    )
    pred_tpm.to_csv(
        output_dir / "pred_trans_tpm.csv.gz", compression="gzip"
    )
    usage.to_csv(
        output_dir / "pred_isoform_usage_pct.csv.gz", compression="gzip"
    )

    print(f"Samples: {len(rbps)}; transcripts: {len(transcript_ids)}")
    print(f"Predictions saved in: {output_dir}")


if __name__ == "__main__":
    main()
