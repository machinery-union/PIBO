#!/usr/bin/env python3
"""Generate PIBO six-epitope-bin ESM-2 embeddings from an E-protein FASTA.

Pipeline (matching the V6 preprocessing definitions):
  1. Embed each E protein with local ESM-2 650M layer 33 (1,280 dimensions).
  2. Align it globally to four serotype references (BLOSUM62; gap open -10,
     gap extend -0.5), select the highest-scoring reference, and map query
     residue indices to 1-based unified reference positions.
  3. Mean-pool residue vectors in six disjoint bins in this fixed order:
     EDI, EDII, FL, EDE, EDIII, EDIII_LR.

The reference FASTA must contain the four fixed anchor accessions; it can be
the same FASTA as --fasta. Reference sequences are deliberately not embedded
in this script. ESM-2 weights and the fair-esm/torch packages are external
requirements and are not downloaded automatically.

Each successful strain is checkpointed before final assembly. Outputs are raw
(uncentered) bin_pooled.npz arrays of shape (6,1280), q2ref_cache.npz,
e_coords_all.csv (e_id,serotype), generation_report.csv, and summary.json.
The independent frozen center_mu.npz is not regenerated here.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import OrderedDict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices

REP_LAYER = 33
EMB_DIM = 1280
MAX_LEN = 2048
CHECKPOINT_SCHEMA = "pibo_esm2_six_bin_v1"
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
ANCHORS = OrderedDict({
    "DENV1": "ACF49259.1",
    "DENV2": "AAC59275.1",
    "DENV3": "ALS05358.1",
    "DENV4": "AAX48017.1",
})
EPITOPE_BINS = OrderedDict({
    "EDI": [(1, 51), (132, 192), (280, 295)],
    "EDII": [(52, 131), (193, 279)],
    "FL": [(98, 110)],
    "EDE": [(67, 73), (148, 160)],
    "EDIII": [(296, 394)],
    "EDIII_LR": [(305, 310), (330, 341), (362, 369), (382, 389)],
})
BIN_NAMES = list(EPITOPE_BINS)
_RAW = {
    name: {pos for start, end in segments for pos in range(start, end + 1)}
    for name, segments in EPITOPE_BINS.items()
}
BIN_POS = {
    "FL": sorted(_RAW["FL"]),
    "EDIII_LR": sorted(_RAW["EDIII_LR"]),
    "EDE": sorted(_RAW["EDE"]),
    "EDI": sorted(_RAW["EDI"] - _RAW["EDE"]),
    "EDII": sorted(_RAW["EDII"] - _RAW["FL"] - _RAW["EDE"]),
    "EDIII": sorted(_RAW["EDIII"] - _RAW["EDIII_LR"]),
}


def clean_nid(raw: str) -> str:
    value = str(raw).strip().lstrip(">").split()[0]
    return value.split("[")[0].strip().lower()


def clean_sequence(sequence: str) -> str:
    sequence = str(sequence).upper().replace("-", "").replace("*", "")
    return "".join(aa if aa in VALID_AA else "X" for aa in sequence)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    with path.open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            identifier = clean_nid(record.id)
            sequence = clean_sequence(str(record.seq))
            if not identifier or not sequence:
                raise ValueError("FASTA contains an empty identifier or sequence")
            if len(sequence) > MAX_LEN:
                raise ValueError(f"Sequence length exceeds {MAX_LEN}: {identifier}")
            records.append((identifier, sequence))
    if not records:
        raise ValueError(f"No FASTA records found: {path}")
    identifiers = [identifier for identifier, _ in records]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError("FASTA identifiers are not unique after PIBO normalization")
    return records


def load_references(path: Path) -> OrderedDict[str, tuple[str, str]]:
    records = dict(read_fasta(path))
    references = OrderedDict()
    for serotype, accession in ANCHORS.items():
        identifier = clean_nid(accession)
        if identifier not in records:
            raise ValueError(f"Reference FASTA lacks the {serotype} anchor {accession}")
        references[serotype] = (identifier, records[identifier])
    return references


def build_aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aligner.mode = "global"
    return aligner


def map_to_reference(query: str, reference: str, aligner: PairwiseAligner):
    alignment = aligner.align(reference, query)[0]
    mapping = {}
    ref_blocks, query_blocks = alignment.aligned[0], alignment.aligned[1]
    for (ref_start, ref_end), (query_start, query_end) in zip(ref_blocks, query_blocks):
        for offset in range(ref_end - ref_start):
            mapping[query_start + offset] = ref_start + offset + 1
    return mapping, float(alignment.score)


def choose_reference(sequence: str, references, aligner: PairwiseAligner):
    best = None
    for serotype, (reference_id, reference_sequence) in references.items():
        mapping, score = map_to_reference(sequence, reference_sequence, aligner)
        if best is None or score > best["alignment_score"]:
            best = {
                "serotype": serotype,
                "reference_id": reference_id,
                "alignment_score": score,
                "q2ref": mapping,
            }
    return best


def per_bin_pooled(embedding: np.ndarray, q2ref: dict[int, int]) -> np.ndarray | None:
    if embedding.ndim != 2 or embedding.shape[1] != EMB_DIM:
        raise ValueError(f"Expected residue embedding shape (L,{EMB_DIM})")
    ref_to_query = {ref: query for query, ref in q2ref.items()}
    pooled = np.zeros((len(BIN_NAMES), EMB_DIM), dtype=np.float32)
    for index, name in enumerate(BIN_NAMES):
        positions = BIN_POS[name]
        residue_indices = [
            ref_to_query[pos] for pos in positions
            if pos in ref_to_query and 0 <= ref_to_query[pos] < embedding.shape[0]
        ]
        if not residue_indices:
            return None
        pooled[index] = embedding[residue_indices].mean(axis=0)
    return pooled


def sequence_digest(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def checkpoint_path(directory: Path, identifier: str) -> Path:
    safe_name = hashlib.sha256(identifier.encode("utf-8")).hexdigest()
    return directory / f"{safe_name}.npz"


def save_checkpoint(path: Path, identifier: str, sequence: str, pooled: np.ndarray,
                    metadata: dict) -> None:
    q2ref_array = np.asarray(
        [[query, ref] for query, ref in sorted(metadata["q2ref"].items())],
        dtype=np.int32,
    )
    temporary = path.with_suffix(".tmp")
    with temporary.open("wb") as handle:
        np.savez_compressed(
            handle,
            schema=np.asarray(CHECKPOINT_SCHEMA),
            e_id=np.asarray(identifier),
            sequence_sha256=np.asarray(sequence_digest(sequence)),
            bin_pooled=pooled.astype(np.float32),
            q2ref=q2ref_array,
            serotype=np.asarray(metadata["serotype"]),
            reference_id=np.asarray(metadata["reference_id"]),
            alignment_score=np.asarray(metadata["alignment_score"], dtype=np.float64),
        )
    temporary.replace(path)


def load_checkpoint(path: Path, identifier: str, sequence: str) -> dict | None:
    if not path.exists():
        return None
    try:
        with np.load(path, allow_pickle=False) as data:
            required = {
                "schema", "e_id", "sequence_sha256", "bin_pooled", "q2ref",
                "serotype", "reference_id", "alignment_score",
            }
            if not required <= set(data.files):
                return None
            if str(data["schema"].item()) != CHECKPOINT_SCHEMA:
                return None
            if str(data["e_id"].item()) != identifier:
                return None
            if str(data["sequence_sha256"].item()) != sequence_digest(sequence):
                return None
            pooled = np.asarray(data["bin_pooled"], dtype=np.float32)
            q2ref = np.asarray(data["q2ref"], dtype=np.int32)
            if pooled.shape != (len(BIN_NAMES), EMB_DIM):
                return None
            if q2ref.ndim != 2 or q2ref.shape[1] != 2:
                return None
            return {
                "e_id": identifier,
                "bin_pooled": pooled,
                "q2ref": q2ref,
                "serotype": str(data["serotype"].item()),
                "reference_id": str(data["reference_id"].item()),
                "alignment_score": float(data["alignment_score"].item()),
            }
    except (OSError, ValueError, KeyError):
        return None


def atomic_savez(path: Path, arrays: dict[str, np.ndarray]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("wb") as handle:
        np.savez_compressed(handle, **arrays)
    temporary.replace(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, type=Path,
                        help="E-protein FASTA to embed.")
    parser.add_argument("--reference-fasta", required=True, type=Path,
                        help="FASTA containing the four fixed PIBO anchor sequences.")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--model-path", type=Path,
                        help="Local esm2_t33_650M_UR50D.pt weights.")
    parser.add_argument("--esm-repo", type=Path,
                        help="Optional local fair-esm source directory to add to sys.path.")
    parser.add_argument("--device", choices=["auto", "cuda", "cpu"], default="auto")
    parser.add_argument("--batch-size", type=int, default=2)
    parser.add_argument("--max-records", type=int,
                        help="Process only the first N FASTA records (for testing).")
    parser.add_argument("--assemble-only", action="store_true",
                        help="Assemble existing per-strain checkpoints without loading ESM-2.")
    args = parser.parse_args()
    if args.batch_size < 1:
        parser.error("--batch-size must be >=1")
    if args.max_records is not None and args.max_records < 1:
        parser.error("--max-records must be >=1")

    records = read_fasta(args.fasta)
    if args.max_records is not None:
        records = records[:args.max_records]
    references = load_references(args.reference_fasta)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    checkpoint_dir = args.output_dir / "checkpoints"
    checkpoint_dir.mkdir(exist_ok=True)

    aligner = build_aligner()
    pending = []
    failures: dict[str, str] = {}
    cached_ids = set()
    uncached = []
    for identifier, sequence in records:
        checkpoint = load_checkpoint(
            checkpoint_path(checkpoint_dir, identifier), identifier, sequence
        )
        if checkpoint is not None:
            cached_ids.add(identifier)
        else:
            uncached.append((identifier, sequence))

    model = None
    batch_converter = None
    device = None
    torch = None
    if uncached and not args.assemble_only:
        if args.model_path is None:
            parser.error("--model-path is required when new embeddings must be computed")
        if not args.model_path.is_file():
            parser.error(f"ESM-2 model file not found: {args.model_path}")
        try:
            if args.esm_repo:
                sys.path.insert(0, str(args.esm_repo.expanduser().resolve()))
            import torch as torch_module
            import esm
            torch = torch_module
            model, alphabet = esm.pretrained.load_model_and_alphabet_local(
                str(args.model_path.expanduser().resolve())
            )
            batch_converter = alphabet.get_batch_converter()
            device = args.device
            if device == "auto":
                device = "cuda" if torch.cuda.is_available() else "cpu"
            if device == "cuda" and not torch.cuda.is_available():
                raise RuntimeError("CUDA was requested but is unavailable")
            model = model.to(device).eval()
        except (ImportError, RuntimeError, OSError) as exc:
            parser.error(f"Unable to load local ESM-2: {type(exc).__name__}: {exc}")

    for identifier, sequence in uncached:
        if args.assemble_only:
            failures[identifier] = "checkpoint_missing"
            continue
        try:
            metadata = choose_reference(sequence, references, aligner)
            pending.append((identifier, sequence, metadata))
        except (ValueError, RuntimeError) as exc:
            failures[identifier] = f"alignment_failed: {exc}"

    def embed_batch(batch):
        converted = batch_converter([(identifier, sequence) for identifier, sequence, _ in batch])
        _, _, tokens = converted
        tokens = tokens.to(device)
        with torch.no_grad():
            result = model(tokens, repr_layers=[REP_LAYER], return_contacts=False)
        embeddings = []
        for index, (_, sequence, _) in enumerate(batch):
            embedding = result["representations"][REP_LAYER][
                index, 1:len(sequence) + 1, :
            ].detach().cpu().numpy().astype(np.float32)
            embeddings.append(embedding)
        return embeddings

    def process_batch(batch) -> None:
        try:
            embeddings = embed_batch(batch)
        except RuntimeError as exc:
            if "out of memory" in str(exc).lower() and len(batch) > 1:
                if device == "cuda":
                    torch.cuda.empty_cache()
                for item in batch:
                    process_batch([item])
                return
            for identifier, _, _ in batch:
                failures[identifier] = f"esm2_failed: {type(exc).__name__}: {str(exc)[:200]}"
            return
        except Exception as exc:
            for identifier, _, _ in batch:
                failures[identifier] = f"esm2_failed: {type(exc).__name__}: {str(exc)[:200]}"
            return

        for (identifier, sequence, metadata), embedding in zip(batch, embeddings):
            try:
                if embedding.shape[0] != len(sequence):
                    raise ValueError("residue embedding length does not match sequence")
                pooled = per_bin_pooled(embedding, metadata["q2ref"])
                if pooled is None:
                    raise ValueError("one_or_more_epitope_bins_have_no_mapped_residues")
                save_checkpoint(
                    checkpoint_path(checkpoint_dir, identifier),
                    identifier, sequence, pooled, metadata,
                )
            except (ValueError, OSError) as exc:
                failures[identifier] = f"pooling_or_checkpoint_failed: {exc}"

    for start in range(0, len(pending), args.batch_size):
        process_batch(pending[start:start + args.batch_size])
        print(f"[embed] attempted={min(start + args.batch_size, len(pending))}/{len(pending)}",
              flush=True)

    pooled_output = {}
    q2ref_output = {}
    coordinate_rows = []
    report_rows = []
    missing_count = 0
    for identifier, sequence in records:
        checkpoint = load_checkpoint(
            checkpoint_path(checkpoint_dir, identifier), identifier, sequence
        )
        if checkpoint is None:
            missing_count += 1
            report_rows.append({
                "e_id": identifier,
                "status": "failed",
                "source": "not_available",
                "serotype": "",
                "reference_id": "",
                "alignment_score": "",
                "n_q2ref": 0,
                "detail": failures.get(identifier, "invalid_or_missing_checkpoint"),
            })
            continue
        pooled_output[identifier] = checkpoint["bin_pooled"]
        q2ref_output[identifier] = checkpoint["q2ref"]
        coordinate_rows.append({"e_id": identifier, "serotype": checkpoint["serotype"]})
        report_rows.append({
            "e_id": identifier,
            "status": "ok",
            "source": "checkpoint" if identifier in cached_ids else "computed_this_run",
            "serotype": checkpoint["serotype"],
            "reference_id": checkpoint["reference_id"],
            "alignment_score": f"{checkpoint['alignment_score']:.6f}",
            "n_q2ref": len(checkpoint["q2ref"]),
            "detail": failures.get(identifier, ""),
        })

    atomic_savez(args.output_dir / "bin_pooled.npz", pooled_output)
    atomic_savez(args.output_dir / "q2ref_cache.npz", q2ref_output)
    with (args.output_dir / "e_coords_all.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["e_id", "serotype"])
        writer.writeheader()
        writer.writerows(coordinate_rows)
    with (args.output_dir / "generation_report.csv").open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(report_rows[0]))
        writer.writeheader()
        writer.writerows(report_rows)

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "input_records_selected": len(records),
        "successful_records": len(pooled_output),
        "checkpoint_hits": len(cached_ids),
        "missing_or_failed_records": missing_count,
        "esm2_model": "esm2_t33_650M_UR50D",
        "representation_layer": REP_LAYER,
        "residue_dimension": EMB_DIM,
        "bin_names": BIN_NAMES,
        "bin_positions": BIN_POS,
        "centering": "none; subtract the separately supplied frozen center_mu.npz at inference",
        "device": device,
        "assemble_only": args.assemble_only,
    }
    (args.output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "input_records_selected": len(records),
        "successful_records": len(pooled_output),
        "checkpoint_hits": len(cached_ids),
        "missing_or_failed_records": missing_count,
        "output_directory": str(args.output_dir),
    }, indent=2), flush=True)
    return 2 if missing_count else 0


if __name__ == "__main__":
    sys.exit(main())
