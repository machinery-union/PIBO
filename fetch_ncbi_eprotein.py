#!/usr/bin/env python3
"""Retrieve PIBO E-protein sequences from their existing NCBI source records.

The input is the accession-level Supplementary Data manifest. Direct Protein
records are downloaded as FASTA, normalized Protein records are sliced using
the 1-based inclusive [E:start-end] tag in original_fasta_id, and Nucleotide
records are downloaded as GenBank flat files so that an explicitly annotated
E-protein CDS or mat_peptide can be extracted.

Expected boundaries of the PIBO manifest:
  * literature_derived_variant: skipped; the parent record is not the variant.
  * suppressed_source_record: skipped without an NCBI request.
  * ambiguous nucleotide translations are retained as X and counted in the
    report; they are not silently resolved to a guessed amino acid.

Successful source responses are cached as JSONL for resumable retrieval. The
script writes e_proteins.fasta, retrieval_report.csv, retrieval_summary.json,
and source_cache.jsonl. No new experimental sequence is generated and no
sequence value is printed to the terminal.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import sys
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import requests
from Bio import SeqIO

EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
VERSION_RE = re.compile(r"\.[0-9]+$")
E_RANGE_RE = re.compile(r"\[E:(\d+)-(\d+)\]$")
EXPECTED_SKIPS = {"literature_derived_variant", "suppressed_source_record"}
SUPPORTED = {
    "direct_protein_record",
    "normalized_protein_record",
    "E_extracted_from_nucleotide_record",
}
E_PRODUCTS = {
    "e protein",
    "protein e",
    "envelope protein",
    "envelope protein e",
    "envelope e protein",
    "envelope glycoprotein e",
}


def normalized_accession(value: str) -> str:
    return VERSION_RE.sub("", value.strip().upper())


def cache_key(db: str, fmt: str, accession: str) -> tuple[str, str, str]:
    return db, fmt, accession.strip().upper()


def load_cache(path: Path) -> dict[tuple[str, str, str], str]:
    cache: dict[tuple[str, str, str], str] = {}
    if not path.exists():
        return cache
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                item = json.loads(line)
                key = cache_key(item["db"], item["format"], item["accession"])
                if item.get("text"):
                    cache[key] = item["text"]
            except (json.JSONDecodeError, KeyError, TypeError) as exc:
                raise ValueError(f"Invalid cache entry at line {line_number}: {exc}") from exc
    return cache


def append_cache(handle, db: str, fmt: str, accession: str, text: str) -> None:
    item = {"db": db, "format": fmt, "accession": accession.upper(), "text": text}
    handle.write(json.dumps(item) + "\n")
    handle.flush()


def record_candidates(record) -> tuple[set[str], set[str]]:
    raw = {record.id.strip().upper(), record.name.strip().upper()}
    for value in list(raw):
        raw.update(part.strip().upper() for part in value.split("|") if part.strip())
    return raw, {normalized_accession(value) for value in raw if value}


def record_matches(accession: str, raw: set[str], normalized: set[str]) -> bool:
    accession = accession.strip().upper()
    if "." in accession:
        return accession in raw
    return normalized_accession(accession) in normalized


def serialize_record(record, fmt: str) -> str:
    output = io.StringIO()
    SeqIO.write(record, output, fmt)
    return output.getvalue()


class NcbiFetcher:
    def __init__(self, args, cache_path: Path):
        self.args = args
        self.cache_path = cache_path
        self.cache = load_cache(cache_path)
        self.errors: dict[tuple[str, str, str], str] = {}
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": "PIBO-E-protein-retrieval/1.0"})
        self.last_request = 0.0
        self.request_count = 0

    def request(self, db: str, fmt: str, accessions: list[str]) -> str:
        rettype = "fasta" if fmt == "fasta" else "gb"
        payload = {
            "db": db,
            "id": ",".join(accessions),
            "rettype": rettype,
            "retmode": "text",
            "tool": "pibo_eprotein_retrieval",
        }
        email = os.environ.get("NCBI_EMAIL", "").strip()
        api_key = os.environ.get("NCBI_API_KEY", "").strip()
        if email:
            payload["email"] = email
        if api_key:
            payload["api_key"] = api_key

        last_error = "unknown_error"
        for attempt in range(self.args.retries + 1):
            wait = self.args.delay - (time.monotonic() - self.last_request)
            if wait > 0:
                time.sleep(wait)
            try:
                response = self.session.post(
                    EFETCH_URL, data=payload, timeout=self.args.timeout
                )
                self.last_request = time.monotonic()
                self.request_count += 1
                if response.status_code == 200 and response.text.strip():
                    return response.text
                last_error = f"http_{response.status_code}"
                if response.status_code == 429 and "Retry-After" in response.headers:
                    time.sleep(min(float(response.headers["Retry-After"]), 60.0))
                elif response.status_code not in {429, 500, 502, 503, 504}:
                    break
            except (requests.RequestException, ValueError) as exc:
                self.last_request = time.monotonic()
                self.request_count += 1
                last_error = type(exc).__name__
            if attempt < self.args.retries:
                time.sleep(min(2 ** attempt, 30))
        raise RuntimeError(last_error)

    def retrieve_chunk(
        self,
        db: str,
        fmt: str,
        accessions: list[str],
        cache_handle,
    ) -> None:
        pending = [a for a in accessions if cache_key(db, fmt, a) not in self.cache]
        if not pending:
            return
        try:
            text = self.request(db, fmt, pending)
            records = list(SeqIO.parse(io.StringIO(text), fmt))
            if not records:
                raise ValueError("no_parseable_records")
        except (RuntimeError, ValueError, TypeError) as exc:
            if len(pending) > 1:
                midpoint = len(pending) // 2
                self.retrieve_chunk(db, fmt, pending[:midpoint], cache_handle)
                self.retrieve_chunk(db, fmt, pending[midpoint:], cache_handle)
            else:
                self.errors[cache_key(db, fmt, pending[0])] = str(exc)
            return

        matched: set[str] = set()
        for accession in pending:
            hits = []
            for record in records:
                raw, normalized = record_candidates(record)
                if record_matches(accession, raw, normalized):
                    hits.append(record)
            if len(hits) == 1:
                key = cache_key(db, fmt, accession)
                serialized = serialize_record(hits[0], fmt)
                self.cache[key] = serialized
                append_cache(cache_handle, db, fmt, accession, serialized)
                matched.add(accession)

        missing = [a for a in pending if a not in matched]
        for accession in missing:
            key = cache_key(db, fmt, accession)
            if len(pending) > 1:
                self.retrieve_chunk(db, fmt, [accession], cache_handle)
            else:
                self.errors[key] = "accession_not_unambiguously_returned"

    def retrieve(self, jobs: dict[tuple[str, str], list[str]]) -> None:
        if self.args.offline:
            return
        with self.cache_path.open("a", encoding="utf-8") as cache_handle:
            for (db, fmt), accessions in sorted(jobs.items()):
                unique = sorted(set(accessions))
                for start in range(0, len(unique), self.args.batch_size):
                    chunk = unique[start:start + self.args.batch_size]
                    self.retrieve_chunk(db, fmt, chunk, cache_handle)
                    print(
                        f"[fetch] db={db} format={fmt} "
                        f"processed={min(start + len(chunk), len(unique))}/{len(unique)}",
                        flush=True,
                    )


def source_accession(row: dict[str, str]) -> str:
    return (row.get("accession_version") or row["normalized_accession"]).strip()


def source_job(row: dict[str, str]) -> tuple[str, str]:
    category = row["source_category"]
    if category in {"direct_protein_record", "normalized_protein_record"}:
        return "protein", "fasta"
    if category == "E_extracted_from_nucleotide_record":
        return "nuccore", "genbank"
    raise ValueError(f"No source-retrieval job for category: {category}")


def is_e_product(feature) -> bool:
    products = feature.qualifiers.get("product", [])
    return any(product.strip().lower() in E_PRODUCTS for product in products)


def translate_feature(record, feature) -> str:
    translations = feature.qualifiers.get("translation", [])
    if feature.type == "CDS" and translations:
        sequence = "".join("".join(translations).split()).upper()
    else:
        sequence = str(feature.extract(record.seq).translate(table=1)).upper()
    if sequence.endswith("*"):
        sequence = sequence[:-1]
    if "*" in sequence:
        raise ValueError("internal_stop_codon_in_annotated_E_translation")
    return sequence


def extract_sequence(row: dict[str, str], text: str, fmt: str) -> tuple[str, str]:
    record = SeqIO.read(io.StringIO(text), fmt)
    category = row["source_category"]
    if category == "direct_protein_record":
        return str(record.seq).upper(), "direct_protein_fasta"
    if category == "normalized_protein_record":
        match = E_RANGE_RE.search(row["original_fasta_id"])
        if not match:
            raise ValueError("missing_E_range_in_original_fasta_id")
        start, end = (int(value) for value in match.groups())
        if start < 1 or end < start or end > len(record.seq):
            raise ValueError("E_range_outside_source_protein")
        return str(record.seq)[start - 1:end].upper(), "protein_E_range"

    annotated = [
        feature for feature in record.features
        if feature.type == "mat_peptide" and is_e_product(feature)
    ]
    if not annotated:
        annotated = [
            feature for feature in record.features
            if feature.type == "CDS" and is_e_product(feature)
        ]
    if not annotated:
        raise ValueError("no_explicitly_annotated_E_CDS_or_mat_peptide")
    candidates = [translate_feature(record, feature) for feature in annotated]
    if len(set(candidates)) != 1:
        raise ValueError("multiple_distinct_annotated_E_translations")
    return candidates[0], f"nuccore_{annotated[0].type}"


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        for identifier, sequence in records:
            handle.write(f">{identifier}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")
    temporary.replace(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--delay", type=float, default=0.34,
                        help="Minimum seconds between NCBI requests (default: 0.34).")
    parser.add_argument("--timeout", type=float, default=120.0)
    parser.add_argument("--retries", type=int, default=4)
    parser.add_argument("--max-records", type=int,
                        help="Process only the first N eligible manifest rows (for testing).")
    parser.add_argument("--offline", action="store_true",
                        help="Use source_cache.jsonl only; make no network requests.")
    args = parser.parse_args()
    if args.batch_size < 1 or args.retries < 0 or args.delay < 0:
        parser.error("batch-size must be >=1; retries and delay must be non-negative")
    if args.max_records is not None and args.max_records < 1:
        parser.error("--max-records must be >=1")

    with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or "source_category" not in reader.fieldnames:
            parser.error("The revised manifest with a source_category column is required.")
        required = {
            "original_fasta_id", "normalized_accession", "accession_version",
            "ncbi_database", "source_category", "ncbi_record_status",
        }
        missing_columns = required - set(reader.fieldnames)
        if missing_columns:
            parser.error(f"Manifest columns missing: {sorted(missing_columns)}")
        rows = list(reader)

    eligible = [row for row in rows if row["source_category"] not in EXPECTED_SKIPS]
    if args.max_records is not None:
        eligible = eligible[:args.max_records]
    selected_ids = {row["original_fasta_id"] for row in eligible}
    selected = [
        row for row in rows
        if row["original_fasta_id"] in selected_ids or row["source_category"] in EXPECTED_SKIPS
    ]

    args.output_dir.mkdir(parents=True, exist_ok=True)
    cache_path = args.output_dir / "source_cache.jsonl"
    fetcher = NcbiFetcher(args, cache_path)
    jobs: dict[tuple[str, str], list[str]] = {}
    for row in eligible:
        if row["source_category"] not in SUPPORTED:
            continue
        db, fmt = source_job(row)
        if row["ncbi_database"] != db:
            fetcher.errors[cache_key(db, fmt, source_accession(row))] = "manifest_database_mismatch"
            continue
        jobs.setdefault((db, fmt), []).append(source_accession(row))
    fetcher.retrieve(jobs)

    fasta_records: list[tuple[str, str]] = []
    report_rows: list[dict[str, object]] = []
    failure_count = 0
    for row in selected:
        category = row["source_category"]
        identifier = row["original_fasta_id"]
        report = {
            "original_fasta_id": identifier,
            "source_category": category,
            "source_accession": source_accession(row),
            "status": "",
            "extraction_method": "",
            "n_residues": 0,
            "n_X_residues": 0,
            "detail": "",
        }
        if category in EXPECTED_SKIPS:
            report["status"] = "expected_skip"
            report["detail"] = (
                "literature variant requires curated changes; parent is not substituted"
                if category == "literature_derived_variant"
                else "suppressed source record; no NCBI request made"
            )
            report_rows.append(report)
            continue
        if category not in SUPPORTED:
            report["status"] = "failed"
            report["detail"] = "unsupported_source_category"
            failure_count += 1
            report_rows.append(report)
            continue

        db, fmt = source_job(row)
        accession = source_accession(row)
        key = cache_key(db, fmt, accession)
        try:
            if key not in fetcher.cache:
                reason = fetcher.errors.get(key, "not_in_offline_cache" if args.offline else "not_retrieved")
                raise ValueError(reason)
            sequence, method = extract_sequence(row, fetcher.cache[key], fmt)
            if not sequence:
                raise ValueError("empty_E_sequence")
            fasta_records.append((identifier, sequence))
            report.update({
                "status": "retrieved",
                "extraction_method": method,
                "n_residues": len(sequence),
                "n_X_residues": sequence.count("X"),
            })
        except (ValueError, KeyError) as exc:
            report["status"] = "failed"
            report["detail"] = str(exc)
            failure_count += 1
        report_rows.append(report)

    write_fasta(args.output_dir / "e_proteins.fasta", fasta_records)
    report_path = args.output_dir / "retrieval_report.csv"
    with report_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(report_rows[0]))
        writer.writeheader()
        writer.writerows(report_rows)

    status_counts = Counter(row["status"] for row in report_rows)
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "manifest_rows": len(rows),
        "eligible_rows_selected": len(eligible),
        "fasta_records_written": len(fasta_records),
        "status_counts": dict(status_counts),
        "expected_skip_counts": dict(Counter(
            row["source_category"] for row in report_rows if row["status"] == "expected_skip"
        )),
        "unexpected_failures": failure_count,
        "offline": args.offline,
        "ncbi_requests_this_run": fetcher.request_count,
        "cache_entries_available": len(fetcher.cache),
        "note": "Expected skips are not reconstructed; retrieved records with X residues remain ambiguous.",
    }
    (args.output_dir / "retrieval_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2), flush=True)
    return 2 if failure_count else 0


if __name__ == "__main__":
    sys.exit(main())
