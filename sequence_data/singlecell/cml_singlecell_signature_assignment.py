#!/usr/bin/env python
"""
Prepare CML single-cell-derived colony mutations for SigProfilerAssignment.

Run with:
    conda activate sigprofilerassignment
    python cml_singlecell_signature_assignment.py

This script creates one aggregate VCF per patient-timepoint sample and then runs
COSMIC SBS signature fitting with SigProfilerAssignment. It does not recalculate
the index of dispersion; it only produces signature exposure outputs for review.
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import pandas as pd


DEFAULT_WORKDIR = Path(
    "/Users/kaztak/Library/CloudStorage/Dropbox/innan/Cancer Dispersion Index/"
    "Notes kazuki/DispersionIndexCancer/old/kazuki/singlecell"
)
DEFAULT_CLOCKLIKE_SIGNATURES = ("SBS1", "SBS5", "SBS40", "SBS40a", "SBS40b", "SBS40c")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run SBS signature assignment for CML single-cell patient-timepoint samples."
    )
    parser.add_argument(
        "--workdir",
        type=Path,
        default=DEFAULT_WORKDIR,
        help="Directory containing the mutation/ folder.",
    )
    parser.add_argument(
        "--genome-build",
        default="GRCh38",
        help="Reference genome build used by SigProfilerAssignment.",
    )
    parser.add_argument(
        "--cosmic-version",
        type=float,
        default=3.4,
        help="COSMIC signature version.",
    )
    parser.add_argument(
        "--include-flagged-regions",
        action="store_true",
        help="Include variants with IS_IN_EXCLUDED_REGION=1. Default is to exclude them.",
    )
    parser.add_argument(
        "--prepare-only",
        action="store_true",
        help="Only create aggregate VCF files; do not run SigProfilerAssignment.",
    )
    parser.add_argument(
        "--no-per-mutation-probabilities",
        action="store_true",
        help="Do not export per-mutation probabilities.",
    )
    return parser.parse_args()


def parse_info(info_text: str) -> dict[str, str | bool]:
    parsed: dict[str, str | bool] = {}
    for item in info_text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            parsed[key] = value
        else:
            parsed[item] = True
    return parsed


def genotype_is_present(sample_field: str) -> bool:
    fields = sample_field.split(":")
    return len(fields) >= 3 and fields[2] == "1"


def is_simple_snv(ref: str, alt: str) -> bool:
    bases = {"A", "C", "G", "T"}
    return len(ref) == 1 and len(alt) == 1 and ref in bases and alt in bases


def load_timepoint_colonies(mutation_dir: Path, sample_id: str) -> list[str]:
    tsv_path = mutation_dir / f"{sample_id}.tsv.gz"
    with gzip.open(tsv_path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    if not header or header[0] != "mutation":
        raise ValueError(f"Unexpected header in {tsv_path}: {header[:5]}")
    return header[1:]


def write_patient_timepoint_vcf(
    row: tuple,
    mutation_dir: Path,
    input_vcf_dir: Path,
    exclude_flagged_regions: bool,
) -> dict[str, object]:
    sample_id = row.pid_age
    pid = row.pid
    colonies = load_timepoint_colonies(mutation_dir, sample_id)
    colonies_set = set(colonies)

    source_vcf = mutation_dir / f"{pid}.vcf.gz"
    output_vcf = input_vcf_dir / f"{sample_id}.vcf"

    total_records = 0
    kept_records = 0
    selected_colony_count = 0

    with gzip.open(source_vcf, "rt") as src, output_vcf.open("w") as out:
        selected_indices: list[int] = []

        for line in src:
            if line.startswith("##"):
                out.write(line)
                continue

            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                fixed_header = header[:9]
                source_samples = header[9:]
                selected_indices = [
                    idx
                    for idx, name in enumerate(source_samples, start=9)
                    if name in colonies_set
                ]
                selected_names = [header[idx] for idx in selected_indices]
                missing = sorted(colonies_set.difference(selected_names))
                if missing:
                    raise ValueError(
                        f"{sample_id}: colonies not found in {source_vcf.name}: {missing[:10]}"
                    )
                selected_colony_count = len(selected_names)
                out.write("\t".join(fixed_header + [sample_id]) + "\n")
                continue

            fields = line.rstrip("\n").split("\t")
            total_records += 1
            _, _, _, ref, alt, _, filt, info_text, _ = fields[:9]
            info = parse_info(info_text)

            if filt != "PASS":
                continue
            if info.get("MUT_TYPE") != "SNV":
                continue
            if not is_simple_snv(ref, alt):
                continue
            if exclude_flagged_regions and info.get("IS_IN_EXCLUDED_REGION") == "1":
                continue
            if not any(genotype_is_present(fields[idx]) for idx in selected_indices):
                continue

            # Aggregate patient-timepoint VCF: one synthetic sample column per timepoint.
            out.write("\t".join(fields[:8] + ["GT", "0/1"]) + "\n")
            kept_records += 1

    return {
        "SampleID": sample_id,
        "pid": pid,
        "age": row.age,
        "colonies": selected_colony_count,
        "source_records": total_records,
        "kept_snv_records": kept_records,
        "vcf": str(output_vcf),
    }


def prepare_vcfs(
    workdir: Path,
    include_flagged_regions: bool,
) -> tuple[pd.DataFrame, Path, Path]:
    mutation_dir = workdir / "mutation"
    outdir = workdir / "signature_clocklike"
    input_vcf_dir = outdir / "input_vcf_patient_timepoint"

    outdir.mkdir(exist_ok=True)
    input_vcf_dir.mkdir(exist_ok=True)

    patient_age = pd.read_csv(mutation_dir / "patient_age.tsv", sep="\t")
    summary = pd.DataFrame(
        [
            write_patient_timepoint_vcf(
                row=row,
                mutation_dir=mutation_dir,
                input_vcf_dir=input_vcf_dir,
                exclude_flagged_regions=not include_flagged_regions,
            )
            for row in patient_age.itertuples(index=False)
        ]
    )
    summary.to_csv(outdir / "patient_timepoint_vcf_summary.tsv", sep="\t", index=False)
    return summary, input_vcf_dir, outdir


def run_sigprofiler_assignment(
    input_vcf_dir: Path,
    outdir: Path,
    genome_build: str,
    cosmic_version: float,
    export_probabilities_per_mutation: bool,
) -> Path:
    try:
        from SigProfilerAssignment import Analyzer as Analyze
    except ImportError as exc:
        raise ImportError(
            "SigProfilerAssignment is not importable. "
            "Run this script in the conda environment 'sigprofilerassignment'."
        ) from exc

    sigprofiler_output_dir = outdir / "sigprofilerassignment_output"
    sigprofiler_output_dir.mkdir(exist_ok=True)

    Analyze.cosmic_fit(
        samples=str(input_vcf_dir),
        output=str(sigprofiler_output_dir),
        input_type="vcf",
        context_type="96",
        genome_build=genome_build,
        cosmic_version=cosmic_version,
        exome=False,
        collapse_to_SBS96=True,
        export_probabilities=True,
        export_probabilities_per_mutation=export_probabilities_per_mutation,
        make_plots=True,
        verbose=True,
    )
    return sigprofiler_output_dir


def read_table_auto(path: Path) -> pd.DataFrame:
    if path.suffix == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def looks_like_exposure_table(df: pd.DataFrame) -> bool:
    signature_columns = {
        col for col in df.columns if re.match(r"^SBS\d+[A-Za-z]?$", str(col))
    }
    has_sample_column = bool(
        set(df.columns).intersection({"Samples", "Sample", "sample", "Sample Names"})
    )
    return has_sample_column and len(signature_columns) > 0


def summarize_clocklike_exposure(
    sigprofiler_output_dir: Path,
    outdir: Path,
    clocklike_signatures: tuple[str, ...] = DEFAULT_CLOCKLIKE_SIGNATURES,
) -> Path | None:
    tables = sorted(
        path
        for pattern in ("*.txt", "*.tsv", "*.csv")
        for path in sigprofiler_output_dir.rglob(pattern)
    )

    exposure_candidates: list[tuple[Path, pd.DataFrame]] = []
    for path in tables:
        try:
            df = read_table_auto(path)
        except Exception:
            continue
        if looks_like_exposure_table(df):
            exposure_candidates.append((path, df))

    if not exposure_candidates:
        print("No exposure table detected. Check SigProfilerAssignment output manually.")
        return None

    exposure_path, exposure_df = exposure_candidates[0]
    signature_cols = [
        col for col in exposure_df.columns if re.match(r"^SBS\d+[A-Za-z]?$", str(col))
    ]
    clock_cols = [col for col in signature_cols if col in clocklike_signatures]
    sample_col = next(
        col
        for col in exposure_df.columns
        if col in {"Samples", "Sample", "sample", "Sample Names"}
    )

    summary = exposure_df[[sample_col] + signature_cols].copy()
    summary["clocklike_exposure"] = summary[clock_cols].sum(axis=1) if clock_cols else 0
    summary["total_exposure"] = summary[signature_cols].sum(axis=1)
    summary["clocklike_fraction"] = summary["clocklike_exposure"] / summary[
        "total_exposure"
    ].where(summary["total_exposure"] != 0)
    summary = summary.rename(columns={sample_col: "SampleID"})

    output_path = outdir / "clocklike_signature_exposure_summary.tsv"
    summary.to_csv(output_path, sep="\t", index=False)
    print(f"Used exposure table: {exposure_path}")
    print(f"Wrote clock-like summary: {output_path}")
    return output_path


def main() -> None:
    args = parse_args()
    workdir = args.workdir.expanduser().resolve()

    summary, input_vcf_dir, outdir = prepare_vcfs(
        workdir=workdir,
        include_flagged_regions=args.include_flagged_regions,
    )
    print("Prepared aggregate VCFs:")
    print(summary[["SampleID", "colonies", "kept_snv_records", "vcf"]].to_string(index=False))

    if args.prepare_only:
        print("Stopped after VCF preparation because --prepare-only was set.")
        return

    sigprofiler_output_dir = run_sigprofiler_assignment(
        input_vcf_dir=input_vcf_dir,
        outdir=outdir,
        genome_build=args.genome_build,
        cosmic_version=args.cosmic_version,
        export_probabilities_per_mutation=not args.no_per_mutation_probabilities,
    )
    summarize_clocklike_exposure(sigprofiler_output_dir, outdir)


if __name__ == "__main__":
    main()
