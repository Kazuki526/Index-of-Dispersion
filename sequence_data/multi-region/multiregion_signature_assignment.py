#!/usr/bin/env python
"""
Prepare multi-regional sequencing mutations for SigProfilerAssignment.

The eight studies used in merged_Rplot.ipynb store mutations in different
formats. This script normalizes each study to simple SNVs, writes one aggregate
VCF per index-of-dispersion analysis unit, and runs COSMIC SBS signature fitting.

Run with:
    conda activate sigprofilerassignment
    python multiregion_signature_assignment.py
"""

from __future__ import annotations

import argparse
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


DEFAULT_ROOT = Path(
    "/Users/kaztak/Library/CloudStorage/Dropbox/innan/Cancer Dispersion Index/"
    "Notes kazuki/DispersionIndexCancer/old/kazuki"
)
DEFAULT_CLOCKLIKE_SIGNATURES = ("SBS1", "SBS5", "SBS40", "SBS40a", "SBS40b", "SBS40c")
BASES = {"A", "C", "G", "T"}


@dataclass(frozen=True)
class VariantRecord:
    study: str
    analysis_sample_id: str
    sample_id: str
    analysis_type: str
    chrom: str
    pos: int
    ref: str
    alt: str

    @property
    def mutation_key(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}>{self.alt}"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run SBS signature assignment for multi-regional sequencing studies."
    )
    parser.add_argument("--root", type=Path, default=DEFAULT_ROOT, help="kazuki project root.")
    parser.add_argument(
        "--genome-build",
        default="GRCh37",
        help="Reference genome build used by SigProfilerAssignment.",
    )
    parser.add_argument("--cosmic-version", type=float, default=3.4)
    parser.add_argument(
        "--prepare-only",
        action="store_true",
        help="Only create normalized mutation tables and aggregate VCF files.",
    )
    parser.add_argument(
        "--skip-prepare",
        action="store_true",
        help="Use existing aggregate VCF files and run only SigProfilerAssignment.",
    )
    parser.add_argument(
        "--no-per-mutation-probabilities",
        action="store_true",
        help="Do not export per-mutation probabilities.",
    )
    return parser.parse_args()


def normalize_chrom(value: object) -> str | None:
    if pd.isna(value):
        return None
    text = str(value).strip()
    text = re.sub(r"^chr", "", text, flags=re.IGNORECASE)
    if text in {"23"}:
        return "X"
    if text in {"24"}:
        return "Y"
    if text in {"25", "M", "MT", "chrM", "chrMT"}:
        return None
    if text in {str(i) for i in range(1, 23)} or text in {"X", "Y"}:
        return text
    return None


def is_simple_snv(ref: object, alt: object) -> bool:
    if pd.isna(ref) or pd.isna(alt):
        return False
    ref_text = str(ref).strip().upper()
    alt_text = str(alt).strip().upper()
    return len(ref_text) == 1 and len(alt_text) == 1 and ref_text in BASES and alt_text in BASES


def make_record(
    study: str,
    analysis_sample_id: str,
    sample_id: str,
    analysis_type: str,
    chrom: object,
    pos: object,
    ref: object,
    alt: object,
) -> VariantRecord | None:
    norm_chrom = normalize_chrom(chrom)
    if norm_chrom is None or not is_simple_snv(ref, alt):
        return None
    try:
        norm_pos = int(pos)
    except (TypeError, ValueError):
        return None
    return VariantRecord(
        study=study,
        analysis_sample_id=str(analysis_sample_id),
        sample_id=str(sample_id),
        analysis_type=str(analysis_type),
        chrom=norm_chrom,
        pos=norm_pos,
        ref=str(ref).strip().upper(),
        alt=str(alt).strip().upper(),
    )


def parse_sclc_mutation_id(mutation_id: object) -> tuple[str, int, str, str] | None:
    parts = str(mutation_id).strip().split(":")
    if len(parts) != 4:
        return None
    try:
        return parts[0], int(parts[1]), parts[2], parts[3]
    except ValueError:
        return None


def parse_barry_mutation(mutation: object) -> tuple[str, int, str, str] | None:
    parts = str(mutation).strip().split(";")
    if len(parts) != 3 or ">" not in parts[2]:
        return None
    ref, alt = parts[2].split(">", 1)
    if "," in alt:
        return None
    try:
        return parts[0], int(parts[1]), ref, alt
    except ValueError:
        return None


def load_nsclc(root: Path) -> list[VariantRecord]:
    path = root / "data/lung/NSCLC/Jamal-Hanjani_2017_tabs3.tsv"
    df = pd.read_csv(path, sep="\t", comment="#")
    records = []
    for row in df.itertuples(index=False):
        rec = make_record(
            "NSCLC_JamalHanjani2017",
            row.SampleID,
            row.SampleID,
            "Primary",
            row.chr,
            row.start,
            row.ref,
            row.var,
        )
        if rec:
            records.append(rec)
    return records


def load_sclc(root: Path) -> list[VariantRecord]:
    path = root / "data/lung/SCLC/mutcnv_list.tsv"
    df = pd.read_csv(path, sep="\t", comment="#")
    records = []
    for row in df.itertuples(index=False):
        parsed = parse_sclc_mutation_id(row.mutation_id)
        if parsed is None:
            continue
        chrom, pos, ref, alt = parsed
        patient_id = str(row.sample_id)[:3]
        rec = make_record(
            "SCLC_Zhou2021", patient_id, row.sample_id, "Primary", chrom, pos, ref, alt
        )
        if rec:
            records.append(rec)
    return records


def load_saito(root: Path) -> list[VariantRecord]:
    base = root / "data/colorectal/Saito2018/ccf_data"
    case_list = [
        "case1_8",
        "case2_12",
        "case3_9",
        "case4_5",
        "case5_6",
        "case6_6",
        "case7_6",
        "case8_6",
        "case9_4",
        "ECRC01_5",
        "ECRC03_4",
        "ECRC05_4",
        "ECRC06_5",
        "ECRC08_6",
        "ECRC10_5",
        "ECRC12_7",
        "ECRC13_6",
        "ECRC15_7",
        "ECRC16_4",
    ]
    # Original R calculation adds case3_12 rows to case3_9.
    variant_files = case_list + ["case3_12"]
    records = []
    for case in variant_files:
        path = base / f"{case}_SC_e=0_01_c0=0_5_af=0_05_variants.csv"
        df = pd.read_csv(path)
        analysis_sample_id = case[:5] if case.startswith("case") else case[:6]
        for row in df.itertuples(index=False):
            rec = make_record(
                "CRC_Saito2018",
                analysis_sample_id,
                case,
                "Advanced cancer" if case.startswith("case") else "Pre cancer",
                row.Chromosome,
                row.StartPosition,
                row.RefAllele,
                row.AltAllele,
            )
            if rec:
                records.append(rec)
    return records


def load_siraj(root: Path) -> list[VariantRecord]:
    path = root / "data/colorectal/Siraj2020/mutation_list.txt"
    anno_path = root / "data/colorectal/Siraj2020/patient_list.txt"
    df = pd.read_csv(path, sep="\t")
    anno = pd.read_csv(anno_path, sep="\t")
    excluded = set(anno.loc[anno["T"] == 1, "SampleID"].astype(str))
    records = []
    for row in df.itertuples(index=False):
        sample = str(row.Sample)
        if sample in excluded:
            continue
        analysis_type = str(row.Type)
        analysis_sample_id = f"{sample}_{analysis_type}"
        rec = make_record(
            "CRC_Siraj2020",
            analysis_sample_id,
            row.Tissue,
            analysis_type,
            row.Chr,
            row.Start,
            row.Ref,
            row.Alt,
        )
        if rec:
            records.append(rec)
    return records


def load_barry(root: Path) -> list[VariantRecord]:
    base = root / "data/breast/Barry2018"
    patients = ["2", "3", "4", "5", "6", "7", "9", "10", "11", "14", "16"]
    records = []
    for patient in patients:
        path = base / f"pat{patient}.tsv"
        df = pd.read_csv(path, sep="\t")
        for row in df.itertuples(index=False):
            if getattr(row, "TYPE") != "Substitution":
                continue
            parsed = parse_barry_mutation(getattr(row, "Mutation"))
            if parsed is None:
                continue
            chrom, pos, ref, alt = parsed
            analysis_sample_id = f"pat{patient}"
            rec = make_record(
                "Breast_Barry2018",
                analysis_sample_id,
                analysis_sample_id,
                "Primary",
                chrom,
                pos,
                ref,
                alt,
            )
            if rec:
                records.append(rec)
    return records


def load_caswell(root: Path) -> list[VariantRecord]:
    path = root / "data/breast/Caswell2019/Mutation_data.xlsx"
    samples = ["P6", "ER1", "ER2", "TN1", "P1", "P2", "P3", "P4", "P5"]
    records = []
    for sample in samples:
        df = pd.read_excel(path, sheet_name=f"{sample}_snv")
        for row in df.itertuples(index=False):
            rec = make_record(
                "Breast_CaswellJin2019",
                sample,
                sample,
                "Primary",
                row.chr,
                row.pos,
                row.ref,
                row.alt,
            )
            if rec:
                records.append(rec)
    return records


def load_lin(root: Path) -> list[VariantRecord]:
    path = root / "data/hepatocellular/Lin2017/mutation_list.txt"
    df = pd.read_csv(path, sep="\t")
    records = []
    for row in df.itertuples(index=False):
        sample_id = getattr(row, "_9")  # "sample ID" is not a valid namedtuple field.
        patient_id = str(sample_id)[:7]
        rec = make_record(
            "HCC_Lin2017",
            patient_id,
            sample_id,
            "Primary",
            row.Chr,
            row.Start,
            getattr(row, "_6"),  # "Ref Allele"
            getattr(row, "_8"),  # "Tumor Allele2"
        )
        if rec:
            records.append(rec)
    return records


def load_zhang(root: Path) -> list[VariantRecord]:
    path = root / "data/mesothelioma/Zhang2021/all_tables.xlsx"
    df = pd.read_excel(path, sheet_name="8")
    records = []
    for row in df.itertuples(index=False):
        if str(row.Variant_Type).upper() != "SNP":
            continue
        rec = make_record(
            "Mesothelioma_Zhang2021",
            row.SampleID,
            row.SampleID,
            "Primary",
            row.chr,
            row.start,
            row.ref,
            row.var,
        )
        if rec:
            records.append(rec)
    return records


def load_all_records(root: Path) -> pd.DataFrame:
    loaders = [
        load_nsclc,
        load_sclc,
        load_saito,
        load_siraj,
        load_barry,
        load_caswell,
        load_lin,
        load_zhang,
    ]
    records: list[VariantRecord] = []
    for loader in loaders:
        loaded = loader(root)
        print(f"{loader.__name__}: {len(loaded)} simple SNV records")
        records.extend(loaded)
    df = pd.DataFrame(
        [
            {**record.__dict__, "mutation_key": record.mutation_key}
            for record in records
        ]
    )
    df = df.drop_duplicates(
        ["study", "analysis_sample_id", "chrom", "pos", "ref", "alt"]
    ).reset_index(drop=True)
    return df


def vcf_sort_key(row: pd.Series) -> tuple[int, int, str, str]:
    chrom = row["chrom"]
    chrom_order = {"X": 23, "Y": 24}
    order = chrom_order[chrom] if chrom in chrom_order else int(chrom)
    return (order, int(row["pos"]), row["ref"], row["alt"])


def write_vcfs(variants: pd.DataFrame, input_vcf_dir: Path) -> pd.DataFrame:
    input_vcf_dir.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for (study, sample_id), group in variants.groupby(["study", "analysis_sample_id"], sort=True):
        safe_sample_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample_id)
        safe_study = re.sub(r"[^A-Za-z0-9_.-]+", "_", study)
        vcf_sample_id = f"{safe_study}__{safe_sample_id}"
        output_path = input_vcf_dir / f"{vcf_sample_id}.vcf"

        group = group.copy()
        group["_sort"] = group.apply(vcf_sort_key, axis=1)
        group = group.sort_values("_sort")
        with output_path.open("w") as out:
            out.write("##fileformat=VCFv4.2\n")
            out.write("##source=multiregion_signature_assignment.py\n")
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
            out.write(f"{vcf_sample_id}\n")
            for row in group.itertuples(index=False):
                out.write(
                    f"{row.chrom}\t{int(row.pos)}\t.\t{row.ref}\t{row.alt}\t.\tPASS\t"
                    f"STUDY={study};ANALYSIS_SAMPLE={sample_id}\tGT\t0/1\n"
                )
        summary_rows.append(
            {
                "Study": study,
                "AnalysisSampleID": sample_id,
                "VCFSampleID": vcf_sample_id,
                "SNVCount": len(group),
                "VCF": str(output_path),
            }
        )
    return pd.DataFrame(summary_rows)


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
    sigprofiler_output_dir.mkdir(parents=True, exist_ok=True)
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
    summary = summary.rename(columns={sample_col: "VCFSampleID"})
    summary = summary.merge(
        pd.read_csv(outdir / "multiregion_vcf_summary.tsv", sep="\t"),
        on="VCFSampleID",
        how="left",
    )

    output_path = outdir / "clocklike_signature_exposure_summary.tsv"
    summary.to_csv(output_path, sep="\t", index=False)
    print(f"Used exposure table: {exposure_path}")
    print(f"Wrote clock-like summary: {output_path}")
    return output_path


def main() -> None:
    args = parse_args()
    root = args.root.expanduser().resolve()
    outdir = root / "merged/signature_clocklike_multiregion"
    input_vcf_dir = outdir / "input_vcf_by_analysis_sample"
    outdir.mkdir(parents=True, exist_ok=True)

    if args.skip_prepare:
        summary_path = outdir / "multiregion_vcf_summary.tsv"
        if not summary_path.exists() or not input_vcf_dir.exists():
            raise FileNotFoundError(
                "--skip-prepare was set, but prepared VCF outputs were not found."
            )
        summary = pd.read_csv(summary_path, sep="\t")
        print("Using existing aggregate VCFs:")
        print(summary.groupby("Study")["SNVCount"].agg(["count", "sum", "min", "max"]).to_string())
    else:
        variants = load_all_records(root)
        variants.to_csv(outdir / "multiregion_normalized_snv.tsv", sep="\t", index=False)
        summary = write_vcfs(variants, input_vcf_dir)
        summary.to_csv(outdir / "multiregion_vcf_summary.tsv", sep="\t", index=False)
        print("\nPrepared aggregate VCFs:")
        print(summary.groupby("Study")["SNVCount"].agg(["count", "sum", "min", "max"]).to_string())
        print(f"\nWrote normalized SNV table: {outdir / 'multiregion_normalized_snv.tsv'}")
        print(f"Wrote VCF summary: {outdir / 'multiregion_vcf_summary.tsv'}")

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
