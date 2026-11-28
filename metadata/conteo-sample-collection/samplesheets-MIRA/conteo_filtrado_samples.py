#!/usr/bin/env python3
"""
conteo_filtrado_samples.py
--------------------------
Scratch script to quantify how many samples from the MIRA samplesheets
(.xlsx and .csv files) made it into flu_filtrado.csv.

Standardization logic aligns with code/build_inputs/build_gisaid_input_from_mira.py:
  - Standardizes numbered Flu codes to 4 digits: Flu-0008, Flu-0742, etc.
  - Handles variations like Flu403, Flu-403, Flu-0403, flu403 -> Flu-0403
  - Excludes negative/positive/extraction controls (CN, CP, FluCN, Cneg, etc.)
"""

import argparse
import glob
import os
import re
import sys
from collections import defaultdict
import pandas as pd


def normalize_sample_id(text):
    """
    Standardize sample IDs to 'Flu-XXXX' (4-digit zero-padded) or 'Flu-EPI_ISL_XXXX'.
    Based on normalization in code/build_inputs/build_gisaid_input_from_mira.py,
    extended to handle unhyphenated sheet variations (e.g., Flu403 -> Flu-0403).
    """
    if pd.isna(text):
        return None
    s = str(text).strip()
    if not s or s.lower() in {"nan", "none", "", "null"}:
        return None

    # Numbered IDs: Flu-0743, Flu743, Flu-743, Flu-0059-R01...
    match_num = re.search(r"Flu[-_]?0*(\d+)", s, re.IGNORECASE)
    if match_num:
        return f"Flu-{int(match_num.group(1)):04d}"

    # GISAID-keyed IDs: Flu-EPI_ISL_17973443
    match_gisaid = re.search(r"(Flu-?EPI_ISL_\d+)", s, re.IGNORECASE)
    if match_gisaid:
        return match_gisaid.group(1)

    return None


def is_control_or_blank(text):
    """Check if the entry is a known control or non-sample."""
    if pd.isna(text):
        return True
    s = str(text).strip()
    if not s or s.lower() in {"nan", "none", "", "null"}:
        return True
    ctrl_patterns = [
        r"^C[NP]",
        r"^C-",
        r"control",
        r"negativo",
        r"flucn",
        r"cextraccion",
        r"cneg",
        r"agua",
        r"heces",
        r"sully",
    ]
    for pattern in ctrl_patterns:
        if re.search(pattern, s, re.IGNORECASE):
            return True
    return False


def find_sample_col(columns):
    """Identify sample id column name."""
    candidates = ["sample id", "sample_id", "código usfq", "codigo usfq", "sample"]
    lower_map = {c.lower().strip(): c for c in columns}
    for cand in candidates:
        if cand in lower_map:
            return lower_map[cand]
    for col in columns:
        if "sample" in col.lower() or "código" in col.lower() or "codigo" in col.lower():
            return col
    return columns[0]


def resolve_flu_filtrado_path(given_path):
    """Locate flu_filtrado.csv if not provided or relative."""
    if given_path and os.path.exists(given_path):
        return os.path.abspath(given_path)
    candidates = [
        "../../flu_filtrado.csv",
        "../flu_filtrado.csv",
        "flu_filtrado.csv",
        "metadata/flu_filtrado.csv",
        "../../../metadata/flu_filtrado.csv",
    ]
    for c in candidates:
        if os.path.exists(c):
            return os.path.abspath(c)
    return None


def main():
    parser = argparse.ArgumentParser(
        description="Calculate percentage of samplesheet samples that passed to flu_filtrado.csv"
    )
    parser.add_argument(
        "--samplesheets-dir",
        "-d",
        default=".",
        help="Directory containing samplesheet .xlsx and .csv files (default: current directory)",
    )
    parser.add_argument(
        "--flu-filtrado",
        "-f",
        default=None,
        help="Path to flu_filtrado.csv (default: auto-detected)",
    )
    parser.add_argument(
        "--out-tsv",
        "-o",
        default=None,
        help="Optional path to output detailed per-sample TSV table",
    )
    parser.add_argument(
        "--verbose",
        "-v",
        action="store_true",
        help="Print full list of samples that did not pass to flu_filtrado",
    )

    args = parser.parse_args()

    # 1. Resolve flu_filtrado.csv
    filtrado_path = resolve_flu_filtrado_path(args.flu_filtrado)
    if not filtrado_path:
        sys.exit("Error: Could not locate flu_filtrado.csv. Please specify with --flu-filtrado.")

    print("=" * 80)
    print("ANÁLISIS DE MUESTRAS: SAMPLESHEETS MIRA vs FLU_FILTRADO")
    print("=" * 80)
    print(f"Directorio de samplesheets: {os.path.abspath(args.samplesheets_dir)}")
    print(f"Archivo flu_filtrado.csv:   {filtrado_path}")

    # 2. Load flu_filtrado.csv
    df_filtrado = pd.read_csv(filtrado_path, dtype=str)
    filtrado_col = find_sample_col(df_filtrado.columns)
    filtrado_samples = set()
    for val in df_filtrado[filtrado_col].dropna():
        norm = normalize_sample_id(val)
        if norm:
            filtrado_samples.add(norm)
    print(f"Muestras únicas en flu_filtrado.csv: {len(filtrado_samples)}")

    # 3. Read samplesheets (.xlsx and .csv)
    files = sorted(
        glob.glob(os.path.join(args.samplesheets_dir, "*.xlsx"))
        + glob.glob(os.path.join(args.samplesheets_dir, "*.csv"))
    )
    # Ignore any output files if they exist in dir
    files = [
        f for f in files
        if not os.path.basename(f).startswith("resumen_")
        and not os.path.basename(f).startswith("conteo_")
    ]

    if not files:
        sys.exit(f"No se encontraron archivos .xlsx o .csv en {args.samplesheets_dir}")

    total_raw_rows = 0
    total_control_rows = 0
    total_sample_rows = 0

    file_stats = []
    sample_to_runs = defaultdict(list)
    sample_to_raw = defaultdict(set)
    controls_found = []

    for filepath in files:
        fname = os.path.basename(filepath)
        try:
            if filepath.endswith(".xlsx"):
                df = pd.read_excel(filepath)
            else:
                df = pd.read_csv(filepath)
        except Exception as err:
            print(f"Advertencia: no se pudo leer {fname}: {err}")
            continue

        sample_col = find_sample_col(df.columns)
        n_rows = len(df)
        total_raw_rows += n_rows

        file_samples = set()
        file_controls = 0

        for _, row in df.iterrows():
            raw_val = row[sample_col]
            if pd.isna(raw_val) or str(raw_val).strip() == "":
                continue
            raw_str = str(raw_val).strip()
            norm = normalize_sample_id(raw_str)

            if norm:
                total_sample_rows += 1
                file_samples.add(norm)
                sample_to_runs[norm].append(fname)
                sample_to_raw[norm].add(raw_str)
            else:
                total_control_rows += 1
                file_controls += 1
                controls_found.append((fname, raw_str))

        passed_in_file = file_samples.intersection(filtrado_samples)
        pct_file = (len(passed_in_file) / len(file_samples) * 100) if file_samples else 0.0

        file_stats.append({
            "file": fname,
            "rows": n_rows,
            "controls": file_controls,
            "samples": len(file_samples),
            "passed": len(passed_in_file),
            "pct": pct_file,
        })

    unique_sheet_samples = set(sample_to_runs.keys())
    passed_samples = unique_sheet_samples.intersection(filtrado_samples)
    not_passed_samples = unique_sheet_samples - filtrado_samples
    filtrado_not_in_sheets = filtrado_samples - unique_sheet_samples

    pct_passed_unique = (len(passed_samples) / len(unique_sheet_samples) * 100) if unique_sheet_samples else 0.0

    # 4. Summary Output
    print("\n" + "-" * 80)
    print("RESUMEN GLOBAL")
    print("-" * 80)
    n_xlsx = sum(1 for f in files if f.endswith(".xlsx"))
    n_csv = sum(1 for f in files if f.endswith(".csv"))
    print(f"Total de archivos samplesheet analizados:     {len(files)} ({n_xlsx} .xlsx, {n_csv} .csv)")
    print(f"Total de filas leídas en samplesheets:       {total_raw_rows}")
    print(f"Filas correspondientes a controles/blancos:   {total_control_rows}")
    print(f"Filas correspondientes a muestras de flu:     {total_sample_rows}")
    print(f"Muestras de flu ÚNICAS en samplesheets:       {len(unique_sheet_samples)}")
    print(f"Muestras que PASARON a flu_filtrado.csv:      {len(passed_samples)}")
    print(f"Muestras que NO pasaron a flu_filtrado.csv:   {len(not_passed_samples)}")
    print(f"PORCENTAJE DE MUESTRAS QUE PASARON:          {pct_passed_unique:.2f}%")
    print(f"Muestras de flu_filtrado no en samplesheets:  {len(filtrado_not_in_sheets)}")
    print("-" * 80)

    # 5. Per-File Breakdown
    print("\nDETALLE POR ARCHIVO DE SAMPLESHEET:")
    header_fmt = f"{'Archivo':<45} | {'Filas':<5} | {'Ctrl':<4} | {'Muestras':<8} | {'Pasaron':<7} | {'%':<6}"
    print(header_fmt)
    print("-" * len(header_fmt))
    for st in file_stats:
        print(f"{st['file']:<45} | {st['rows']:<5} | {st['controls']:<4} | {st['samples']:<8} | {st['passed']:<7} | {st['pct']:>5.1f}%")
    print("-" * len(header_fmt))

    # 6. Detailed per-sample export
    if args.out_tsv:
        out_rows = []
        for s in sorted(unique_sheet_samples):
            status = "PASO" if s in passed_samples else "NO_PASO"
            unique_runs = sorted(set(sample_to_runs[s]))
            out_rows.append({
                "sample_standardized": s,
                "status_in_flu_filtrado": status,
                "num_unique_runs": len(unique_runs),
                "total_occurrences": len(sample_to_runs[s]),
                "runs": "; ".join(unique_runs),
                "raw_sample_names": "; ".join(sorted(sample_to_raw[s])),
            })
        df_out = pd.DataFrame(out_rows)
        df_out.to_csv(args.out_tsv, sep="\t", index=False)
        print(f"\n[OK] Reporte detallado por muestra exportado a: {args.out_tsv}")

    if args.verbose:
        print("\n" + "=" * 80)
        print(f"MUESTRAS QUE NO PASARON ({len(not_passed_samples)}):")
        print("=" * 80)
        for s in sorted(not_passed_samples):
            runs = ", ".join(sorted(set(sample_to_runs[s])))
            raws = ", ".join(sorted(sample_to_raw[s]))
            print(f"  {s:<12} (Raw: {raws:<25}) -> Runs: {runs}")

    return 0


if __name__ == "__main__":
    main()
