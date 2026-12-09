#!/usr/bin/env python3
"""Run SuSiEx (https://github.com/getian107/SuSiEx) for one locus: a joint
cross-ancestry fine-mapping call combining every population's standardized
sumstats.tsv (SNP CHR BP A1 A2 P BETA SE) + refpanel.{bed,bim,fam} into a
single SuSiEx invocation, then parse its raw .cs output into a
susiex_credible_set.tsv (SNP, CHR, BP, CS, PIP).

Adapted from the working, previously-validated integration in the sibling
project 4FinemapSnake (scripts/run_susiex.py) -- same column-index
convention, same .cs parsing logic (confirmed against a real successful
SuSiEx run there, see rules/07b_SUSIEX_README.md in that repo).
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

# extract_locus_sumstats.py always writes: SNP  CHR  BP  A1  A2  P  BETA  SE
_SNP_COL, _CHR_COL, _BP_COL, _A1_COL, _A2_COL, _P_COL, _BETA_COL, _SE_COL = 1, 2, 3, 4, 5, 6, 7, 8


def _mkdir_for(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)


def _bool_flag(value: str) -> str:
    return "True" if str(value).strip().lower() in {"1", "true", "yes", "y", "on"} else "False"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--locus", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--populations", required=True, help="Comma-separated population names, e.g. hisp,eur,eas")
    ap.add_argument("--ancestries", required=True, help="Comma-separated ancestry labels, same order as --populations")
    ap.add_argument("--n-gwas", required=True, help="Comma-separated sample sizes, same order as --populations")
    ap.add_argument("--sst-files", required=True, help="Comma-separated sumstats.tsv paths, same order as --populations")
    ap.add_argument("--ref-files", required=True, help="Comma-separated refpanel plink-prefix paths, same order as --populations")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--diag-json", required=True)
    ap.add_argument("--done-file", required=True)
    ap.add_argument("--n-sig", type=int, default=10)
    ap.add_argument("--level", type=float, default=0.95)
    ap.add_argument("--maf", type=float, default=0.005)
    ap.add_argument("--pval-thresh", type=float, default=1e-5)
    ap.add_argument("--keep-ambig", default="False")
    ap.add_argument("--mult-step", default="True")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--susiex-bin", required=True)
    ap.add_argument("--plink-bin", required=True)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_tsv = Path(args.out_tsv)
    diag_json = Path(args.diag_json)
    done_file = Path(args.done_file)
    for p in (out_tsv, diag_json, done_file):
        _mkdir_for(p)
    out_dir.mkdir(parents=True, exist_ok=True)

    susiex_bin = Path(args.susiex_bin)
    plink_bin = Path(args.plink_bin)
    if not susiex_bin.is_file():
        raise FileNotFoundError(f"SuSiEx binary not found: {susiex_bin}")
    if not plink_bin.is_file():
        raise FileNotFoundError(f"plink binary for SuSiEx not found: {plink_bin}")

    populations = args.populations.split(",")
    ancestries = args.ancestries.split(",")
    n_gwas = args.n_gwas.split(",")
    sst_files = args.sst_files.split(",")
    ref_files = args.ref_files.split(",")
    n_pop = len(populations)
    if not (len(ancestries) == len(n_gwas) == len(sst_files) == len(ref_files) == n_pop):
        raise ValueError(
            f"Mismatched population counts: populations={n_pop}, ancestries={len(ancestries)}, "
            f"n_gwas={len(n_gwas)}, sst_files={len(sst_files)}, ref_files={len(ref_files)}"
        )

    ld_cache_dir = out_dir / "ld_cache"
    ld_cache_dir.mkdir(parents=True, exist_ok=True)
    ld_files = [str(ld_cache_dir / anc) for anc in ancestries]

    out_name = "susiex"
    col = lambda idx: ",".join([str(idx)] * n_pop)  # noqa: E731 -- same standardized column layout for every population

    cmd = [
        str(susiex_bin),
        f"--sst_file={','.join(sst_files)}",
        f"--n_gwas={','.join(n_gwas)}",
        f"--ref_file={','.join(ref_files)}",
        f"--ld_file={','.join(ld_files)}",
        f"--out_dir={out_dir}",
        f"--out_name={out_name}",
        f"--chr={args.chrom}",
        f"--bp={args.start},{args.end}",
        f"--snp_col={col(_SNP_COL)}",
        f"--chr_col={col(_CHR_COL)}",
        f"--bp_col={col(_BP_COL)}",
        f"--a1_col={col(_A1_COL)}",
        f"--a2_col={col(_A2_COL)}",
        f"--eff_col={col(_BETA_COL)}",
        f"--se_col={col(_SE_COL)}",
        f"--pval_col={col(_P_COL)}",
        f"--level={args.level}",
        f"--pval_thresh={args.pval_thresh}",
        f"--maf={args.maf}",
        f"--n_sig={args.n_sig}",
        f"--plink={plink_bin}",
        f"--mult-step={_bool_flag(args.mult_step)}",
        f"--keep-ambig={_bool_flag(args.keep_ambig)}",
        f"--threads={args.threads}",
    ]

    print(f"[run_susiex] locus={args.locus} populations={populations} ancestries={ancestries}", flush=True)
    print("[run_susiex] command:", " ".join(cmd), flush=True)
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout, flush=True)
    if result.stderr:
        print(result.stderr, file=sys.stderr, flush=True)

    diag = {
        "locus": args.locus,
        "populations": populations,
        "ancestries": ancestries,
        "n_gwas": [int(x) for x in n_gwas],
        "chr": args.chrom,
        "bp_start": args.start,
        "bp_end": args.end,
        "command": cmd,
        "returncode": result.returncode,
        "out_dir": str(out_dir),
    }

    if result.returncode != 0:
        diag["error"] = "SuSiEx exited non-zero"
        with diag_json.open("w", encoding="utf-8") as fh:
            json.dump(diag, fh, indent=2)
        raise RuntimeError(f"SuSiEx failed (exit {result.returncode}) for locus {args.locus}; see {diag_json}")

    cs_path = out_dir / f"{out_name}.cs"
    summary_path = out_dir / f"{out_name}.summary"
    snp_path = out_dir / f"{out_name}.snp"
    diag["raw_outputs"] = {
        "cs": str(cs_path) if cs_path.exists() else None,
        "summary": str(summary_path) if summary_path.exists() else None,
        "snp": str(snp_path) if snp_path.exists() else None,
    }

    if not cs_path.exists():
        diag["n_credible_set_snps"] = 0
        diag["note"] = "No .cs file produced (no credible set found at this locus, or SuSiEx produced no output)."
        pd.DataFrame(columns=["SNP", "CHR", "BP", "CS", "PIP"]).to_csv(out_tsv, sep="\t", index=False)
        with diag_json.open("w", encoding="utf-8") as fh:
            json.dump(diag, fh, indent=2)
        done_file.write_text("ok\n", encoding="utf-8")
        print(f"[run_susiex] no .cs output at {cs_path}; wrote empty {out_tsv}", flush=True)
        return

    cs_df = pd.read_csv(cs_path, sep=r"\s+", engine="python")

    # When no credible set is found at all (e.g. a very narrow, single-SNP-
    # derived locus window with no real signal), SuSiEx writes a .cs file
    # whose entire content is the literal string "NULL" rather than leaving
    # the file empty or absent -- pandas reads that as one column named
    # "NULL". Treat it the same as "no .cs file": not an error.
    if list(cs_df.columns) == ["NULL"] or (cs_df.shape[1] == 1 and str(cs_df.columns[0]).strip().upper() == "NULL"):
        diag["n_credible_set_snps"] = 0
        diag["note"] = "SuSiEx wrote a placeholder 'NULL' .cs file (no credible set found at this locus)."
        pd.DataFrame(columns=["SNP", "CHR", "BP", "CS", "PIP"]).to_csv(out_tsv, sep="\t", index=False)
        with diag_json.open("w", encoding="utf-8") as fh:
            json.dump(diag, fh, indent=2)
        done_file.write_text("ok\n", encoding="utf-8")
        print(f"[run_susiex] {cs_path} was a placeholder 'NULL' file; wrote empty {out_tsv}", flush=True)
        return

    cols_lower = {c.lower(): c for c in cs_df.columns}

    def _find(*candidates):
        for cand in candidates:
            if cand in cols_lower:
                return cols_lower[cand]
        return None

    snp_col = _find("snp", "rsid", "variant")
    cs_id_col = _find("cs_id", "cs")
    bp_col = _find("bp", "pos", "position")
    pip_col = _find("cs_pip", "pip", "ovrl_pip")

    missing = [name for name, val in [("SNP", snp_col), ("CS_ID", cs_id_col), ("PIP", pip_col)] if val is None]
    if missing:
        raise ValueError(
            f"Could not find expected column(s) {missing} in SuSiEx output {cs_path}.\n"
            f"Actual columns found: {list(cs_df.columns)}"
        )

    out_df = pd.DataFrame({
        "SNP": cs_df[snp_col].astype(str),
        "CHR": args.chrom,
        "BP": cs_df[bp_col] if bp_col else pd.NA,
        "CS": cs_df[cs_id_col],
        "PIP": pd.to_numeric(cs_df[pip_col], errors="coerce"),
    })
    out_df.to_csv(out_tsv, sep="\t", index=False)

    diag["n_credible_set_snps"] = int(out_df.shape[0])
    diag["n_credible_sets"] = int(out_df["CS"].nunique()) if not out_df.empty else 0
    diag["cs_columns_found"] = list(cs_df.columns)
    with diag_json.open("w", encoding="utf-8") as fh:
        json.dump(diag, fh, indent=2)

    done_file.write_text("ok\n", encoding="utf-8")
    print(f"[run_susiex] wrote {out_df.shape[0]} credible-set rows -> {out_tsv}", flush=True)


if __name__ == "__main__":
    main()
