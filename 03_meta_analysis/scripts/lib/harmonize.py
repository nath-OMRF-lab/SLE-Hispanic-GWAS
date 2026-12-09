"""METAL-style allele harmonization: reconcile a dataset's effect/other
allele against a reference panel's A1/A2, using the same 4-way check METAL
uses when merging cohorts (direct / swap / strand-flip / swap+strand-flip),
so every dataset ends up expressed on the same strand and effect-allele
convention as the panel before MR-MEGA ever sees it.

MR-MEGA's own built-in check only covers direct/swap (see
marker::addAlleles in the MR-MEGA source) - it has no notion of strand, so a
genuine strand difference between two cohorts just gets logged as
"Alleles dont match" and silently dropped for that cohort. This module
recovers the strand-flip cases too, using the target's reference panel to
establish a single canonical orientation per SNP.

Strand-ambiguous (palindromic) SNPs - A/T or C/G - can never be resolved
by allele identity alone: complementing a palindromic pair gives back the
same two letters, so there's no way to tell "same strand" from "opposite
strand" for them without frequency comparison against the panel, which we
deliberately don't do (unreliable near MAF 0.5) - matching the same
conservative choice already made in fill_missing_eaf.py. By default
(`drop_ambiguous=True`, the per-target `drop_ambiguous` setting in
analysis.yaml) these are excluded rather than guessed. Setting
`drop_ambiguous=False` keeps them instead, passed through unchanged (same
treatment as `not_in_panel` - no sign flip, since the correct orientation
is genuinely unknown).

`ambiguous_mode="resolve_eaf"` (per-target `ambiguous_strand: resolve_eaf`)
first tests each dataset: its EAF is compared with the frequency of the
panel's A1 in the dataset's own ancestry panel at palindromic SNPs with MAF
<= `maf_max` (dataset and panel), and the strand whose implied A1 frequency
is closer wins. If the share of opposite-strand calls exceeds
`flip_rate_max`, the dataset has a strand problem: those SNPs are corrected
and its mid-frequency palindromic SNPs (which cannot be checked) dropped.
Otherwise the few apparent flips are frequency noise and all its palindromic
SNPs are kept unchanged, exactly as with drop_ambiguous=False. SNPs that
cannot be checked for lack of data (no dataset EAF, or not in the ancestry
panel) are passed through unchanged. Added 2026-10-05 after Bentham's
GWAS turned out to report ~0.3% of its palindromic SNPs on the opposite
strand to every other cohort (e.g. rs2249952 at TUBGCP4).
"""

from __future__ import annotations

import pandas as pd

from scripts.lib.genome_build import filter_out_of_bounds

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

CANONICAL_COLUMNS = (
    "snp_id",
    "chr",
    "pos",
    "effect_allele",
    "other_allele",
    "eaf",
    "beta",
    "se",
    "pval",
    "n",
)


def harmonize_to_panel(
    df: pd.DataFrame, panel: pd.DataFrame, drop_ambiguous: bool = True,
    ambiguous_mode: str | None = None, a1_freq: dict | None = None, maf_max: float = 0.4,
    flip_rate_max: float = 0.01,
) -> tuple[pd.DataFrame, dict]:
    """df: canonical-column DataFrame for one dataset (see CANONICAL_COLUMNS).
    panel: columns snp_id, A1, A2 (a subset of the target's reference panel).
    drop_ambiguous: if True (default), strand-ambiguous (A/T, C/G) SNPs found
        in the panel are dropped (see module docstring); if False, they're
        kept and passed through unchanged instead.

    Returns (harmonized_df, stats). harmonized_df keeps:
      - SNPs resolved via direct/swap/flip/flip_swap, re-expressed in the
        panel's A1/A2 orientation (beta sign and EAF flipped where the
        panel's "A1" corresponds to what the dataset called the other allele)
      - SNPs not found in the panel, passed through unchanged (nothing to
        harmonize against - same as before this step existed)
      - strand-ambiguous (A/T, C/G) SNPs, passed through unchanged, but only
        when drop_ambiguous is False
    ambiguous_mode="resolve_eaf": strand-ambiguous SNPs are resolved by
        frequency (see module docstring) and re-expressed in the panel's
        A1/A2 orientation like the others; a1_freq maps snp_id -> frequency
        of the panel's A1 in the dataset's ancestry panel. drop_ambiguous is
        then not used.
    and drops:
      - strand-ambiguous (A/T, C/G) SNPs, when drop_ambiguous is True
      - genuine mismatches (neither direct, swap, flip, nor flip_swap matches
        the panel - different variant, indel coding difference, etc.)
    """
    df, bounds_stats = filter_out_of_bounds(df, build="GRCh37")

    merged = df.merge(panel[["snp_id", "A1", "A2"]], on="snp_id", how="left")

    has_panel = merged["A1"].notna()
    ea = merged["effect_allele"]
    nea = merged["other_allele"]
    a1 = merged["A1"]
    a2 = merged["A2"]
    c_ea = ea.map(COMPLEMENT)
    c_nea = nea.map(COMPLEMENT)

    ambiguous = has_panel & (
        ((ea == "A") & (nea == "T")) | ((ea == "T") & (nea == "A"))
        | ((ea == "C") & (nea == "G")) | ((ea == "G") & (nea == "C"))
    )
    direct = has_panel & ~ambiguous & (ea == a1) & (nea == a2)
    swap = has_panel & ~ambiguous & (ea == a2) & (nea == a1)
    flip = has_panel & ~ambiguous & (c_ea == a1) & (c_nea == a2)
    flip_swap = has_panel & ~ambiguous & (c_ea == a2) & (c_nea == a1)
    resolved = direct | swap | flip | flip_swap
    mismatch = has_panel & ~ambiguous & ~resolved
    not_in_panel = ~has_panel

    none = pd.Series(False, index=merged.index)
    flip_rate = 0.0
    pal_direct = pal_swap = pal_flip = pal_flip_swap = pal_unchecked = pal_midfreq = pal_mismatch = none
    if ambiguous_mode == "resolve_eaf":
        pf = merged["snp_id"].map(a1_freq or {}).astype(float)  # panel-A1 frequency, dataset's ancestry
        eaf = merged["eaf"].astype(float)
        same_pair = ((ea == a1) & (nea == a2)) | ((ea == a2) & (nea == a1))
        pal_mismatch = ambiguous & ~same_pair
        pal = ambiguous & same_pair
        pal_unchecked = pal & (eaf.isna() | pf.isna())
        checked = pal & ~pal_unchecked
        data_a1 = eaf.where(ea == a1, 1 - eaf)  # dataset's frequency of the panel's A1 letter
        pal_midfreq = checked & ((eaf.clip(upper=1 - eaf) > maf_max) | (pf.clip(upper=1 - pf) > maf_max))
        res = checked & ~pal_midfreq
        same = (data_a1 - pf).abs() <= ((1 - data_a1) - pf).abs()
        pal_direct = res & same & (ea == a1)
        pal_swap = res & same & (ea == a2)
        pal_flip = res & ~same & (ea == a2)  # opposite strand: the dataset's EA is really the panel's A1
        pal_flip_swap = res & ~same & (ea == a1)
        # The dataset-level flip rate decides. Above flip_rate_max the dataset has a real strand problem: its
        # checkable palindromic SNPs are corrected and its mid-frequency ones (uncheckable) dropped. At or below
        # it, the few apparent flips are frequency noise (admixed cohorts vs the panel, MAF near the cut-off),
        # so every palindromic SNP is kept unchanged, exactly as with drop_ambiguous=False.
        flip_rate = float((pal_flip | pal_flip_swap).sum()) / max(1, int(res.sum()))
        if flip_rate <= flip_rate_max:
            pal_unchecked = ambiguous
            pal_midfreq = pal_mismatch = pal_direct = pal_swap = pal_flip = pal_flip_swap = none

    need_sign_flip = swap | flip_swap | pal_swap | pal_flip_swap
    merged.loc[need_sign_flip, "beta"] = -merged.loc[need_sign_flip, "beta"]
    eaf_flip = need_sign_flip & merged["eaf"].notna()
    merged.loc[eaf_flip, "eaf"] = 1 - merged.loc[eaf_flip, "eaf"]

    need_realign = swap | flip | flip_swap | pal_swap | pal_flip | pal_flip_swap
    merged.loc[need_realign, "effect_allele"] = merged.loc[need_realign, "A1"]
    merged.loc[need_realign, "other_allele"] = merged.loc[need_realign, "A2"]

    if ambiguous_mode == "resolve_eaf":
        keep = resolved | not_in_panel | pal_direct | pal_swap | pal_flip | pal_flip_swap | pal_unchecked
    else:
        keep = resolved | not_in_panel | (ambiguous if not drop_ambiguous else False)
    harmonized = merged.loc[keep, list(CANONICAL_COLUMNS)].reset_index(drop=True)

    stats = {
        "total": bounds_stats["total"],
        "out_of_bounds_excluded": bounds_stats["unknown_chrom_excluded"] + bounds_stats["out_of_range_excluded"],
        "direct": int(direct.sum()),
        "swap": int(swap.sum()),
        "flip": int(flip.sum()),
        "flip_swap": int(flip_swap.sum()),
        "ambiguous_excluded": (int((pal_midfreq | pal_mismatch).sum()) if ambiguous_mode == "resolve_eaf"
                               else int(ambiguous.sum()) if drop_ambiguous else 0),
        "ambiguous_passthrough": (int(pal_unchecked.sum()) if ambiguous_mode == "resolve_eaf"
                                  else 0 if drop_ambiguous else int(ambiguous.sum())),
        "ambiguous_same_strand": int((pal_direct | pal_swap).sum()),
        "ambiguous_strand_flipped": int((pal_flip | pal_flip_swap).sum()),
        "ambiguous_midfreq_excluded": int(pal_midfreq.sum()),
        "ambiguous_flip_rate": round(flip_rate, 5),
        "mismatch_excluded": int(mismatch.sum()),
        "not_in_panel_passthrough": int(not_in_panel.sum()),
        "kept": len(harmonized),
    }
    return harmonized, stats


def palindromic_ids(df: pd.DataFrame) -> set[str]:
    pair = df["effect_allele"].astype(str) + df["other_allele"].astype(str)
    return set(df.loc[pair.isin(["AT", "TA", "CG", "GC"]), "snp_id"])


def ancestry_a1_freq(plink: str, pop_panel_prefix, snp_ids: set[str], panel: pd.DataFrame, out_prefix) -> dict:
    """{snp_id: frequency of the target panel's A1} in one ancestry panel (plink --freq), for the
    resolve_eaf mode. SNPs whose alleles differ between the two panels are left out (unchecked)."""
    import subprocess
    from pathlib import Path

    ids_path = Path(f"{out_prefix}_ids.txt")
    ids_path.write_text("\n".join(sorted(snp_ids)) + "\n", encoding="utf-8")
    cmd = [plink, "--bfile", str(pop_panel_prefix), "--allow-extra-chr", "--extract", str(ids_path),
           "--freq", "--memory", "4000", "--out", str(out_prefix)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"plink --freq failed (exit {result.returncode}) for {pop_panel_prefix}:\n"
                           f"{result.stdout}\n{result.stderr}")
    frq = pd.read_csv(f"{out_prefix}.frq", sep=r"\s+", dtype={"SNP": str, "A1": str, "A2": str, "MAF": str})
    frq = frq[frq["MAF"] != "NA"].drop_duplicates(subset="SNP", keep=False)
    frq["MAF"] = frq["MAF"].astype(float)
    m = frq.merge(panel[["snp_id", "A1", "A2"]], left_on="SNP", right_on="snp_id", suffixes=("_f", ""))
    same = (m["A1_f"] == m["A1"]) & (m["A2_f"] == m["A2"])
    swapped = (m["A1_f"] == m["A2"]) & (m["A2_f"] == m["A1"])
    out = dict(zip(m.loc[same, "snp_id"], m.loc[same, "MAF"]))
    out.update(zip(m.loc[swapped, "snp_id"], 1 - m.loc[swapped, "MAF"]))
    return out


def extract_panel_alleles(plink: str, panel_prefix, snp_ids_path, out_prefix) -> pd.DataFrame:
    """Run plink --make-just-bim to pull A1/A2 for exactly the given SNP IDs
    out of a (potentially huge) reference panel, and return them as a
    DataFrame with columns snp_id, A1, A2."""
    import subprocess
    from pathlib import Path

    cmd = [
        plink,
        "--bfile", str(panel_prefix),
        "--allow-extra-chr",
        "--extract", str(snp_ids_path),
        "--make-just-bim",
        # Capped explicitly (plink's own default is ~half of detected system
        # RAM) -- axis_harmonize and analysis_harmonize both call this
        # function and run concurrently under Snakemake's default scheduler,
        # so two uncapped instances can together exceed total system RAM on
        # a large reference panel (found 2026-09-03: main1000's 84M-variant
        # .bim OOM'd on a 9-dataset target's 10.5M-ID extract list, each
        # process defaulting to reserving 16GB on a 32GB machine). 8000 MB
        # keeps two concurrent instances safely under a 32GB machine's
        # total with headroom for the OS/other processes.
        "--memory", "8000",
        "--out", str(out_prefix),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"plink --make-just-bim failed (exit {result.returncode}) for {panel_prefix}:\n"
            f"{result.stdout}\n{result.stderr}"
        )
    bim_path = Path(f"{out_prefix}.bim")
    bim = pd.read_csv(
        bim_path, sep=r"\s+", header=None,
        names=["chr", "snp_id", "cm", "pos", "A1", "A2"],
        dtype={"snp_id": str, "A1": str, "A2": str},
    )
    return bim[["snp_id", "A1", "A2"]]
