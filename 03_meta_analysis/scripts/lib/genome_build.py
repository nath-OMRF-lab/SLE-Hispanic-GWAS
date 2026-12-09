"""GRCh37/hg19 chromosome length table and an out-of-bounds SNP filter.

Every dataset in this pipeline is standardized on GRCh37 (see each dataset's
`genome_build` in data.yaml -- a dataset delivered on GRCh38 is lifted to
GRCh37 before it enters the pipeline). A handful of SNPs can
still carry a chr:pos that falls outside that chromosome's real GRCh37
length -- liftover edge cases, a stray non-standard contig, or an upstream
data error -- and if left in, they inflate SNP counts inconsistently
between datasets/targets and can show up as visual/positional artifacts in
a Manhattan or LocusZoom plot (a point plotted past a chromosome's true
extent, or on a contig that doesn't visually belong). Filtering them out
here, in the harmonize step (this pipeline's QC step -- see
harmonize_to_panel in this package), keeps every downstream file (harmonized
input, MR-MEGA/METAL output, Manhattan plot, LocusZoom export, SNP counts in
qc_report) consistent, instead of re-filtering ad hoc right before plotting.

Lengths are the standard GRCh37/hg19 primary-assembly chromosome sizes
(identical to UCSC's hg19 chrom.sizes / Ensembl GRCh37 seq_region for 1-22,
X, Y, MT).
"""

from __future__ import annotations

import pandas as pd

GRCH37_CHROM_LENGTHS: dict[str, int] = {
    "1": 249_250_621, "2": 243_199_373, "3": 198_022_430, "4": 191_154_276,
    "5": 180_915_260, "6": 171_115_067, "7": 159_138_663, "8": 146_364_022,
    "9": 141_213_431, "10": 135_534_747, "11": 135_006_516, "12": 133_851_895,
    "13": 115_169_878, "14": 107_349_540, "15": 102_531_392, "16": 90_354_753,
    "17": 81_195_210, "18": 78_077_248, "19": 59_128_983, "20": 63_025_520,
    "21": 48_129_895, "22": 51_304_566, "X": 155_270_560, "Y": 59_373_566,
    "MT": 16_569, "M": 16_569,
}

# GRCh38/hg19 lengths kept only so a future dataset that's genuinely on
# GRCh38 can be filtered correctly too (this pipeline itself standardizes on
# GRCh37 -- see module docstring -- so this isn't used anywhere yet).
GRCH38_CHROM_LENGTHS: dict[str, int] = {
    "1": 248_956_422, "2": 242_193_529, "3": 198_295_559, "4": 190_214_555,
    "5": 181_538_259, "6": 170_805_979, "7": 159_345_973, "8": 145_138_636,
    "9": 138_394_717, "10": 133_797_422, "11": 135_086_622, "12": 133_275_309,
    "13": 114_364_328, "14": 107_043_718, "15": 101_991_189, "16": 90_338_345,
    "17": 83_257_441, "18": 80_373_285, "19": 58_617_616, "20": 64_444_167,
    "21": 46_709_983, "22": 50_818_468, "X": 156_040_895, "Y": 57_227_415,
    "MT": 16_569, "M": 16_569,
}

BUILD_CHROM_LENGTHS = {"GRCh37": GRCH37_CHROM_LENGTHS, "GRCh38": GRCH38_CHROM_LENGTHS}


def filter_out_of_bounds(df: pd.DataFrame, build: str = "GRCh37") -> tuple[pd.DataFrame, dict]:
    """Drop rows whose chr:pos falls outside the chosen build's known
    chromosome boundaries (pos <= 0, pos beyond the chromosome's length, or
    an unrecognized chromosome/contig name). `df` must have `chr`/`pos`
    canonical columns (see scripts/lib/harmonize.py's CANONICAL_COLUMNS)."""
    lengths = BUILD_CHROM_LENGTHS[build]
    chrom = df["chr"].astype(str).str.replace(r"(?i)^chr", "", regex=True)
    length = chrom.map(lengths)
    pos = pd.to_numeric(df["pos"], errors="coerce")

    unknown_chrom = length.isna()
    out_of_range = ~unknown_chrom & (pos.isna() | (pos <= 0) | (pos > length))
    in_bounds = ~unknown_chrom & ~out_of_range

    stats = {
        "total": len(df),
        "kept": int(in_bounds.sum()),
        "unknown_chrom_excluded": int(unknown_chrom.sum()),
        "out_of_range_excluded": int(out_of_range.sum()),
    }
    return df.loc[in_bounds].reset_index(drop=True), stats
