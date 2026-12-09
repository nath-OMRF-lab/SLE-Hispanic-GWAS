#!/usr/bin/env python3
"""
Extract RFMix .fb.tsv rows for a genomic window around each requested SNP.

The .fb.tsv files are huge (tens of GB, one row per SNP genome-wide) but are
sorted ascending by physical_position within a chromosome. Rather than
streaming the whole file, this does a coarse byte-offset binary search to
jump close to the target window, then linearly scans forward from a safety
margin before that point to collect the exact rows in range.

Run once per set of regions. Output: one small .fb.tsv slice per region,
with the original header restored, written to --out-dir.

Usage:
    python 01_extract_region.py \
        --fb-dir .. \
        --regions ../regions.tsv \
        --flank 1000 \
        --out-dir ../extracted
"""
import argparse
import os
import sys
import time

SAFETY_MARGIN_BYTES = 20_000_000  # rewind this many bytes before scanning linearly, to absorb binary-search imprecision
COARSE_SPAN_BYTES = 2_000_000     # stop bisecting once the search span is this small


def find_header_and_data_start(f):
    """Read leading '#' comment lines and the column-header line; return
    (data_start_offset, header_line_bytes, reference_panel_line_bytes)."""
    f.seek(0)
    header_line = None
    ref_pop_line = None
    offset = 0
    while True:
        line = f.readline()
        if not line:
            raise ValueError("Reached EOF while looking for header/data")
        if line.startswith(b"#reference_panel_population"):
            ref_pop_line = line
            offset = f.tell()
            continue
        if line.startswith(b"#SKIPPED"):
            raise ValueError("File is marked #SKIPPED (insufficient common SNPs)")
        if line.startswith(b"#"):
            offset = f.tell()
            continue
        parts = line.rstrip(b"\n").split(b"\t")
        try:
            float(parts[1])
            is_header = False
        except (ValueError, IndexError):
            is_header = True
        if is_header:
            header_line = line
            offset = f.tell()
            continue
        return offset, header_line, ref_pop_line


def read_line_at_or_after(f, offset, file_size):
    """Seek to offset, discard any partial line, return (line_start, pos, raw_line) of
    the next full line, or None at EOF."""
    if offset >= file_size:
        return None
    f.seek(offset)
    if offset != 0:
        f.readline()  # discard partial line
    line_start = f.tell()
    line = f.readline()
    if not line:
        return None
    pos = int(line.split(b"\t", 2)[1])
    return line_start, pos, line


def binary_search_near(f, data_start, file_size, target_pos):
    """Coarse bisection to a byte offset near the first row with
    physical_position >= target_pos. Not required to be exact -- the caller
    rewinds an extra safety margin and scans linearly."""
    lo, hi = data_start, file_size
    while hi - lo > COARSE_SPAN_BYTES:
        mid = (lo + hi) // 2
        res = read_line_at_or_after(f, mid, file_size)
        if res is None:
            hi = mid
            continue
        line_start, pos, raw = res
        if pos >= target_pos:
            hi = max(lo, line_start - 1) if line_start > lo else lo
            if hi <= lo:
                break
        else:
            lo = line_start + len(raw)
    return lo


def extract_region(fb_path, chrom, start_pos, end_pos, out_path, name, rsid):
    t0 = time.time()
    file_size = os.path.getsize(fb_path)
    with open(fb_path, "rb") as f:
        data_start, header_line, ref_pop_line = find_header_and_data_start(f)

        approx = binary_search_near(f, data_start, file_size, start_pos)
        scan_start = max(data_start, approx - SAFETY_MARGIN_BYTES)

        f.seek(scan_start)
        if scan_start != data_start:
            f.readline()  # discard partial line

        rows = []
        n_scanned = 0
        for raw in f:
            n_scanned += 1
            tab1 = raw.find(b"\t")
            tab2 = raw.find(b"\t", tab1 + 1)
            pos = int(raw[tab1 + 1:tab2])
            if pos < start_pos:
                continue
            if pos > end_pos:
                break
            rows.append(raw)

    with open(out_path, "wb") as out:
        if ref_pop_line:
            out.write(ref_pop_line)
        out.write(header_line)
        out.writelines(rows)

    elapsed = time.time() - t0
    print(
        f"  [{name} / {rsid}] chr{chrom}:{start_pos}-{end_pos}  "
        f"-> {len(rows)} SNPs, scanned {n_scanned} lines near target, "
        f"{elapsed:.1f}s -> {out_path}"
    )
    return len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fb-dir", required=True, help="Directory with chrNN.deconvoluted.fb.tsv files")
    ap.add_argument("--regions", required=True,
                     help="TSV with columns: name chr pos rsid, plus optional start/end "
                          "(if start/end are given they win; otherwise pos +/- --flank is used)")
    ap.add_argument("--flank", type=int, default=1000,
                     help="+/- bp around each SNP position, used only when the regions file has no start/end columns")
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    with open(args.regions) as f:
        header = f.readline().strip().split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for col in ("name", "chr", "pos", "rsid"):
            if col not in idx:
                sys.exit(f"regions file missing required column: {col}")
        has_bounds = "start" in idx and "end" in idx

        regions = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            pos = int(parts[idx["pos"]])
            if has_bounds:
                start_pos, end_pos = int(parts[idx["start"]]), int(parts[idx["end"]])
            else:
                start_pos, end_pos = pos - args.flank, pos + args.flank
            regions.append({
                "name": parts[idx["name"]],
                "chr": parts[idx["chr"]],
                "pos": pos,
                "rsid": parts[idx["rsid"]],
                "start": start_pos,
                "end": end_pos,
            })

    print(f"Extracting {len(regions)} region(s)"
          + ("" if has_bounds else f", flank=+/-{args.flank}bp"))
    manifest_path = os.path.join(args.out_dir, "extraction_manifest.tsv")
    with open(manifest_path, "w") as manifest:
        manifest.write("name\trsid\tchr\tpos\tstart\tend\tn_snps\tout_file\n")
        for r in regions:
            fb_path = os.path.join(args.fb_dir, f"chr{r['chr']}.deconvoluted.fb.tsv")
            if not os.path.exists(fb_path):
                print(f"  WARNING: {fb_path} not found, skipping {r['name']}")
                continue
            out_name = f"{r['name']}_{r['rsid']}_chr{r['chr']}_{r['start']}_{r['end']}.fb.tsv"
            out_path = os.path.join(args.out_dir, out_name)
            n_snps = extract_region(fb_path, r["chr"], r["start"], r["end"], out_path, r["name"], r["rsid"])
            manifest.write(
                f"{r['name']}\t{r['rsid']}\t{r['chr']}\t{r['pos']}\t"
                f"{r['start']}\t{r['end']}\t{n_snps}\t{out_path}\n"
            )
    print(f"\nManifest written: {manifest_path}")


if __name__ == "__main__":
    main()
