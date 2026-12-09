"""
scripts/lib/plink_utils.py

Shared helpers for scripts that shell out to PLINK1.9: running a command
with proper logging/error handling, and pulling the handful of summary
counts every QC stage needs (variants/samples in, removed, remaining) out
of PLINK's own .log file instead of re-implementing that counting logic in
every script.
"""
import logging
import re
import subprocess

logger = logging.getLogger(__name__)

# PLINK1.9 .log lines we care about, and the group name we store the count under.
_LOG_PATTERNS = {
    "variants_loaded": re.compile(r"^(\d+) variants loaded from \.bim file"),
    "samples_loaded": re.compile(r"^(\d+) (?:people|samples) \(\d+ males?, \d+ females?"),
    "variants_removed_missing": re.compile(r"^(\d+) variants removed due to missing genotype data"),
    # PLINK prefixes this one with "--hwe: ", so the count isn't at the start of the line.
    "variants_removed_hwe": re.compile(r"(\d+) variants removed due to Hardy-Weinberg"),
    "variants_removed_maf": re.compile(r"^(\d+) variants removed due to minor allele threshold"),
    "samples_removed_mind": re.compile(r"^(\d+) (?:people|samples) removed due to missing genotype data"),
    "samples_removed_relcutoff": re.compile(r"^(\d+) (?:people|samples) excluded by --rel-cutoff"),
    "variants_remaining": re.compile(r"^(\d+) variants and \d+ (?:people|samples) pass filters"),
    "samples_remaining": re.compile(r"^\d+ variants and (\d+) (?:people|samples) pass filters"),
}


def _run(cmd, out_prefix, exe_name):
    logger.info("Running: %s", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)
    log_path = out_prefix + ".log"
    try:
        with open(log_path) as fh:
            log_text = fh.read()
    except FileNotFoundError:
        log_text = ""
    if result.returncode != 0:
        logger.error(
            "%s failed (exit %d). stdout:\n%s\nstderr:\n%s", exe_name, result.returncode, result.stdout, result.stderr
        )
        raise RuntimeError(f"{exe_name} exited with code {result.returncode}; see {log_path}")
    return log_text


def run_plink(plink_path, args, out_prefix):
    """Run `plink_path <args> --allow-no-sex --out out_prefix`, raise on failure, return the .log contents.

    --allow-no-sex is required unconditionally: this cohort has ~500 samples
    with missing/ambiguous sex, and PLINK1.9 refuses to combine --make-bed/
    --make-just-fam with certain other options (e.g. --rel-cutoff) when
    ambiguous-sex phenotyped samples are present, unless told explicitly how
    to handle them. No stage in this pipeline filters or reports on sex.
    """
    cmd = [plink_path] + [str(a) for a in args] + ["--allow-no-sex", "--out", out_prefix]
    return _run(cmd, out_prefix, "plink")


def run_plink2(plink2_path, args, out_prefix):
    """Run `plink2_path <args> --out out_prefix`, raise on failure, return the .log contents.

    Unlike run_plink, this does not add --allow-no-sex: that flag is a
    PLINK1.9-specific workaround (see run_plink's docstring) that PLINK2
    doesn't need and doesn't accept.
    """
    cmd = [plink2_path] + [str(a) for a in args] + ["--out", out_prefix]
    return _run(cmd, out_prefix, "plink2")


def parse_plink_log(log_text):
    """Pull the standard set of before/after counts out of a PLINK .log's text."""
    counts = {}
    for line in log_text.splitlines():
        for key, pattern in _LOG_PATTERNS.items():
            if key in counts:
                continue
            m = pattern.search(line.strip())
            if m:
                counts[key] = int(m.group(1))
    return counts


def count_fam_lines(fam_path):
    with open(fam_path) as fh:
        return sum(1 for _ in fh)


def count_bim_lines(bim_path):
    with open(bim_path) as fh:
        return sum(1 for _ in fh)


def count_bed_cases_controls(fam_path):
    """Return (n_cases, n_controls, n_missing) using PLINK's column-6 convention (1=control, 2=case)."""
    cases = controls = missing = 0
    with open(fam_path) as fh:
        for line in fh:
            pheno = line.strip().split()[5]
            if pheno == "2":
                cases += 1
            elif pheno == "1":
                controls += 1
            else:
                missing += 1
    return cases, controls, missing
