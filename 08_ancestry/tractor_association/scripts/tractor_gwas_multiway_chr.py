#!/usr/bin/env python3
import argparse
import hail as hl
import pandas as pd


def _alias_rows(df, iid_col, fid_col):
    """2026-10-07: sample-ID aliases without collisions. Exact FID_IID first; the IID and IID_IID forms only for IIDs
    that are unique in the file. (Before, all three forms were concatenated IID-first and de-duplicated keep='first':
    when two people share an IID -- 'C12': FID 91 case, FID C12 control -- the control's own column 'C12_C12' took the
    case's IID_IID alias, i.e. the case's phenotype and PCs.)"""
    iid = df[iid_col].astype(str)
    unique = ~iid.duplicated(keep=False)
    rows = []
    if fid_col is not None and fid_col in df.columns:
        rows.append((df.index, df[fid_col].astype(str) + "_" + iid))
    rows.append((df.index[unique.values], (iid + "_" + iid)[unique]))
    rows.append((df.index[unique.values], iid[unique]))
    return rows


def add_sample_id_aliases(df, iid_col, outcome_col, fid_col=None):
    frames = [pd.DataFrame({"sample_id": ids.values, outcome_col: df.loc[idx, outcome_col].values})
              for idx, ids in _alias_rows(df, iid_col, fid_col)]
    alias_df = pd.concat(frames, ignore_index=True)
    alias_df = alias_df.drop_duplicates(subset=["sample_id"], keep="first")
    return alias_df


def add_sample_id_aliases_multi(df, iid_col, value_columns, fid_col=None):
    value_columns = list(value_columns)
    frames = []
    for idx, ids in _alias_rows(df, iid_col, fid_col):
        f = df.loc[idx, value_columns].reset_index(drop=True)
        f.insert(0, "sample_id", ids.values)
        frames.append(f)
    alias_df = pd.concat(frames, ignore_index=True)
    alias_df = alias_df.drop_duplicates(subset=["sample_id"], keep="first")
    return alias_df


def parse_args():
    parser = argparse.ArgumentParser(description="Run per-chromosome multiway (joint) Tractor GWAS with Hail")
    parser.add_argument("--chr", required=True)
    parser.add_argument("--hapcount-files", required=True, help="Comma-separated hapcount files, one per ancestry in index order")
    parser.add_argument("--dosage-files", required=True, help="Comma-separated dosage files, one per ancestry in index order")
    parser.add_argument("--ancestry-labels", required=True, help="Comma-separated ancestry labels in index order")
    parser.add_argument("--reference-ancestry", required=True, help="Label of the reference ancestry (hapcount dropped from model)")
    parser.add_argument("--phenotype", required=True)
    parser.add_argument("--phenotype-format", required=True, choices=["fam", "table"])
    parser.add_argument("--fam-case-code", default="2")
    parser.add_argument("--fam-control-code", default="1")
    parser.add_argument("--table-iid-column", default="IID")
    parser.add_argument("--table-phenotype-column", default="PHENO")
    parser.add_argument("--pca-enabled", default="false")
    parser.add_argument("--pca-file", default="")
    parser.add_argument("--pca-format", default="plink_eigenvec")
    parser.add_argument("--pca-has-header", default="false")
    parser.add_argument("--pca-fid-column", default="FID")
    parser.add_argument("--pca-iid-column", default="IID")
    parser.add_argument("--pca-n-pcs", type=int, default=10)
    parser.add_argument("--min-hap-count", type=int, default=10)
    parser.add_argument("--hail-min-partitions", type=int, default=32)
    parser.add_argument("--output-tsv", required=True)
    return parser.parse_args()


def import_phenotype(args):
    phe_tmp = args.output_tsv + ".phenotype.tsv"

    if args.phenotype_format == "fam":
        fam = pd.read_csv(args.phenotype, sep=r"\s+", header=None, dtype=str, engine="python")
        if fam.shape[1] < 6:
            raise ValueError(f"FAM file must have at least 6 columns; found {fam.shape[1]} in {args.phenotype}")

        phe_df = pd.DataFrame(
            {
                "FID": fam.iloc[:, 0].astype(str),
                "IID": fam.iloc[:, 1].astype(str),
                "PHENO": fam.iloc[:, 5].astype(str),
            }
        )
        phe_df["y"] = phe_df["PHENO"].map(
            {
                str(args.fam_case_code): 1.0,
                str(args.fam_control_code): 0.0,
            }
        )
        phe_alias_df = add_sample_id_aliases(phe_df, iid_col="IID", fid_col="FID", outcome_col="y")
        phe_alias_df.to_csv(phe_tmp, sep="\t", index=False)
        print(f"Loaded {len(phe_df)} phenotype rows and {len(phe_alias_df)} sample-ID aliases from {args.phenotype}")

        phe = hl.import_table(phe_tmp, types={"sample_id": hl.tstr, "y": hl.tfloat64}).key_by("sample_id")
        return phe

    phe_df = pd.read_csv(args.phenotype, sep=None, engine="python", dtype=str)
    if args.table_iid_column not in phe_df.columns:
        raise ValueError(
            f"IID column '{args.table_iid_column}' not found in phenotype table {args.phenotype}. "
            f"Available columns: {list(phe_df.columns)}"
        )
    if args.table_phenotype_column not in phe_df.columns:
        raise ValueError(
            f"Phenotype column '{args.table_phenotype_column}' not found in phenotype table {args.phenotype}. "
            f"Available columns: {list(phe_df.columns)}"
        )

    phe_df["y"] = pd.to_numeric(phe_df[args.table_phenotype_column], errors="coerce")
    phe_alias_df = add_sample_id_aliases(
        phe_df,
        iid_col=args.table_iid_column,
        fid_col="FID" if "FID" in phe_df.columns else None,
        outcome_col="y",
    )
    phe_alias_df.to_csv(phe_tmp, sep="\t", index=False)
    print(f"Loaded {len(phe_df)} phenotype rows and {len(phe_alias_df)} sample-ID aliases from {args.phenotype}")

    phe = hl.import_table(phe_tmp, types={"sample_id": hl.tstr, "y": hl.tfloat64}).key_by("sample_id")
    return phe


def import_mt(path, min_partitions):
    row_fields = {"CHROM": hl.tstr, "POS": hl.tint, "ID": hl.tstr, "REF": hl.tstr, "ALT": hl.tstr}
    mt = hl.import_matrix_table(path, row_fields=row_fields, row_key=[], min_partitions=min_partitions)
    mt = mt.key_rows_by().drop("row_id")
    mt = mt.key_rows_by(locus=hl.locus(mt.CHROM, mt.POS))
    return mt


def import_pca_covariates(args):
    enabled = str(args.pca_enabled).strip().lower() in {"1", "true", "yes", "y"}
    if not enabled:
        return None, []

    if not args.pca_file:
        raise ValueError("PCA covariates are enabled but no --pca-file was provided.")

    if args.pca_format != "plink_eigenvec":
        raise ValueError(f"Unsupported PCA format: {args.pca_format}. Expected 'plink_eigenvec'.")

    has_header = str(args.pca_has_header).strip().lower() in {"1", "true", "yes", "y"}
    if has_header:
        pca_df = pd.read_csv(args.pca_file, sep=r"\s+", dtype=str, engine="python")
    else:
        pca_df = pd.read_csv(args.pca_file, sep=r"\s+", header=None, dtype=str, engine="python")
        if pca_df.shape[1] < 3:
            raise ValueError(
                f"PCA file must contain at least FID, IID, and one PC column; found {pca_df.shape[1]} columns in {args.pca_file}"
            )
        pca_df.columns = [args.pca_fid_column, args.pca_iid_column] + [f"PC{i}" for i in range(1, pca_df.shape[1] - 1)]

    if args.pca_iid_column not in pca_df.columns:
        raise ValueError(
            f"PCA IID column '{args.pca_iid_column}' was not found in {args.pca_file}. Available columns: {list(pca_df.columns)}"
        )

    pc_columns = [col for col in pca_df.columns if str(col).upper().startswith("PC")]
    if len(pc_columns) < args.pca_n_pcs:
        raise ValueError(
            f"Requested {args.pca_n_pcs} PCs, but only found {len(pc_columns)} in {args.pca_file}."
        )
    pc_columns = pc_columns[: args.pca_n_pcs]

    for column in pc_columns:
        pca_df[column] = pd.to_numeric(pca_df[column], errors="coerce")

    cov_tmp = args.output_tsv + ".pca.tsv"
    cov_alias_df = add_sample_id_aliases_multi(
        pca_df,
        iid_col=args.pca_iid_column,
        fid_col=args.pca_fid_column if args.pca_fid_column in pca_df.columns else None,
        value_columns=pc_columns,
    )
    cov_alias_df = cov_alias_df.dropna(subset=pc_columns, how="any")
    cov_alias_df.to_csv(cov_tmp, sep="\t", index=False)

    cov_types = {"sample_id": hl.tstr}
    cov_types.update({column: hl.tfloat64 for column in pc_columns})
    cov = hl.import_table(cov_tmp, types=cov_types).key_by("sample_id")
    print(f"Loaded PCA covariates from {args.pca_file}: using {len(pc_columns)} PCs ({', '.join(pc_columns)})")
    return cov, pc_columns


def main():
    args = parse_args()

    labels = [l.strip() for l in args.ancestry_labels.split(",")]
    hapcount_files = [f.strip() for f in args.hapcount_files.split(",")]
    dosage_files = [f.strip() for f in args.dosage_files.split(",")]
    ref_ancestry = args.reference_ancestry.strip()
    n_anc = len(labels)

    if len(hapcount_files) != n_anc:
        raise ValueError(f"Expected {n_anc} hapcount files, got {len(hapcount_files)}")
    if len(dosage_files) != n_anc:
        raise ValueError(f"Expected {n_anc} dosage files, got {len(dosage_files)}")
    if ref_ancestry not in labels:
        raise ValueError(f"Reference ancestry '{ref_ancestry}' not in labels: {labels}")

    non_ref_indices = [k for k in range(n_anc) if labels[k] != ref_ancestry]
    non_ref_labels = [labels[k] for k in non_ref_indices]

    print(f"Multiway GWAS: {n_anc} ancestries ({', '.join(labels)}), reference={ref_ancestry}")
    print(f"Non-reference hapcounts in model: {', '.join(non_ref_labels)}")
    print(f"Dosages in model: {', '.join(labels)} (all)")

    hl.init()

    hap_mts = [import_mt(f, args.hail_min_partitions) for f in hapcount_files]
    dose_mts = [import_mt(f, args.hail_min_partitions) for f in dosage_files]

    phe = import_phenotype(args)
    cov, pc_columns = import_pca_covariates(args)

    mt = dose_mts[0]
    total_cols = mt.count_cols()
    mt = mt.annotate_cols(Pheno=phe[mt.col_id])
    if cov is not None:
        mt = mt.annotate_cols(Cov=cov[mt.col_id])

    matched_cols = mt.aggregate_cols(hl.agg.count_where(hl.is_defined(mt.Pheno.y)))
    print(f"Phenotype-matched samples: {matched_cols}/{total_cols}")
    if matched_cols == 0:
        example_ids = [row.sample_id for row in mt.cols().select(sample_id=mt.col_id).take(5)]
        raise ValueError(
            "No overlapping sample IDs between phenotype and Tractor matrices. "
            f"Example Tractor IDs: {example_ids}"
        )

    if cov is not None:
        matched_cov = mt.aggregate_cols(hl.agg.count_where(hl.is_defined(mt.Cov)))
        print(f"PCA-matched samples: {matched_cov}/{total_cols}")
        if matched_cov == 0:
            example_ids = [row.sample_id for row in mt.cols().select(sample_id=mt.col_id).take(5)]
            raise ValueError(
                "No overlapping sample IDs between PCA covariate file and Tractor matrices. "
                f"Example Tractor IDs: {example_ids}"
            )

    keep_expr = hl.is_defined(mt.Pheno.y)
    if cov is not None:
        keep_expr = keep_expr & hl.is_defined(mt.Cov)
        for column in pc_columns:
            keep_expr = keep_expr & hl.is_defined(mt.Cov[column])
    mt = mt.filter_cols(keep_expr)

    entry_annotations = {}
    for k in range(1, n_anc):
        entry_annotations[f"dose_{k}"] = dose_mts[k][mt.locus, mt.col_id]
    for k in range(n_anc):
        entry_annotations[f"hap_{k}"] = hap_mts[k][mt.locus, mt.col_id]
    mt = mt.annotate_entries(**entry_annotations)

    dose_exprs = [mt.x]
    for k in range(1, n_anc):
        dose_exprs.append(mt[f"dose_{k}"].x)

    hap_exprs = []
    for k in range(n_anc):
        hap_exprs.append(mt[f"hap_{k}"].x)

    regression_terms = [1.0]
    for k in non_ref_indices:
        regression_terms.append(hap_exprs[k])
    for k in range(n_anc):
        regression_terms.append(dose_exprs[k])
    if cov is not None:
        regression_terms.extend([mt.Cov[column] for column in pc_columns])

    n_hap_terms = len(non_ref_indices)
    n_dose_terms = n_anc
    n_pc_terms = len(pc_columns) if cov is not None else 0
    n_total_terms = 1 + n_hap_terms + n_dose_terms + n_pc_terms
    print(f"Model terms: intercept(1) + hapcounts({n_hap_terms}) + dosages({n_dose_terms}) + PCs({n_pc_terms}) = {n_total_terms}")

    row_annots = {}
    for k in range(n_anc):
        row_annots[f"hapsum_{labels[k]}"] = hl.agg.sum(hap_exprs[k])
    row_annots["n_cases"] = hl.agg.count_where(mt.Pheno.y == 1.0)
    row_annots["n_controls"] = hl.agg.count_where(mt.Pheno.y == 0.0)
    row_annots["lm"] = hl.agg.linreg(mt.Pheno.y, regression_terms)
    mt = mt.annotate_rows(**row_annots)

    skip_parts = []
    for k in range(n_anc):
        label = labels[k]
        skip_parts.append(
            hl.if_else(
                mt[f"hapsum_{label}"] < args.min_hap_count,
                hl.literal(f"hapsum_{label}<{args.min_hap_count}"),
                hl.literal(""),
            )
        )
    skip_reason_expr = hl.delimit(hl.filter(lambda s: s != "", hl.array(skip_parts)), ";")

    rank_check = hl.is_defined(mt.lm.beta[0])
    for i in range(1, n_total_terms):
        rank_check = rank_check & hl.is_defined(mt.lm.beta[i])

    result_fields = {
        "CHROM": mt.locus.contig,
        "POS": mt.locus.position,
        "ID": mt.ID,
        "REF": mt.REF,
        "ALT": mt.ALT,
        "N_cases": mt.n_cases,
        "N_controls": mt.n_controls,
        "N_total": mt.lm.n,
    }

    for k in range(n_anc):
        label = labels[k]
        dose_beta_idx = 1 + n_hap_terms + k
        result_fields[f"beta_d_{label}"] = mt.lm.beta[dose_beta_idx]
        result_fields[f"se_d_{label}"] = mt.lm.standard_error[dose_beta_idx]
        result_fields[f"z_d_{label}"] = mt.lm.beta[dose_beta_idx] / mt.lm.standard_error[dose_beta_idx]
        result_fields[f"p_d_{label}"] = mt.lm.p_value[dose_beta_idx]
        result_fields[f"hapsum_{label}"] = mt[f"hapsum_{label}"]

    for h_idx, k in enumerate(non_ref_indices):
        label = labels[k]
        hap_beta_idx = 1 + h_idx
        result_fields[f"beta_h_{label}"] = mt.lm.beta[hap_beta_idx]
        result_fields[f"se_h_{label}"] = mt.lm.standard_error[hap_beta_idx]
        result_fields[f"z_h_{label}"] = mt.lm.beta[hap_beta_idx] / mt.lm.standard_error[hap_beta_idx]
        result_fields[f"p_h_{label}"] = mt.lm.p_value[hap_beta_idx]

    result_fields["rank_ok"] = rank_check
    result_fields["skip_reason"] = skip_reason_expr

    mt = mt.select_rows(**result_fields)
    mt.rows().export(args.output_tsv)
    hl.stop()


if __name__ == "__main__":
    main()
