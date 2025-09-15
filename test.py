#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Somatic Hotspot Mutation Pipeline — v3.2

FEATURES
- Auto-detects ALL .xlsx files in --input
- Robust sheet/header detection (looks for "Variant" sheet; scans first rows for header)
- Best-quality default filters (configurable via CLI)
- Per-sample filtered CSVs
- Consolidated Excel with ALWAYS-present summary sheets (even if empty)
- Summary CSVs for key tables
- Markdown summary of stated-gene hotspots with therapy flags
- Position-level hotspot summary (e.g., KRAS codon 12 variants grouped)
- RUN_INFO sheet (provenance: thresholds, files, versions)
- Console debug counts per filter stage (to see where rows are dropped)
- Excel engine auto-detection (xlsxwriter → openpyxl → CSV-only fallback)

USAGE
  python somatic_hotspot_pipeline.py --input ./input_excels --output ./hotspot_outputs
  # Optional thresholds:
  --vaf-min 0.05 --depth-min 50 --alt-min 5 --cosmic-min 5 --allow-nonpass

REQUIREMENTS
  Python 3.8+, pandas
  Excel writing: xlsxwriter or openpyxl (auto-detected). If neither found, CSV-only fallback.

"""

import os
import re
import glob
import sys
import argparse
import datetime as dt
import pandas as pd

# ---------------------- DEFAULTS ----------------------
STATED_GENES = [
    "STAT1","STAT3","STAT6","PPARG","SNAI1","IRF4","MECP2","AKT1","SOCS1","EBP",
    "FOXO1","NOTCH1","SIRPA","IRF5","TNF","FOXP3","CTLA4","IL2RA","TNFRSF18",
    "IKZF2","IKZF4"
]

EXTRA_ONCOGENES = [
    "TP53","KRAS","NRAS","HRAS","BRAF","PIK3CA","PTEN","EGFR","ALK","ERBB2","IDH1","IDH2",
    "NF1","NF2","CDKN2A","RB1","SMARCB1","MYC","MYCN","TERT","ARID1A","ATM","ATR","FGFR2","FGFR3"
]

THERA_PAT = re.compile(r"(drug|drugbank|oncokb|civic|evidence|level|therap|fda)", re.I)
AF_PAT    = re.compile(r"(gnom|exac|1kg|allele\s*freq)", re.I)
# -----------------------------------------------------


def choose_excel_engine():
    try:
        import xlsxwriter  # noqa: F401
        return "xlsxwriter"
    except ImportError:
        try:
            import openpyxl  # noqa: F401
            return "openpyxl"
        except ImportError:
            return None


def pick_variants_sheet(xls):
    for s in xls.sheet_names:
        if "variant" in s.lower():
            return s
    return xls.sheet_names[0]


def detect_header_row(path, sheet, probes=("Gene Names","Effect","Filter")):
    for hdr in range(0, 6):  # scan first 6 rows
        df_try = pd.read_excel(path, sheet_name=sheet, header=hdr, nrows=1)
        if any(p in df_try.columns for p in probes):
            return hdr
    return 1  # sensible fallback for Golden Helix


def load_variants_df(path):
    xls = pd.ExcelFile(path)
    sheet = pick_variants_sheet(xls)
    hdr = detect_header_row(path, sheet)
    df = pd.read_excel(path, sheet_name=sheet, header=hdr)
    return df, sheet, hdr


def find_col(cols, pattern, prefer_exact=False):
    r = re.compile(pattern, re.IGNORECASE)
    matches = [c for c in cols if r.search(str(c))]
    if prefer_exact:
        exact = [c for c in matches if c == pattern]
        return exact[0] if exact else (matches[0] if matches else None)
    return matches[0] if matches else None


def get_columns(df):
    cols = list(df.columns)
    colmap = {}

    # Core
    colmap["filter"]   = find_col(cols, r"^Filter$|^FILTER$| Filter$")
    colmap["vaf"]      = find_col(cols, r"Variant Allele Fraction")
    colmap["ad"]       = find_col(cols, r"Allelic Depths?\s*\(AD\)")
    colmap["gt"]       = find_col(cols, r"Genotypes?\s*\(GT\)")
    colmap["zygosity"] = find_col(cols, r"Zygosity")

    # Locus
    colmap["chrpos"]   = find_col(cols, r"^Chr:Pos$|Variant Info|Chrom.*Position")
    colmap["refalt"]   = find_col(cols, r"Ref/Alt|Reference Allele|Alternate Allele")
    colmap["identifier"]= find_col(cols, r"Identifier")

    # Gene & effect
    colmap["gene"]     = find_col(cols, r"^Gene Names$|Gene Name$|Gene$")
    colmap["effect"]   = find_col(cols, r"Effect \(Combined\)|Sequence Ontology \(Combined\)|Sequence Ontology")

    # COSMIC
    colmap["in_cosmic"]= find_col(cols, r"^In COSMIC\?$|In COSMIC")
    for key in ["Sample Count", "Sample Count.1", "Manually Curated Sample Count", "Genome-wide Screen Sample Count"]:
        if key in cols:
            colmap["cosmic_count"] = key
            break
    colmap["cosmic_id"]= find_col(cols, r"^COSMIC ID$|COSMIC ID")

    # ClinVar
    colmap["clinvar_sig"] = find_col(cols, r"Clinical Significance")
    colmap["clinvar_id"]  = find_col(cols, r"ClinVar Variant ID")

    # Population AF (generic)
    colmap["pop_af_generic"] = find_col(cols, r"^Allele Frequency$|Allele Frequencies?$")

    # Therapeutic (generic)
    colmap["drug"]     = find_col(cols, r"^Drug$|^Drugs$")
    colmap["drug_type"]= find_col(cols, r"Drug Type")
    colmap["drug_refs"]= find_col(cols, r"Drug References")
    colmap["drugbank"] = find_col(cols, r"DrugBank ID")

    # HGVS
    colmap["hgvsp"]    = find_col(cols, r"HGVS p\.", prefer_exact=False)
    colmap["hgvsc"]    = find_col(cols, r"HGVS c\.", prefer_exact=False)

    return colmap


def parse_ad_to_counts(ad):
    if pd.isna(ad):
        return None, None, None
    s = str(ad).strip()
    parts = [p for p in re.split(r"[;/\s]+", s) if p]
    for p in parts:
        if re.match(r"^\d+,\d+$", p):
            ref, alt = p.split(",")
            try:
                ref_i, alt_i = int(ref), int(alt)
                return ref_i, alt_i, (ref_i + alt_i)
            except Exception:
                continue
    nums = re.findall(r"\d+", s)
    if len(nums) >= 2:
        ref_i, alt_i = int(nums[0]), int(nums[1])
        return ref_i, alt_i, (ref_i + alt_i)
    return None, None, None


def classify_effect(effect_value):
    if pd.isna(effect_value):
        return "unknown"
    v = str(effect_value).lower()
    if any(k in v for k in ["missense", "nonsynonymous"]):
        return "missense"
    if any(k in v for k in ["stop_gained", "nonsense", "stopgain"]):
        return "nonsense"
    if "frameshift" in v:
        return "frameshift"
    if "splice" in v:
        return "splice"
    if any(k in v for k in ["synonymous", "silent"]):
        return "synonymous"
    if any(k in v for k in ["intron", "intronic"]):
        return "intronic"
    if any(k in v for k in ["utr", "untranslated"]):
        return "utr"
    return effect_value


def effect_is_protein_altering(effect_class):
    return effect_class in {"missense", "nonsense", "frameshift", "splice"}


def is_pathogenic(clinsig):
    if pd.isna(clinsig):
        return False
    v = str(clinsig).lower()
    return ("pathogenic" in v and "benign" not in v) or ("likely pathogenic" in v)


def is_benign(clinsig):
    if pd.isna(clinsig):
        return False
    v = str(clinsig).lower()
    return ("benign" in v) and ("pathogenic" not in v)


def aa_position(hgvsp):
    # Extract residue number from things like p.E17K, p.Gly12Asp, p.*123fs
    m = re.search(r"[A-Za-z\*](\d+)[A-Za-z\*]?", str(hgvsp))
    return int(m.group(1)) if m else None


def flag_therapy(df):
    cols = [c for c in df.columns if THERA_PAT.search(str(c))]
    def clean(v):
        v = str(v).strip().lower()
        return v and v not in {"na","nan","none","-",""}
    if cols:
        df["Has_Drug_Info"] = df[cols].apply(lambda r: any(clean(x) for x in r), axis=1)
    else:
        df["Has_Drug_Info"] = False
    return df


def max_population_af(df, generic_col=None):
    # Scan all AF-like columns (gnomAD/ExAC/1kG/Allele Frequency) and return the row-wise max
    af_cols = [c for c in df.columns if AF_PAT.search(str(c))]
    if generic_col is not None and generic_col not in af_cols and generic_col in df.columns:
        af_cols.append(generic_col)
    if not af_cols:
        return pd.Series([pd.NA]*len(df), index=df.index)
    tmp = df[af_cols].replace(["NA","NaN","nan","-",""], pd.NA)
    for c in af_cols:
        tmp[c] = pd.to_numeric(tmp[c], errors="coerce")
    return tmp.max(axis=1)


def build_summary_md(stated_df):
    if stated_df.empty:
        return "# Stated Genes Hotspot/Therapy Summary\n\nNo hotspots meeting strict criteria were detected in the stated genes.\n"
    lines = ["# Stated Genes Hotspot/Therapy Summary\n"]
    grp = (stated_df.groupby(["Gene_Primary", "HGVS_Protein"])
           .agg(n_samples=("__sample__", pd.Series.nunique),
                max_COSMIC=("COSMIC_Count", "max"),
                any_drug=("Has_Drug_Info", "any"))
           .reset_index()
           .sort_values(["n_samples","max_COSMIC"], ascending=False))
    for _, row in grp.iterrows():
        gene = row["Gene_Primary"]
        mut  = row["HGVS_Protein"]
        ns   = int(row["n_samples"])
        mc   = int(row["max_COSMIC"]) if pd.notna(row["max_COSMIC"]) else 0
        drug = "Yes" if row["any_drug"] else "No"
        lines.append(f"- **{gene} {mut}** — samples: **{ns}**, COSMIC max: **{mc}**, Therapeutic evidence: **{drug}**")
    return "\n".join(lines) + "\n"


def parse_args():
    p = argparse.ArgumentParser(description="Somatic Hotspot Mutation Pipeline")
    p.add_argument("--input",  default="./input_excels", help="Folder with .xlsx files")
    p.add_argument("--output", default="./hotspot_outputs", help="Output folder")
    p.add_argument("--vaf-min", type=float, default=0.10, help="Min VAF (default 0.10)")
    p.add_argument("--depth-min", type=int, default=80, help="Min total depth (default 80)")
    p.add_argument("--alt-min", type=int, default=8, help="Min alt reads (default 8)")
    p.add_argument("--cosmic-min", type=int, default=10, help="Min COSMIC sample count (default 10)")
    p.add_argument("--popaf-max", type=float, default=0.01, help="Max population AF (default 0.01)")
    p.add_argument("--allow-nonpass", action="store_true", help="Do not require Filter==PASS")
    return p.parse_args()


def main():
    args = parse_args()
    INPUT_DIR = args.input
    OUTPUT_DIR = args.output
    VAF_MIN = args.vaf_min
    MIN_TOTAL_DEPTH = args.depth_min
    MIN_ALT_COUNT = args.alt_min
    COSMIC_MIN_COUNT = args.cosmic_min
    POP_AF_MAX = args.popaf_max
    REQUIRE_PASS = not args.allow_nonpass

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    per_sample_dir = os.path.join(OUTPUT_DIR, "per_sample")
    os.makedirs(per_sample_dir, exist_ok=True)

    excel_files = sorted(glob.glob(os.path.join(INPUT_DIR, "*.xlsx")))
    if not excel_files:
        print(f"[ERROR] No .xlsx files found in {INPUT_DIR}")
        sys.exit(1)

    combined_rows = []
    per_file_results = {}

    for path in excel_files:
        try:
            df, sheet, hdr = load_variants_df(path)
        except Exception as e:
            print(f"[WARN] Could not read {path}: {e}")
            continue

        sample_name = os.path.splitext(os.path.basename(path))[0]
        cols = list(df.columns)
        cmap = get_columns(df)

        keep_cols = [cmap.get(k) for k in [
            "chrpos","refalt","gene","effect","vaf","ad","filter","gt","zygosity",
            "in_cosmic","cosmic_count","cosmic_id","clinvar_sig","clinvar_id",
            "pop_af_generic","drug","drug_type","drug_refs","drugbank","hgvsp","hgvsc"
        ] if cmap.get(k) is not None]
        wf = df[keep_cols].copy() if keep_cols else df.copy()
        wf["__sample__"] = sample_name

        # Derive fields
        wf["Effect_Class"] = wf[cmap["effect"]].apply(classify_effect) if cmap.get("effect") else "unknown"
        wf["Protein_Altering"] = wf["Effect_Class"].apply(effect_is_protein_altering)
        wf["VAF_num"] = pd.to_numeric(wf[cmap["vaf"]], errors="coerce") if cmap.get("vaf") else pd.NA

        if cmap.get("ad"):
            parsed = wf[cmap["ad"]].apply(parse_ad_to_counts)
            wf[["RefCount","AltCount","Depth"]] = pd.DataFrame(parsed.tolist(), index=wf.index)
        else:
            wf[["RefCount","AltCount","Depth"]] = pd.DataFrame([[pd.NA,pd.NA,pd.NA]]*len(wf), index=wf.index)

        wf["COSMIC_Count"] = pd.to_numeric(wf[cmap["cosmic_count"]], errors="coerce") if cmap.get("cosmic_count") else pd.NA
        wf["In_COSMIC_bool"] = wf[cmap["in_cosmic"]].astype(str).str.lower().isin(["true","yes","1"]) if cmap.get("in_cosmic") else False
        wf["ClinVar_Pathogenic"] = wf[cmap["clinvar_sig"]].apply(is_pathogenic) if cmap.get("clinvar_sig") else False
        wf["ClinVar_Benign"] = wf[cmap["clinvar_sig"]].apply(is_benign) if cmap.get("clinvar_sig") else False

        # Population AF (row-wise max across any AF-like columns)
        wf["Pop_AF_Max"] = max_population_af(df, generic_col=cmap.get("pop_af_generic"))
        # Map it back to wf index (align lengths); if mismatch (rare), fill NA
        if len(wf["Pop_AF_Max"]) != len(wf):
            wf["Pop_AF_Max"] = pd.NA

        # PASS
        wf["PASS"] = wf[cmap["filter"]].astype(str).str.upper().eq("PASS") if (cmap.get("filter")) else True

        # Therapy flag across any therapy-like columns
        wf = flag_therapy(wf)

        # Gene and HGVS clean
        genes = wf[cmap["gene"]].astype(str).str.split(r"[;,]\s*").str[0].str.strip() if cmap.get("gene") else "UNKNOWN"
        wf["Gene_Primary"] = genes
        wf["HGVS_Protein"] = wf[cmap["hgvsp"]].astype(str).str.split(";").str[0].str.strip() if cmap.get("hgvsp") else ""
        wf["HGVS_cDNA"] = wf[cmap["hgvsc"]].astype(str).str.split(";").str[0].str.strip() if cmap.get("hgvsc") else ""
        wf["AA_Pos"] = wf["HGVS_Protein"].apply(aa_position)

        # Build filter masks with per-stage counts
        total = len(wf)
        def as_series(mask):
            return mask if isinstance(mask, pd.Series) else pd.Series([bool(mask)]*total, index=wf.index)

        m_pass = as_series(wf["PASS"]) if REQUIRE_PASS else pd.Series([True]*total, index=wf.index)
        m_vaf  = as_series(wf["VAF_num"].fillna(0) >= VAF_MIN) if "VAF_num" in wf else pd.Series([True]*total, index=wf.index)
        m_alt  = as_series(wf["AltCount"].fillna(0) >= MIN_ALT_COUNT) if "AltCount" in wf else pd.Series([True]*total, index=wf.index)
        m_dep  = as_series(wf["Depth"].fillna(0) >= MIN_TOTAL_DEPTH) if "Depth" in wf else pd.Series([True]*total, index=wf.index)
        m_eff  = as_series(wf["Protein_Altering"])
        m_af   = as_series(wf["Pop_AF_Max"].fillna(0) < POP_AF_MAX) if "Pop_AF_Max" in wf else pd.Series([True]*total, index=wf.index)
        m_nb   = as_series(~wf.get("ClinVar_Benign", False))
        m_cos  = as_series((wf["In_COSMIC_bool"]) & (wf["COSMIC_Count"].fillna(0) >= COSMIC_MIN_COUNT)) if "COSMIC_Count" in wf else pd.Series([True]*total, index=wf.index)

        by = {
            "PASS": int(m_pass.sum()),
            "VAF": int(m_vaf.sum()),
            "Alt": int(m_alt.sum()),
            "Depth": int(m_dep.sum()),
            "ProteinAlter": int(m_eff.sum()),
            "PopAF": int(m_af.sum()),
            "NotBenign": int(m_nb.sum()),
            "COSMIC": int(m_cos.sum()),
        }
        print(f"[{sample_name}] total={total} -> PASS:{by['PASS']} VAF:{by['VAF']} Alt:{by['Alt']} Depth:{by['Depth']} "
              f"ProtAlt:{by['ProteinAlter']} PopAF:{by['PopAF']} NotBenign:{by['NotBenign']} COSMIC:{by['COSMIC']}")

        fmask = m_pass & m_vaf & m_alt & m_dep & m_eff & m_af & m_nb & m_cos
        wf_filt = wf[fmask].copy()
        wf_filt["In_Stated_Genes"] = wf_filt["Gene_Primary"].isin(STATED_GENES)
        wf_filt["In_Extra_Oncogenes"] = wf_filt["Gene_Primary"].isin(EXTRA_ONCOGENES)

        # Per-sample splits
        wf_target = wf_filt[ wf_filt["In_Stated_Genes"] ].copy()
        wf_other  = wf_filt[ (~wf_filt["In_Stated_Genes"]) & wf_filt["In_Extra_Oncogenes"] ].copy()

        # Save per-sample CSV
        out_csv = os.path.join(per_sample_dir, f"{sample_name}_hotspots.csv")
        wf_filt.to_csv(out_csv, index=False)

        per_file_results[sample_name] = {
            "all_filtered": wf_filt,
            "target": wf_target,
            "other_onco": wf_other
        }
        combined_rows.append(wf_filt)

    combined = pd.concat(combined_rows, ignore_index=True) if combined_rows else pd.DataFrame()

    # Summaries (ALWAYS build DataFrames to write, even if empty)
    if not combined.empty:
        summary_gene = (
            combined.groupby("Gene_Primary")
                    .agg(n_mutations=("Gene_Primary", "size"),
                         n_samples=("__sample__", pd.Series.nunique),
                         max_COSMIC=("COSMIC_Count", "max"))
                    .reset_index()
                    .sort_values(["n_samples","n_mutations","max_COSMIC"], ascending=False)
        )
        common_hotspots = (
            combined.groupby(["Gene_Primary","HGVS_Protein"])
                    .agg(n_samples=("__sample__", pd.Series.nunique),
                         total_obs=("__sample__", "size"),
                         max_COSMIC=("COSMIC_Count", "max"))
                    .reset_index()
                    .sort_values(["n_samples","total_obs","max_COSMIC"], ascending=False)
        )
        actionable = combined[ combined.get("Has_Drug_Info", False) == True ].copy()
        stated_actionable = combined[ (combined["In_Stated_Genes"]) & (combined["Has_Drug_Info"]) ].copy()
        # Position-level hotspot summary
        pos_hotspots = (
            combined[combined["AA_Pos"].notna()]
            .groupby(["Gene_Primary","AA_Pos"])
            .agg(n_samples=("__sample__", pd.Series.nunique),
                 variants=("HGVS_Protein", lambda s: ", ".join(sorted(set(s)))),
                 max_COSMIC=("COSMIC_Count","max"),
                 any_drug=("Has_Drug_Info","any"))
            .reset_index()
            .sort_values(["n_samples","max_COSMIC"], ascending=False)
        )
        stated_pos_hotspots = pos_hotspots[pos_hotspots["Gene_Primary"].isin(STATED_GENES)].copy()
    else:
        summary_gene = pd.DataFrame(columns=["Gene_Primary","n_mutations","n_samples","max_COSMIC"])
        common_hotspots = pd.DataFrame(columns=["Gene_Primary","HGVS_Protein","n_samples","total_obs","max_COSMIC"])
        actionable = pd.DataFrame(columns=[])
        stated_actionable = pd.DataFrame(columns=[])
        pos_hotspots = pd.DataFrame(columns=["Gene_Primary","AA_Pos","n_samples","variants","max_COSMIC","any_drug"])
        stated_pos_hotspots = pd.DataFrame(columns=["Gene_Primary","AA_Pos","n_samples","variants","max_COSMIC","any_drug"])

    # RUN_INFO sheet
    run_info = pd.DataFrame({
        "key": [
            "run_timestamp","engine","input_dir","output_dir","files_count",
            "vaf_min","depth_min","alt_min","cosmic_min","popaf_max","require_pass"
        ],
        "value": [
            dt.datetime.now().isoformat(timespec="seconds"),
            choose_excel_engine() or "csv_only",
            os.path.abspath(INPUT_DIR),
            os.path.abspath(OUTPUT_DIR),
            len(excel_files),
            VAF_MIN, MIN_TOTAL_DEPTH, MIN_ALT_COUNT, COSMIC_MIN_COUNT, POP_AF_MAX, REQUIRE_PASS
        ]
    })
    files_df = pd.DataFrame({"input_files": excel_files})

    # Write Excel (engine auto-detect; if none, skip Excel)
    ENGINE = choose_excel_engine()
    if ENGINE:
        out_xlsx = os.path.join(OUTPUT_DIR, "consolidated_hotspots.xlsx")
        with pd.ExcelWriter(out_xlsx, engine=ENGINE) as writer:
            # Per-sample sheets
            for sample, parts in per_file_results.items():
                parts["all_filtered"].to_excel(writer, sheet_name=f"{sample[:28]}_ALL", index=False)
                parts["target"].to_excel(writer, sheet_name=f"{sample[:28]}_TARGET", index=False)
                parts["other_onco"].to_excel(writer, sheet_name=f"{sample[:28]}_OTHER", index=False)
            # Combined & summaries (ALWAYS write)
            combined.to_excel(writer, sheet_name="ALL_SAMPLES_FILTERED", index=False)
            summary_gene.to_excel(writer, sheet_name="SUMMARY_BY_GENE", index=False)
            common_hotspots.to_excel(writer, sheet_name="COMMON_HOTSPOTS", index=False)
            actionable.to_excel(writer, sheet_name="ACTIONABLE_VARIANTS", index=False)
            stated_actionable.to_excel(writer, sheet_name="STATED_GENES_ACTIONABLE", index=False)
            pos_hotspots.to_excel(writer, sheet_name="POSITION_HOTSPOTS", index=False)
            stated_pos_hotspots.to_excel(writer, sheet_name="STATED_POSITION_HOTSPOTS", index=False)
            run_info.to_excel(writer, sheet_name="RUN_INFO", index=False)
            files_df.to_excel(writer, sheet_name="INPUT_FILES", index=False)
        print(f"[DONE] Excel: {out_xlsx}")
    else:
        print("[WARN] No Excel engine found; wrote CSVs only. Install XlsxWriter or openpyxl to get Excel output.")

    # Summary CSVs (ALWAYS write)
    def write_csv(df, name):
        df.to_csv(os.path.join(OUTPUT_DIR, f"{name}.csv"), index=False)

    write_csv(combined, "ALL_SAMPLES_FILTERED")
    write_csv(summary_gene, "SUMMARY_BY_GENE")
    write_csv(common_hotspots, "COMMON_HOTSPOTS")
    write_csv(actionable, "ACTIONABLE_VARIANTS")
    write_csv(stated_actionable, "STATED_GENES_ACTIONABLE")
    write_csv(pos_hotspots, "POSITION_HOTSPOTS")
    write_csv(stated_pos_hotspots, "STATED_POSITION_HOTSPOTS")
    write_csv(run_info, "RUN_INFO")
    write_csv(files_df, "INPUT_FILES")

    # Markdown summary for stated genes (actionable only)
    md_path = os.path.join(OUTPUT_DIR, "SUMMARY.md")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write(build_summary_md(stated_actionable))
    print(f"[DONE] CSVs + SUMMARY.md in: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
