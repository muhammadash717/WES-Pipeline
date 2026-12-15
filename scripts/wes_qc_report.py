#!/usr/bin/env python3
"""
wes_qc_pdf_report.py - Whole-exome sequencing (WES) QC report: PDF + TXT.

Inputs : BAM or CRAM (coordinate-sorted, duplicates marked), VCF (plain or .gz),
         exome-kit BED (and reference FASTA for CRAM / VerifyBamID2).
Outputs: <outdir>/<sample>_QC.txt  tab-separated metrics for downstream parsing
         <outdir>/<sample>_QC.pdf  human-readable report with figures

Metrics
  Alignment : samtools flagstat / stats (mapped %, duplicate rate, properly paired,
              read length, insert size) + % of reads overlapping the target.
  Coverage  : per-base depth over the (merged) target BED -> mean/median depth,
              % bases >= 1/5/10/20/30/50/100X, fold-80 base penalty.
  Genes     : optional (--gene-tsv). Per-gene % of bases covered at >= --gene-min-depth,
              drawn as one progress-style box per gene.
  Variants  : counts, Ti/Tv, het/hom (pure-python VCF parse).
  Copy no.  : port of calc_cn.R. Reads are counted by 5' end per kit BED interval (or per
              fixed window, --cn-regions tiles) -> <sample>_cn_data.tsv,
              <sample>_cn_chrom_summary.tsv and two plots in the PDF.
  Identity  : sex from chrX/chrY read density (same logic as gender_determination.py),
              optional contamination (VerifyBamID2) and expected-sex check.

Every metric is compared against a baseline (pass / warn / fail). The defaults live in
SPECS below; override any of them with --baseline my_baseline.json
(see --dump-baseline for the JSON layout).

Gene TSV (--gene-tsv): one row per gene interval (e.g. per exon); a gene may have many rows
but is drawn once. Columns: gene, chrom, start, end (header row recommended; recognised
names: gene/symbol/name, chrom/chr/contig, start, end/stop). Without a header the columns are
detected (two adjacent integer columns = start,end; the other two = chrom and gene).
Positions are 1-based inclusive unless --gene-tsv-zero-based is given.

The txt file always lists every metric. Some rows are hidden from the PDF tables only
(S(..., pdf=False) in SPECS) - they are still computed, still counted in the overall status
and still written to the txt, so downstream parsers keep working.
"""

import argparse
import collections
import concurrent.futures as cf
import datetime
import gzip
import io
import json
import math
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from xml.sax.saxutils import escape as xml_escape

SCRIPTS = os.path.dirname(os.path.realpath(__file__))
PIPELINE_DIR = os.path.dirname(SCRIPTS)
DEFAULT_SAMTOOLS = f"{PIPELINE_DIR}/tools/samtools-1.22.1/samtools"
COV_THRESHOLDS = (1, 5, 10, 20, 30, 50, 100)
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
STD_CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]


class QCError(Exception):
    pass


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


# =============================================================================
# Metric specifications = baseline (defaults) + display info
#   min/max      : PASS range (inclusive; None = open ended)
#   warn_min/max : outside the PASS range but inside this range -> WARN, else FAIL
#                  (None = same as the PASS bound, i.e. no WARN band on that side)
#   Metrics without min/max are informational only.
#   `ref` text is what appears in the REFERENCE column (txt and pdf).
#   Reference strings of the original wes_qc.py metrics were kept verbatim.
#   `label` is the row name in the PDF tables (txt rows are named by `txt`/`key`).
#   pdf=False hides the row from the PDF tables only; the metric is still computed, still
#   counts towards the overall status and is still written to the txt file.
# =============================================================================
def S(key, label, section, unit="", dec=None, ref="", min=None, max=None,
      warn_min=None, warn_max=None, txt=None, pdf=True):
    return dict(key=key, txt=txt or key, label=label, section=section, unit=unit, dec=dec,
                ref=ref, min=min, max=max, warn_min=warn_min, warn_max=warn_max, pdf=pdf)


AL, CV, VR, ID = "Sequencing & Alignment", "Depth & Coverage", "Variant Calling", "Sex Check"

SPECS = [
    # ---- alignment -------------------------------------------------------
    S("flagstat_total_reads", "Total reads", AL),
    S("flagstat_mapped_reads", "Mapped reads", AL),
    S("flagstat_mapped_percent", "% Mapped reads", AL, "%", 2, "> 95%", min=95, warn_min=90),
    S("properly_paired_percent", "% Properly paired reads", AL, "%", 2),
    S("flagstat_duplicates", "Duplicate reads", AL),
    S("dup_rate_percent", "% Duplicate reads", AL, "%", 2, "< 20%", max=20, warn_max=30),
    S("mean_read_length", "Mean read length", AL, "", 1, pdf=False),
    S("mean_insert_size", "Mean insert size", AL, "", 1, pdf=False),
    S("on_target_read_percent", "% Reads overlapping target", AL, "%", 2, "> 60%",
      min=60, warn_min=40, pdf=False),
    # ---- coverage --------------------------------------------------------
    S("bases_counted_for_cov", "Target bases analysed", CV),
    S("mean_coverage", "Mean target depth", CV, "X", 3, "> 40-80X", min=40, warn_min=30),
    S("median_coverage", "Median target depth", CV, "X", 1),
    S("pct_bases_ge_1", "% Target bases \u2265 1X", CV, "%", 3),
    S("pct_bases_ge_5", "% Target bases \u2265 5X", CV, "%", 3),
    S("pct_bases_ge_10", "% Target bases \u2265 10X", CV, "%", 3),
    S("pct_bases_ge_20", "% Target bases \u2265 20X", CV, "%", 3, "> 90-95%", min=90, warn_min=80),
    S("pct_bases_ge_30", "% Target bases \u2265 30X", CV, "%", 3),
    S("pct_bases_ge_50", "% Target bases \u2265 50X", CV, "%", 3),
    S("pct_bases_ge_100", "% Target bases \u2265 100X", CV, "%", 3),
    S("fold_80_base_penalty", "Fold-80 base penalty", CV, "", 2, "< 2.5", max=2.5, warn_max=3.5),
    # ---- variants --------------------------------------------------------
    S("total_variants", "Total variants", VR, "", None, "between 30K and 50K",
      min=30000, max=50000, warn_min=24000, warn_max=60000),
    S("snv_count", "SNVs", VR),
    S("indel_count", "Indels", VR),
    S("mnp_complex_count", "MNP / complex / symbolic alleles", VR),
    S("multiallelic_sites", "Multi-allelic sites", VR),
    S("filtered_variants", "Records failing FILTER", VR),
    S("het_count", "Heterozygous genotypes", VR, pdf=False),
    S("hom_alt_count", "Homozygous-alt genotypes", VR, pdf=False),
    S("ti_tv", "Ti/Tv ratio", VR, "", 4, "between 2 and 3.5", min=2, max=3.5,
      warn_min=1.8, warn_max=3.8),
    S("het_hom", "Het/Hom ratio", VR, "", 4, "between 1 and 2.5", min=1, max=2.5,
      warn_min=0.8, warn_max=3.0),
    S("dbsnp_percent", "% Sites with an ID", VR, "%", 2, pdf=False),
    # ---- identity --------------------------------------------------------
    S("verifybamid_freemix_percent", "% Contamination", ID, "", 3, "< 3%",
      max=3, warn_max=5, pdf=False),
    S("x_aut", "chrX relative dosage", ID, "", 4, "male < 0.72 < female", txt="X/Aut"),
    S("y_aut", "chrY relative dosage", ID, "", 4, "male > 0.05, female < 0.01", txt="Y/Aut"),
    S("log_xy","X/Y density ratio (log)", ID, "", 4, "male < 1.84 < female",
      txt="log10(X/Y)"),
    S("gender", "Predicted Sex", ID, txt="Gender"),
    S("sex_chr_flag", "Sex-chromosome aneuploidy screen", ID, "", None, "NONE"),
    S("expected_sex", "Expected sex", ID),
]
SPEC_BY_KEY = {s["key"]: s for s in SPECS}

# Row order of the original QC txt (kept first so existing parsers keep working);
# everything else is appended after it.
LEGACY_ORDER = [
    "flagstat_total_reads", "flagstat_mapped_reads", "flagstat_mapped_percent",
    "flagstat_duplicates", "dup_rate_percent", "mean_coverage", "pct_bases_ge_1",
    "pct_bases_ge_5", "pct_bases_ge_10", "pct_bases_ge_20", "pct_bases_ge_30",
    "bases_counted_for_cov", "total_variants", "snv_count", "indel_count", "ti_tv", "het_hom",
    "verifybamid_freemix_percent", "x_aut", "y_aut", "log_xy", "gender",
]


def auto_ref(spec):
    lo, hi, u = spec["min"], spec["max"], spec["unit"]
    if lo is not None and hi is not None:
        return f"between {lo:g} and {hi:g}{u}"
    if lo is not None:
        return f"> {lo:g}{u}"
    if hi is not None:
        return f"< {hi:g}{u}"
    return ""


def apply_baseline(path):
    """Override thresholds from a JSON file {metric_key: {min,max,warn_min,warn_max,ref}}."""
    with open(path) as fh:
        data = json.load(fh)
    for key, over in data.items():
        if key.startswith("_"):
            continue
        if key not in SPEC_BY_KEY:
            raise QCError(f"--baseline: unknown metric '{key}' (valid: {', '.join(SPEC_BY_KEY)})")
        spec = SPEC_BY_KEY[key]
        bounds_changed = False
        for f in ("min", "max", "warn_min", "warn_max"):
            if f in over:
                spec[f] = over[f]
                bounds_changed = True
        if "ref" in over:
            spec["ref"] = over["ref"]
        elif bounds_changed:
            spec["ref"] = auto_ref(spec)


def dump_baseline():
    out = {"_comment": "Edit/remove entries as needed. Use null for an open bound. "
                       "If you change bounds without giving 'ref', the REFERENCE text is regenerated."}
    for s in SPECS:
        if s["min"] is not None or s["max"] is not None:
            out[s["key"]] = {k: s[k] for k in ("ref", "min", "max", "warn_min", "warn_max")}
    return json.dumps(out, indent=2)


def evaluate(spec, value):
    """-> PASS / WARN / FAIL / INFO / NA"""
    has_rule = spec["min"] is not None or spec["max"] is not None
    if value is None:
        return "NA"
    if not has_rule or isinstance(value, str):
        return "INFO"
    lo, hi = spec["min"], spec["max"]
    if (lo is None or value >= lo) and (hi is None or value <= hi):
        return "PASS"
    wlo = spec["warn_min"] if spec["warn_min"] is not None else lo
    whi = spec["warn_max"] if spec["warn_max"] is not None else hi
    if (wlo is None or value >= wlo) and (whi is None or value <= whi):
        return "WARN"
    return "FAIL"


def fmt_value(spec, v, pretty=False):
    if v is None:
        return "NA"
    if isinstance(v, str):
        return v
    unit = spec["unit"]
    if isinstance(v, (int,)) and not isinstance(v, bool):
        s = f"{v:,}" if pretty else str(v)
    elif isinstance(v, float) and math.isinf(v):
        s = "inf" if v > 0 else "-inf"
    else:
        d = spec["dec"]
        if d is None:
            s = f"{v:,.0f}" if pretty else str(v)
        elif pretty:
            s = f"{v:,.{2 if unit in ('%', 'X') else d}f}"
        else:
            s = str(round(v, d))
    return s + unit


# =============================================================================
# Small helpers
# =============================================================================
def run(cmd, **kw):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding="utf-8", errors="replace", text=True, **kw)
    if p.returncode != 0:
        raise QCError(f"command failed (exit {p.returncode}): {' '.join(map(str, cmd))}\n"
                      f"{p.stderr.strip()[-1500:]}")
    return p.stdout


def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="ignore")
    return open(path, "r", encoding="utf-8", errors="ignore")


def resolve_tool(cli_value, default_path, *names):
    if cli_value:
        if os.path.isfile(cli_value) and os.access(cli_value, os.X_OK):
            return cli_value
        found = shutil.which(cli_value)
        if found:
            return found
        raise QCError(f"tool not found: {cli_value}")
    if default_path and os.path.isfile(default_path) and os.access(default_path, os.X_OK):
        return default_path
    for n in names:
        found = shutil.which(n)
        if found:
            return found
    return None


def extract_name_and_format(s):
    s = s.split('_')[0]

    match = re.search(r'\d', s)
    idx = match.start()
    id_part = s[idx::]

    # Split camel case (e.g., AhmedFathElbab → Ahmed Fath Elbab)
    name_part = s[:idx]
    name_words = re.findall(r'[A-Z][a-z]*', name_part)
    formatted_name = ' '.join(name_words)

    return formatted_name, id_part


def is_cram(path):
    return path.lower().endswith(".cram")


def ref_args(reference):
    return ["--reference", reference] if reference else []


# =============================================================================
# BAM / CRAM alignment-level metrics
# =============================================================================
def ensure_index(samtools, aln, threads, reference=None):
    stem = os.path.splitext(aln)[0]
    if is_cram(aln):
        exts = (aln + ".crai", stem + ".crai", aln + ".csi", stem + ".csi")
    else:
        exts = (aln + ".bai", stem + ".bai", aln + ".csi", stem + ".csi")
    for cand in exts:
        if os.path.isfile(cand):
            return
    log(f"Alignment index not found, indexing {aln}")
    run([samtools, "index", "-@", str(threads)] + ref_args(reference) + [aln])


def bam_header_info(samtools, aln, reference=None):
    sample = None
    for line in run([samtools, "view", "-H"] + ref_args(reference) + [aln]).splitlines():
        if line.startswith("@RG"):
            m = re.search(r"\tSM:([^\t]+)", line)
            if m:
                sample = m.group(1)
                break
    return sample


def read_idxstats(samtools, aln, reference=None):
    rows = []
    for line in run([samtools, "idxstats"] + ref_args(reference) + [aln]).splitlines():
        p = line.split("\t")
        if len(p) >= 4 and p[0] != "*":
            rows.append((p[0], int(p[1]), int(p[2]), int(p[3])))
    return rows


_FS_LINE = re.compile(r"^(\d+) \+ (\d+) (.*)$")


def parse_flagstat(text):
    d = {}
    for line in text.splitlines():
        m = _FS_LINE.match(line.strip())
        if not m:
            continue
        rest = m.group(3)
        key = rest.split(" (")[0].strip()
        d[key] = int(m.group(1))
        pm = re.search(r"\(([\d.]+)%", rest)
        if pm:
            d[key + "_pct"] = float(pm.group(1))
    return d


def alignment_metrics(samtools, aln, threads, reference=None):
    fs = parse_flagstat(run([samtools, "flagstat", "-@", str(threads)] + ref_args(reference) + [aln]))
    total = fs.get("in total")
    primary = fs.get("primary", total)
    mapped = fs.get("primary mapped", fs.get("mapped"))
    dups = fs.get("primary duplicates", fs.get("duplicates"))
    out = {
        "flagstat_total_reads": total,
        "flagstat_mapped_reads": mapped,
        "flagstat_mapped_percent": (mapped / primary * 100.0) if primary and mapped is not None else None,
        "flagstat_duplicates": dups,
        "dup_rate_percent": (dups / mapped * 100.0) if mapped and dups is not None else None,
        "properly_paired_percent": fs.get("properly paired_pct"),
        "_non_dup_mapped": (mapped - dups) if mapped is not None and dups is not None else None,
    }
    return out


def stats_metrics(samtools, aln, threads, reference=None):
    sn = {}
    for line in run([samtools, "stats", "-@", str(threads)] + ref_args(reference) + [aln]).splitlines():
        if line.startswith("SN\t"):
            p = line.split("\t")
            sn[p[1].rstrip(":")] = p[2]
    def num(k):
        try:
            return float(sn[k])
        except (KeyError, ValueError):
            return None
    ins = num("insert size average")
    return {"mean_read_length": num("average length"),
            "mean_insert_size": ins if ins else None}


def count_on_target(samtools, aln, bed, threads, reference=None):
    # -F 0xF04: drop unmapped, secondary, QC-fail, duplicate and supplementary records
    out = run([samtools, "view", "-c", "-F", "0xF04", "-@", str(threads)]
              + ref_args(reference) + ["-L", bed, aln])
    return int(out.strip())


# =============================================================================
# Target BED + coverage
# =============================================================================
ATOM_THRESHOLDS = (1, 10, 20, 30)      # per-atom / per-gene depth thresholds
GENE_PLOT_MAX = 400                     # more genes than this -> the box plot shows the lowest-covered ones only
GENE_PLOT_COLS = 10                     # boxes per row in the gene plot


def merge_intervals(ivs):
    ivs = sorted(ivs)
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [(s, e) for s, e in out]


def read_bed(path, contig_order):
    """Read the kit BED. Returns (segments, dropped_bp, dropped_contigs).
    segments: sorted list of (contig_index, start, end, None) using the BAM/CRAM header contig order
    (4th field = gene slot, unused for the kit BED); intervals on contigs that are not in the
    alignment header are dropped."""
    order = {c: i for i, c in enumerate(contig_order)}
    segs, dropped = [], collections.OrderedDict()
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split("\t") if "\t" in line else line.split()
            if len(p) < 3:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            if e <= s:
                continue
            if p[0] in order:
                segs.append((order[p[0]], s, e, None))
            else:
                dropped.setdefault(p[0], []).append((s, e))
    segs.sort(key=lambda t: (t[0], t[1], t[2]))
    dropped_bp = sum(e - s for ivs in dropped.values() for s, e in merge_intervals(ivs))
    return segs, dropped_bp, list(dropped)


_GENE_COL_ALIASES = {
    "gene": ("gene", "genes", "gene_name", "gene_symbol", "symbol", "hgnc", "hgnc_symbol", "name"),
    "chrom": ("chrom", "chr", "chromosome", "contig", "seqname", "seqid", "chromosome_name"),
    "start": ("start", "chromstart", "begin", "exon_start", "start_position", "txstart"),
    "end": ("end", "chromend", "stop", "exon_end", "end_position", "txend"),
}
_GENE_COL_WORDS = {"start": ("start",), "end": ("end", "stop"), "chrom": ("chrom", "chr", "contig"),
                   "gene": ("gene", "symbol")}
_CHROM_LIKE = re.compile(r"^(chr)?([0-9]{1,2}|X|Y|M|MT)$", re.I)


def _is_int(x):
    return re.fullmatch(r"\d+", x.strip().replace(",", "")) is not None


def _gene_header_columns(fields):
    """Header row -> {gene, chrom, start, end: column index}; QCError if one is missing."""
    norm = [re.sub(r"[^a-z0-9]+", "_", f.lower()).strip("_") for f in fields]
    cols = {}
    for kind in ("start", "end", "chrom", "gene"):
        used = set(cols.values())
        hit = next((i for i, h in enumerate(norm) if i not in used and h in _GENE_COL_ALIASES[kind]), None)
        if hit is None:      # looser match, e.g. "Exon region start (bp)"
            hit = next((i for i, h in enumerate(norm) if i not in used
                        and any(w in h.split("_") or h.startswith(w) for w in _GENE_COL_WORDS[kind])), None)
        if hit is None:
            raise QCError(f"--gene-tsv: no '{kind}' column found in the header ({', '.join(fields)}). "
                          f"Expected columns: gene, chrom, start, end.")
        cols[kind] = hit
    return cols


def _gene_headerless_columns(fields, contig_order):
    """No header row: exactly four columns, two adjacent integers are start,end, the other two are
    chrom (looks like a contig name) and gene."""
    if len(fields) != 4:
        raise QCError(f"--gene-tsv: no header row and {len(fields)} column(s); without a header the file needs "
                      f"exactly 4 columns (gene, chrom, start, end in any order). Add a header row "
                      f"(gene<TAB>chrom<TAB>start<TAB>end) to be explicit.")
    known = set(contig_order)
    for i in (2, 1, 0):
        if not (_is_int(fields[i]) and _is_int(fields[i + 1])):
            continue
        rest = [j for j in range(4) if j not in (i, i + 1)]
        chrom = [j for j in rest if fields[j] in known or _CHROM_LIKE.match(fields[j])]
        gene = [j for j in rest if not _is_int(fields[j]) and j not in chrom[:1]]
        if chrom and gene and len(rest) == 2:
            return {"start": i, "end": i + 1, "chrom": chrom[0], "gene": gene[0]}
    raise QCError("--gene-tsv: could not tell which columns are chrom/start/end/gene. "
                  "Add a header row: gene<TAB>chrom<TAB>start<TAB>end")


def read_gene_tsv(path, contig_order, zero_based=False):
    """Read a gene TSV (one row per gene interval, e.g. per exon).
    Returns (segments, gene_order, notes)."""
    order = {c: i for i, c in enumerate(contig_order)}

    def contig_index(c):
        if c in order:
            return order[c]
        alt = c[3:] if c.lower().startswith("chr") else "chr" + c
        return order.get(alt)

    cols, segs, seen, no_contig, bad = None, [], collections.OrderedDict(), collections.Counter(), 0
    with open_maybe_gz(path) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            fields = [f.strip() for f in (line.split("\t") if "\t" in line else line.split())]
            if cols is None:
                hashed = line.startswith("#")
                fields[0] = fields[0].lstrip("#").strip()
                if not any(_is_int(f) for f in fields):
                    try:
                        cols = _gene_header_columns(fields)
                    except QCError:
                        if hashed:
                            continue
                        raise
                    continue
                cols = _gene_headerless_columns(fields, contig_order)
            elif line.startswith("#"):
                continue
            if len(fields) <= max(cols.values()):
                bad += 1
                continue
            gene, chrom = fields[cols["gene"]], fields[cols["chrom"]]
            if not (_is_int(fields[cols["start"]]) and _is_int(fields[cols["end"]])) or not gene:
                bad += 1
                continue
            a_, b_ = (int(fields[cols[k]].replace(",", "")) for k in ("start", "end"))
            s0, e0 = (a_, b_) if zero_based else (a_ - 1, b_)
            if e0 <= s0 or s0 < 0:
                bad += 1
                continue
            seen.setdefault(gene, 0)
            ci = contig_index(chrom)
            if ci is None:
                no_contig[chrom] += 1
                continue
            seen[gene] += 1
            segs.append((ci, s0, e0, gene))
    notes = []
    if bad:
        notes.append(f"--gene-tsv: {bad} row(s) skipped (missing columns, non-numeric or empty positions).")
    if no_contig:
        notes.append(f"--gene-tsv: {sum(no_contig.values())} interval(s) on contig(s) absent from the alignment header "
                     f"were ignored: {', '.join(list(no_contig)[:5])}{'...' if len(no_contig) > 5 else ''}")
    gene_order = [g for g, n in seen.items() if n > 0]
    lost = [g for g, n in seen.items() if n == 0]
    if lost:
        notes.append(f"{len(lost)} gene(s) in --gene-tsv have no interval on an alignment contig and are not shown: "
                     f"{', '.join(lost[:8])}{'...' if len(lost) > 8 else ''}")
    if not segs:
        raise QCError("--gene-tsv: no usable gene intervals (check the chromosome names against the alignment header)")
    segs.sort(key=lambda t: (t[0], t[1], t[2]))
    return segs, gene_order, notes


def merge_segments(segs):
    """-> [(contig_index, start, end)] merged (overlapping or adjacent intervals joined)."""
    out = []
    for ci, s, e, _ in segs:
        if out and out[-1][0] == ci and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([ci, s, e])
    return [tuple(x) for x in out]


def build_atoms(segs):
    """Split the target into disjoint pieces ('atoms'), each tagged with the genes covering it."""
    atoms = []
    by_ci = collections.defaultdict(list)
    for ci, s, e, g in segs:
        by_ci[ci].append((s, 1, g))
        by_ci[ci].append((e, -1, g))
    for ci in sorted(by_ci):
        ev = sorted(by_ci[ci], key=lambda t: t[0])
        active, genes, i, n = 0, collections.Counter(), 0, len(ev)
        while i < n:
            pos = ev[i][0]
            while i < n and ev[i][0] == pos:
                _, d, g = ev[i]
                active += d
                if g is not None:
                    genes[g] += d
                    if genes[g] == 0:
                        del genes[g]
                i += 1
            if active > 0 and i < n:
                atoms.append((ci, pos, ev[i][0], tuple(genes)))
    return atoms


def contig_offsets(lengths):
    """Global 1-based coordinate offsets so (contig, pos) -> one sortable integer."""
    offs, acc = [], 0
    for L in lengths:
        offs.append(acc)
        acc += L + 1
    return offs


def write_bed_chunks(merged, names, n_chunks, tmpdir, prefix="target"):
    """Write merged intervals to <= n_chunks BED files of similar size. Returns [(path, [intervals])]."""
    total = sum(e - s for _, s, e in merged)
    per_chunk = max(1, math.ceil(total / max(1, n_chunks)))
    chunks, cur, acc = [], [], 0
    for iv in merged:
        cur.append(iv)
        acc += iv[2] - iv[1]
        if acc >= per_chunk:
            chunks.append(cur)
            cur, acc = [], 0
    if cur:
        chunks.append(cur)
    out = []
    for k, ivs in enumerate(chunks):
        p = os.path.join(tmpdir, f"{prefix}_chunk_{k}.bed")
        with open(p, "w") as fh:
            for ci, s, e in ivs:
                fh.write(f"{names[ci]}\t{s}\t{e}\n")
        out.append((p, ivs))
    return out


def depth_worker(samtools, aln, bed_chunk, min_mapq, min_baseq, collapse_overlap,
                 contig_names, offsets, atom_gs, atom_ge, reference=None):
    """Run `samtools depth -a` on one BED chunk and aggregate it in numpy."""
    import numpy as np
    from itertools import islice
    off_by_name = {n.encode(): o for n, o in zip(contig_names, offsets)}
    n_at = len(atom_gs)
    sums = np.zeros(n_at)
    nb = np.zeros(n_at, dtype=np.int64)
    ge = np.zeros((len(ATOM_THRESHOLDS), n_at), dtype=np.int64)
    hist = np.zeros(1, dtype=np.int64)

    cmd = [samtools, "depth", "-a", "-b", bed_chunk, "-Q", str(min_mapq), "-q", str(min_baseq)]
    if collapse_overlap:
        cmd.append("-s")
    cmd += ref_args(reference) + [aln]
    with tempfile.TemporaryFile() as err:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err)
        while True:
            lines = list(islice(proc.stdout, 1_000_000))
            if not lines:
                break
            tok = b"".join(lines).split()
            chrom = np.array(tok[0::3])
            pos = np.array(tok[1::3]).astype(np.int64)
            dep = np.array(tok[2::3]).astype(np.int64)
            cuts = np.concatenate(([0], np.flatnonzero(chrom[1:] != chrom[:-1]) + 1, [len(chrom)]))
            g = pos.copy()
            for a_, b_ in zip(cuts[:-1], cuts[1:]):
                g[a_:b_] += off_by_name[bytes(chrom[a_])]
            idx = np.searchsorted(atom_gs, g, side="right") - 1
            idx_c = np.clip(idx, 0, None)
            ok = (idx >= 0) & (g <= atom_ge[idx_c])
            idx, dep = idx_c[ok], dep[ok]
            sums += np.bincount(idx, weights=dep, minlength=n_at)
            nb += np.bincount(idx, minlength=n_at)
            for k, t in enumerate(ATOM_THRESHOLDS):
                ge[k] += np.bincount(idx[dep >= t], minlength=n_at)
            bc = np.bincount(dep)
            if len(bc) > len(hist):
                hist = np.concatenate((hist, np.zeros(len(bc) - len(hist), dtype=np.int64)))
            hist[:len(bc)] += bc
        proc.stdout.close()
        rc = proc.wait()
        if rc != 0:
            err.seek(0)
            raise QCError(f"samtools depth failed (exit {rc}): {err.read().decode(errors='replace')[-1500:]}")
    return hist, sums, nb, ge


def plan_depth(segs, contig_names, offsets, n_chunks, tmpdir, prefix):
    """Split `segs` into disjoint atoms and <= n_chunks BED chunks for parallel `samtools depth`."""
    import numpy as np
    merged = merge_segments(segs)
    atoms = build_atoms(segs)
    a_gs = np.array([offsets[ci] + s + 1 for ci, s, _, _ in atoms], dtype=np.int64)
    a_ge = np.array([offsets[ci] + e for ci, _, e, _ in atoms], dtype=np.int64)
    chunks = write_bed_chunks(merged, contig_names, n_chunks, tmpdir, prefix)
    starts = [int(np.searchsorted(a_gs, offsets[ivs[0][0]] + ivs[0][1] + 1, side="left")) for _, ivs in chunks]
    starts[0] = 0
    return {"merged": merged, "atoms": atoms, "a_gs": a_gs, "a_ge": a_ge, "chunks": chunks,
            "bounds": list(zip(starts, starts[1:] + [len(atoms)])),
            "bp": sum(e - s for _, s, e in merged)}


def submit_depth(pool, plan, samtools, aln, a, contig_names, offsets, reference=None):
    return [pool.submit(depth_worker, samtools, aln, path, a.min_mapq, a.min_baseq, a.collapse_mate_overlap,
                        contig_names, offsets, plan["a_gs"][i0:i1], plan["a_ge"][i0:i1], reference)
            for (path, _), (i0, i1) in zip(plan["chunks"], plan["bounds"])]


def merge_depth(parts):
    """Combine depth_worker results -> (depth_histogram, per_atom_sum, per_atom_bases, per_atom_ge)."""
    import numpy as np
    hist = np.zeros(max(len(p_[0]) for p_ in parts), dtype=np.int64)
    for h_, *_ in parts:
        hist[:len(h_)] += h_
    return (hist, np.concatenate([p_[1] for p_ in parts]), np.concatenate([p_[2] for p_ in parts]),
            np.hstack([p_[3] for p_ in parts]))


def gene_table(atoms, sums, nb, ge, order=None):
    """Aggregate per-atom depth into per-gene statistics (each gene base counted once)."""
    acc = {}
    sums_l, nb_l, ge_l = sums.tolist(), nb.tolist(), ge.T.tolist()
    for i, (_, _, _, genes) in enumerate(atoms):
        for gname in genes:
            r = acc.get(gname)
            if r is None:
                r = acc[gname] = [0.0, 0] + [0] * len(ATOM_THRESHOLDS)
            r[0] += sums_l[i]
            r[1] += nb_l[i]
            for k, v in enumerate(ge_l[i]):
                r[2 + k] += v
    rows = []
    for gname, r in acc.items():
        if r[1] == 0:
            continue
        row = {"gene": gname, "bases": r[1], "mean_depth": r[0] / r[1]}
        for k, t in enumerate(ATOM_THRESHOLDS):
            row[f"pct_ge_{t}"] = r[2 + k] / r[1] * 100.0
        rows.append(row)
    if order:
        rank = {g: i for i, g in enumerate(order)}
        rows.sort(key=lambda x: rank.get(x["gene"], len(rank)))
    else:
        rows.sort(key=lambda x: x["gene"])
    return rows


def region_bins(atoms, sums, nb, contig_names, bin_bp):
    """Mean target depth per genomic window. -> list of (contig_index, window_start, mean_depth, bases)"""
    import numpy as np
    ci = np.array([a[0] for a in atoms], dtype=np.int64)
    win = np.array([a[1] for a in atoms], dtype=np.int64) // bin_bp
    key = ci * 10_000_000 + win
    uk, inv = np.unique(key, return_inverse=True)
    s = np.bincount(inv, weights=sums)
    n = np.bincount(inv, weights=nb)
    return [(int(k // 10_000_000), int(k % 10_000_000) * bin_bp, float(si / ni), int(ni))
            for k, si, ni in zip(uk, s, n) if ni > 0]


def coverage_metrics(hist):
    import numpy as np
    depths = np.array(sorted(hist), dtype=np.int64)
    counts = np.array([hist[d] for d in depths], dtype=np.int64)
    total = int(counts.sum())
    if total == 0:
        raise QCError("no target bases were counted - check that BED contigs match the alignment (chr prefix?)")
    out = {"bases_counted_for_cov": total,
           "mean_coverage": float((depths * counts).sum() / total)}
    cum = np.cumsum(counts)
    out["median_coverage"] = int(depths[np.searchsorted(cum, 0.5 * total)])
    for t in COV_THRESHOLDS:
        out[f"pct_bases_ge_{t}"] = float(counts[depths >= t].sum() / total * 100.0)
    nz = depths >= 1
    nz_total = int(counts[nz].sum())
    if nz_total:
        mean_nz = float((depths[nz] * counts[nz]).sum() / nz_total)
        cum_nz = np.cumsum(counts[nz])
        p20 = int(depths[nz][np.searchsorted(cum_nz, 0.2 * nz_total)])
        out["fold_80_base_penalty"] = mean_nz / p20 if p20 else None
    else:
        out["fold_80_base_penalty"] = None
    return out


# =============================================================================
# Copy Number estimation (Python port of calc_cn.R)
#   * a read is counted in an interval if its 5' end falls inside it (forward strand:
#     leftmost aligned base; reverse strand: rightmost), as bamsignals::bamCount does
#   * only the MAPQ filter applies: duplicate, secondary, supplementary and QC-fail
#     reads ARE counted, and each mate of a pair counts separately
#   * intervals are the BED rows as given (not merged), or fixed windows over the genome
#   * chromosomes 1-22, X, Y, in alignment header order
# A region is (chrom, start, end, strand, extra_columns), 1-based inclusive (as in R).
# =============================================================================
_CIGAR_REF = re.compile(rb"(\d+)[MDN=X]")


def cn_r_num(x):
    """Number as R's write.table prints it: <= 15 significant digits, scientific only when shorter."""
    x = float(x)
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == 0:
        return "0"
    mantissa, exp = ("%.14e" % x).split("e")
    mantissa = mantissa.rstrip("0").rstrip(".")
    exp = int(exp)
    n_sig = len(mantissa.lstrip("-").replace(".", ""))
    sci = "%se%+03d" % (mantissa, exp)
    fixed = "%.*f" % (max(0, n_sig - 1 - exp), x)
    return fixed if len(fixed) <= len(sci) else sci


def cn_mean(values):
    return math.fsum(values) / len(values) if len(values) else float("nan")


def cn_tile_genome(chroms, lengths, width):
    return [(c, s, min(s + width - 1, lengths[c]), "*", ())
            for c in chroms
            for s in range(1, lengths[c] + 1, width)]


def cn_read_bed(path, chroms):
    """BED3 to BED6, like rtracklayer::import. Returns (regions, extra_column_names)."""
    keep = set(chroms)
    rows, n_cols = [], None
    with open_maybe_gz(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t") if "\t" in line else line.split()
            if n_cols is None:
                n_cols = len(f)
            if f[0] not in keep:
                continue
            f += ["."] * (6 - len(f))
            extra = []
            if n_cols >= 4:
                extra.append("NA" if f[3] == "." else f[3])
            if n_cols >= 5:
                try:
                    extra.append("NA" if f[4] == "." else cn_r_num(f[4]))
                except ValueError:
                    extra.append(f[4])
            strand = f[5] if n_cols >= 6 and f[5] in ("+", "-") else "*"
            rows.append((f[0], int(f[1]) + 1, int(f[2]), strand, tuple(extra)))
    return rows, ["name", "score"][:max(0, min(n_cols or 3, 5) - 3)]


def cn_count_worker(samtools, aln, chrom, starts, ends, mapq, reference=None):
    """Count read 5' ends of one chromosome in the intervals [starts, ends] (1-based inclusive)."""
    import numpy as np
    from array import array
    positions = array("q")                      # 0-based 5' end of every read passing MAPQ
    ref_len = {}                                # CIGAR -> reference bases consumed
    cmd = [samtools, "view", "-q", str(mapq)] + ref_args(reference) + [aln, chrom]
    with tempfile.TemporaryFile() as err:
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err)
        for line in proc.stdout:
            f = line.split(b"\t", 6)            # qname flag rname pos mapq cigar rest
            pos = int(f[3]) - 1
            if int(f[1]) & 16:                  # reverse strand: 5' end is the rightmost base
                n = ref_len.get(f[5])
                if n is None:
                    n = ref_len[f[5]] = sum(int(v) for v in _CIGAR_REF.findall(f[5]))
                pos += max(n, 1) - 1
            positions.append(pos)
        proc.stdout.close()
        if proc.wait() != 0:
            err.seek(0)
            raise QCError(f"samtools view failed: {err.read().decode(errors='replace')[-1500:]}")
    pos = np.sort(np.array(positions, dtype=np.int64))
    return (np.searchsorted(pos, np.asarray(ends, dtype=np.int64))
            - np.searchsorted(pos, np.asarray(starts, dtype=np.int64) - 1))


def compute_cn_data(samtools, aln, contig_names, contigs, bed=None, interval_kb=50,
                    mapq=59, threads=1, reference=None):
    """Copy number per interval and per chromosome. bed=None -> windows of interval_kb.
    Returns None if there is nothing to count."""
    import numpy as np
    lengths = dict(contigs)
    chroms = [c for c in contig_names
              if re.search(r"^chr[0-9XY]+\Z|^[0-9XY]+\Z", c)] or list(contig_names)
    if bed:
        regions, extra_names = cn_read_bed(bed, chroms)
    else:
        regions, extra_names = cn_tile_genome(chroms, lengths, interval_kb * 1000), []
    regions = [r for r in regions if r[2] - r[1] + 1 > 0]
    if not regions:
        return None

    by_chrom = collections.OrderedDict()
    for i, region in enumerate(regions):
        by_chrom.setdefault(region[0], []).append(i)
    counts = np.zeros(len(regions), dtype=np.float64)
    with cf.ProcessPoolExecutor(max_workers=max(1, min(threads, len(by_chrom))),
                                mp_context=multiprocessing.get_context("spawn")) as pool:
        jobs = [(idx, pool.submit(cn_count_worker, samtools, aln, chrom,
                                  [regions[i][1] for i in idx], [regions[i][2] for i in idx],
                                  mapq, reference))
                for chrom, idx in by_chrom.items()]
        for idx, job in jobs:
            counts[idx] = job.result()

    total_reads = counts.sum()
    if total_reads <= 0:
        return None
    start = np.array([r[1] for r in regions], dtype=np.int64)
    width = np.array([r[2] for r in regions], dtype=np.int64) - start + 1
    length_kb = width / 1000
    cpm = (counts / length_kb) / (total_reads / 1e6)
    copy_number = (cpm / cn_mean(cpm[cpm > 0])) * 2
    labels = np.array([r[0] for r in regions])
    present = set(by_chrom)

    return {
        "regions": regions, "extra_names": extra_names, "counts": counts,
        "length_kb": length_kb, "cpm": cpm, "labels": labels,
        "midpoint_mb": (start + width / 2) / 1e6, "copy_number": copy_number,
        "chrom_summary": [(c, cn_mean(copy_number[labels == c])) for c in chroms if c in present],
    }


def write_cn_tables(cn, data_path, summary_path):
    """The two tables of calc_cn.R (<prefix>_data.tsv and <prefix>_chrom_summary.tsv)."""
    header = ["seqnames", "start", "end", "width", "strand", *cn["extra_names"],
              "counts", "length_kb", "cpm", "copy_number", "midpoint_Mb"]
    columns = ("counts", "length_kb", "cpm", "copy_number", "midpoint_mb")
    with open(data_path, "w", newline="\n") as fh:
        fh.write("\t".join(header) + "\n")
        for i, (chrom, start, end, strand, extra) in enumerate(cn["regions"]):
            fh.write("\t".join([chrom, str(start), str(end), str(end - start + 1), strand, *extra,
                                *(cn_r_num(cn[k][i]) for k in columns)]) + "\n")
    with open(summary_path, "w", newline="\n") as fh:
        fh.write("seqnames\tmean_cn\n")
        for chrom, mean_cn in cn["chrom_summary"]:
            fh.write(f"{chrom}\t{cn_r_num(mean_cn)}\n")


# =============================================================================
# VCF
# =============================================================================
def vcf_variant_stats(path, sample=None):
    c = collections.Counter()
    idx, samples = 9, []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line[0] == "#":
                if line.startswith("#CHROM"):
                    samples = line.rstrip("\n").split("\t")[9:]
                    if sample:
                        if sample not in samples:
                            raise QCError(f"--vcf-sample '{sample}' not in VCF samples {samples}")
                        idx = 9 + samples.index(sample)
                    elif len(samples) > 1:
                        log(f"WARNING: VCF has {len(samples)} samples; using the first ({samples[0]}). "
                            f"Use --vcf-sample to choose.")
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            if (f[6] if len(f) > 6 else ".") not in ("PASS", "."):
                c["filtered"] += 1
                continue
            ref = f[3].upper()
            alts = [a.upper() for a in f[4].split(",")]

            # ---- genotype -> which ALT alleles are carried -------------------------
            carried = list(range(1, len(alts) + 1))
            if len(f) > idx and len(f) > 8 and "GT" in f[8].split(":"):
                vals = f[idx].split(":")
                gi = f[8].split(":").index("GT")
                gt = vals[gi] if gi < len(vals) else "."
                al = [int(a) for a in re.split(r"[/|]", gt) if a.isdigit()]
                if not al:
                    c["gt_missing"] += 1
                else:
                    carried = sorted({a for a in al if 0 < a <= len(alts)})
                    if not carried:
                        continue                       # hom-ref record: not a variant
                    if len(set(al)) > 1:
                        c["het"] += 1
                    else:
                        c["hom_alt"] += 1              # includes haploid (hemizygous) calls
            else:
                c["gt_missing"] += 1

            c["total"] += 1
            if f[2] not in (".", ""):
                c["with_id"] += 1
            if len(alts) > 1:
                c["multiallelic"] += 1

            # ---- classify carried alleles ---------------------------------------
            for i in carried:
                a = alts[i - 1]
                if a == "*" or a.startswith("<") or "[" in a or "]" in a:
                    c["mnp_complex"] += 1
                elif len(ref) == 1 and len(a) == 1:
                    if ref in COMPLEMENT and a in COMPLEMENT and ref != a:
                        c["snv"] += 1
                        if (ref, a) in (("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")):
                            c["ti"] += 1
                        else:
                            c["tv"] += 1
                    else:
                        c["mnp_complex"] += 1
                elif len(a) > len(ref) and a.startswith(ref):
                    c["ins"] += 1
                elif len(a) < len(ref) and ref.startswith(a):
                    c["del"] += 1
                else:
                    c["mnp_complex"] += 1

    return {
        "total_variants": c["total"],
        "filtered_variants": c["filtered"],
        "snv_count": c["snv"],
        "indel_count": c["ins"] + c["del"],
        "ins_count": c["ins"],
        "del_count": c["del"],
        "mnp_complex_count": c["mnp_complex"],
        "multiallelic_sites": c["multiallelic"],
        "het_count": c["het"],
        "hom_alt_count": c["hom_alt"],
        "ti_tv": c["ti"] / c["tv"] if c["tv"] else None,
        "het_hom": c["het"] / c["hom_alt"] if c["hom_alt"] else None,
        "dbsnp_percent": (c["with_id"] / c["total"] * 100.0) if c["with_id"] else None,
    }


# =============================================================================
# Sex determination (same thresholds / voting as gender_determination.py)
# =============================================================================
def determine_sex(idxstats):
    norm = lambda c: c[3:] if c.lower().startswith("chr") else c
    length, mapped = {}, {}
    a_len = a_map = 0
    for c, L, m, _ in idxstats:
        n = norm(c)
        length[n], mapped[n] = L, m
        if n.isdigit() and 1 <= int(n) <= 22:
            a_len += L
            a_map += m
    if "X" not in length or a_len == 0:
        return {"x_aut": None, "y_aut": None, "log_xy": None, "gender": None, "sex_chr_flag": None}
    x_den = mapped["X"] / length["X"]
    y_den = mapped.get("Y", 0) / length["Y"] if length.get("Y") else 0.0
    a_den = a_map / a_len
    x_aut = x_den / a_den if a_den else 0.0
    y_aut = y_den / a_den if a_den else 0.0
    if y_den > 0 and x_den > 0:
        log_xy = math.log10(x_den / y_den)
    elif y_den > 0:
        log_xy = float("-inf")
    else:
        log_xy = float("inf")

    male = int(x_aut < 0.72) + int(y_aut > 0.05) + int(log_xy < 1.84)
    female = int(x_aut > 0.72) + int(y_aut < 0.01) + int(log_xy > 1.84)
    if male > female:
        gender = "MALE"
    elif female > male:
        gender = "FEMALE"
    else:
        gender = "MALE" if x_aut < 0.72 else "FEMALE"

    flag = "NONE"
    if x_aut < 0.72 and y_aut < 0.01:
        flag = "Turner (45,X) suspected: low X/Aut and Y/Aut"
    elif x_aut > 0.72 and y_aut > 0.05:
        flag = "Klinefelter (47,XXY) suspected: high X/Aut with Y present"
    elif x_aut < 0.72 and y_aut > 0.12:
        flag = "Jacob's (47,XYY) suspected: high Y/Aut"
    return {"x_aut": x_aut, "y_aut": y_aut, "log_xy": log_xy, "gender": gender, "sex_chr_flag": flag}


# =============================================================================
# Contamination (optional; VerifyBamID2 needs an SVD resource panel + reference)
# =============================================================================
def run_verifybamid(exe, aln, bed, svd_prefix, reference, threads, tmpdir):
    out_prefix = os.path.join(tmpdir, "verifybamid")
    cmd = [exe, "--SVDPrefix", svd_prefix, "--Reference", reference, "--BamFile", aln,
           "--NumThread", str(threads), "--Output", out_prefix]
    if bed:
        cmd += ["--BedPath", bed]
    run(cmd)
    return parse_selfsm(out_prefix + ".selfSM")


def parse_selfsm(path):
    """FREEMIX (fraction 0-1 in VerifyBamID2 .selfSM) -> percent."""
    with open(path) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    header = [h.lstrip("#") for h in lines[0]]
    if "FREEMIX" not in header or len(lines) < 2:
        raise QCError(f"FREEMIX not found in {path}")
    return float(lines[1][header.index("FREEMIX")]) * 100.0


# =============================================================================
# Notes / findings
# =============================================================================
def build_findings(R):
    m, st = R["metrics"], R["status"]
    f = lambda k: fmt_value(SPEC_BY_KEY[k], m.get(k), pretty=True)
    items = []   # (level, html)
    for spec in SPECS:
        k = spec["key"]
        if k in ("gender", "sex_chr_flag"):
            continue
        if st.get(k) in ("FAIL", "WARN"):
            ref = f" (reference: {spec['ref']})" if spec["ref"] else ""
            items.append((st[k], f"<b>{xml_escape(spec['label'])}</b>: {xml_escape(f(k))}{xml_escape(ref)}"))

    p20, p1, mean = m.get("pct_bases_ge_20"), m.get("pct_bases_ge_1"), m.get("mean_coverage")
    if st.get("pct_bases_ge_20") in ("FAIL", "WARN") and st.get("mean_coverage") == "PASS":
        fold = m.get("fold_80_base_penalty")
        items.append(("NOTE",
            f"Mean depth ({mean:.1f}X) is adequate but only {p20:.1f}% of target bases reach 20X: "
            f"coverage is uneven (median {m['median_coverage']}X"
            + (f", fold-80 penalty {fold:.2f}" if fold else "") +
            "). Check capture uniformity and that the BED matches the exome kit used."))
    if p1 is not None and p1 < 95:
        items.append(("NOTE",
            f"{100 - p1:.1f}% of target bases have no coverage at all. Verify that the BED belongs to the "
            f"kit and reference build used; regions outside the real capture design inflate this."))
    if st.get("total_variants") in ("FAIL", "WARN") and st.get("pct_bases_ge_20") in ("FAIL", "WARN"):
        items.append(("NOTE", "The low variant count may reflect the reduced callable (\u226520X) fraction of the target."))
    if st.get("gender") == "FAIL":
        items.append(("FAIL", f"Predicted sex ({m['gender']}) does not match the expected sex "
                              f"({m['expected_sex']}): possible sample swap."))
    flag = m.get("sex_chr_flag")
    if flag and flag != "NONE":
        items.append(("WARN", f"Sex-chromosome screen: {xml_escape(flag)}. Read-density heuristic only; "
                              f"confirm with CNV analysis / karyotype."))
    for w in R.get("warnings", []):
        items.append(("NOTE", xml_escape(w)))
    return items


# =============================================================================
# Figures (matplotlib) -> PNG bytes
# =============================================================================
C_DATA, C_REF, C_TXT = "#2f6db5", "#c2410c", "#374151"
C_MALE, C_FEMALE = "#dce8f7", "#fbd5e5"     # sex-check zone shading
C_BAND = "#eeeeee"

def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#9ca3af", "axes.labelcolor": C_TXT, "text.color": C_TXT,
                         "xtick.color": C_TXT, "ytick.color": C_TXT})
    return plt


def _png(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=220, bbox_inches="tight")
    buf.seek(0)
    w, h = fig.get_size_inches()
    return buf


def fig_coverage(hist, m):
    import numpy as np
    plt = _plt()
    maxd = max(hist)
    dense = np.zeros(maxd + 1)
    for d, c in hist.items():
        dense[d] = c
    total = dense.sum()
    ge = dense[::-1].cumsum()[::-1] / total * 100
    mean = m["mean_coverage"]
    xmax = int(min(maxd, max(100, math.ceil(mean * 2.5 / 10) * 10)))

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.5))
    x = np.arange(xmax + 1)
    a1.plot(x, ge[:xmax + 1], color=C_DATA, lw=1.6)
    for t in [20]:
        if t <= xmax:
            a1.plot([t, t], [0, ge[t]], ls=":", color="#9ca3af", lw=0.9)
            a1.plot([t], [ge[t]], "o", color=C_DATA, ms=3.5)
            a1.annotate(f"({t}X, {ge[t]:.1f}%)", (t, ge[t]), xytext=(4, 2), textcoords="offset points", fontsize=7)
    ref = SPEC_BY_KEY["pct_bases_ge_20"]["min"]
    if ref is not None:
        a1.plot([20], [ref], marker=".", color=C_REF, ms=6, mew=1.5, ls="none", label=f"reference: {ref:g}% at 20X")
        a1.legend(frameon=False, loc="upper right", fontsize=6.5)
    a1.set_xlim(0, xmax)
    a1.set_ylim(0, 101)
    a1.set_xlabel("Depth (X)")
    a1.set_ylabel("% of target bases with depth ≥ X")
    a1.set_title("Cumulative coverage", fontsize=8.5, loc="left", fontweight="bold")

    w = 2
    n_bins = xmax // w + 1
    padded = np.zeros(n_bins * w)
    padded[:min(len(padded), xmax + 1)] = dense[:min(len(padded), xmax + 1)]
    frac = padded.reshape(n_bins, w).sum(axis=1) / total * 100
    a2.bar(np.arange(n_bins) * w, frac, width=w, align="edge", color=C_DATA, lw=0)
    a2.axvline(mean, color=C_REF, lw=1.2, label=f"mean: {mean:.1f}X")
    a2.axvline(m["median_coverage"], color=C_REF, lw=1.2, ls="--", label=f"median: {m['median_coverage']}X")
    a2.legend(frameon=False, fontsize=6.5)
    a2.set_xlim(0, xmax)
    a2.set_xlabel("Depth (X)")
    a2.set_ylabel(f"% of target bases")
    over = dense[xmax + 1:].sum() / total * 100
    ttl = "Depth distribution"
    a2.set_title(ttl, fontsize=8.5, loc="left", fontweight="bold")
    fig.tight_layout()
    return _png(fig)


def fig_regions(regions, contigs, bin_bp, mean):
    """Mean target depth per genomic window, chromosomes laid end to end."""
    import numpy as np
    plt = _plt()
    main_rx = re.compile(r"^(chr)?([0-9]+|X|Y|M|MT)$")
    used = sorted({r[0] for r in regions})
    main = [ci for ci in used if main_rx.match(contigs[ci][0])]
    used = main or used
    off, acc = {}, 0
    for ci in used:
        off[ci] = acc
        acc += contigs[ci][1]
    pts = [(ci, off[ci] + (st + min(st + bin_bp, contigs[ci][1])) / 2, d)
           for ci, st, d, _ in regions if ci in off]
    fig, ax = plt.subplots(figsize=(7.0, 2.4))
    shades = [C_DATA, "#8fb3de"]
    ymax = 0
    for k, ci in enumerate(used):
        if k % 2:   # every second chromosome is grey, the others stay white
            ax.axvspan(off[ci], off[ci] + contigs[ci][1], facecolor=C_BAND, edgecolor="none", zorder=0)
        xs = [x for c, x, _ in pts if c == ci]
        ys = [y for c, _, y in pts if c == ci]
        if xs:
            ax.plot(xs, ys, "-o", color=shades[k % 2], ms=2.6, lw=0.6)
            ymax = max(ymax, max(ys))
    ax.axhline(mean, color=C_REF, ls="--", lw=1, label=f"sample mean: {mean:.1f}X")
    ax.axhline(20, color="#6b7280", ls=":", lw=0.9, label="reference: 20X")
    ys_all = np.array([y for _, _, y in pts]) if pts else np.array([mean])
    top = max(np.percentile(ys_all, 99) * 1.5, mean * 1.5, 25)
    ax.set_ylim(0, top)
    clipped = int((ys_all > top).sum())
    ax.set_xlim(0, acc)
    ax.set_xticks([off[ci] + contigs[ci][1] / 2 for ci in used])
    ax.set_xticklabels([re.sub(r"^chr", "", contigs[ci][0]) for ci in used], fontsize=6.5,
                       rotation=0 if len(used) <= 30 else 90)
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel("Mean target depth (X)")
    ttl = f"Depth per {bin_bp / 1e6:g} Mb window (target regions only)"
    if clipped and clipped > 10:
        ttl += f" – {clipped} window(s) above axis"
    ax.set_title(ttl, fontsize=8.5, loc="left", fontweight="bold")
    ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    fig.tight_layout()
    return _png(fig)


def fig_sex(m):
    plt = _plt()
    fig, axes = plt.subplots(3, 1, figsize=(7.0, 3.1))
    lx = m["log_xy"]
    finite = lx is not None and math.isfinite(lx)
    x_lo = min(0.0, lx - 0.3) if finite else 0.0
    x_hi = max(3.5, lx * 1.15) if finite else 3.5
    specs = [
        (axes[0], m["x_aut"], "chrX relative dosage", 0.0, max(1.6, m["x_aut"] * 1.15),
         [(None, 0.72, C_MALE, "male (1X)"), (0.72, None, C_FEMALE, "female (2X)")]),
        (axes[1], m["y_aut"], "chrY relative dosage", 0.0, max(0.2, m["y_aut"] * 1.2),
         [(None, 0.01, C_FEMALE, "female (no Y)"), (0.01, 0.05, C_BAND, ""),
          (0.05, None, C_MALE, "male (1Y)")]),
        (axes[2], lx, "X/Y density ratio (log)", x_lo, x_hi,
         [(None, 1.84, C_MALE, "male (more Y)"), (1.84, None, C_FEMALE, "female (little / no Y)")]),
    ]
    for ax, val, title, xmin, xmax, zones in specs:
        span = xmax - xmin
        for lo, hi, col, lab in zones:
            lo_ = xmin if lo is None else lo
            hi_ = xmax if hi is None else hi
            ax.axvspan(lo_, hi_, color=col, lw=0)
            if (hi_ - lo_) / span > 0.08:
                ax.text((lo_ + hi_) / 2, 0.18, lab, ha="center", va="center", fontsize=6.5, color="#6b7280")
        if val is not None and math.isfinite(val):
            xpos, label = val, f"{val:.4f}"
        else:  # no Y reads at all -> ratio is infinite; park the marker at the edge
            xpos = xmax - 0.04 * span if (val is None or val > 0) else xmin + 0.04 * span
            label = "inf (no Y reads)" if (val is None or val > 0) else "-inf"
        ax.plot([xpos], [0.62], marker="v", color="#111827", ms=8, ls="none")
        ax.annotate(label, (xpos, 0.62), xytext=(0, 8), textcoords="offset points",
                    ha="right" if xpos > xmax - 0.1 * span else "center", fontsize=7.5, fontweight="bold")
        ax.set_xlim(xmin, xmax)
        ax.set_ylim(0, 1.15)
        ax.set_yticks([])
        ax.set_ylabel(title, rotation=0, ha="right", va="center", fontsize=7.5)
        ax.spines["left"].set_visible(False)
    fig.tight_layout()
    return _png(fig)


def _cn_loess(x, y, grid, span=1.0):
    """Local quadratic regression with tricube weights (R loess, degree 2)."""
    import numpy as np
    n = len(x)
    q = min(n, int(math.floor(n * span)))
    fit = np.full(len(grid), np.nan)
    for j, g in enumerate(grid):
        dx = x - g
        dist = np.abs(dx)
        h = np.partition(dist, q - 1)[q - 1] * max(1.0, span)
        if h <= 0:
            continue
        sw = np.sqrt(np.clip(1 - (dist / h) ** 3, 0, None) ** 3)
        u = dx / h
        design = np.column_stack([sw, sw * u, sw * u * u])
        fit[j] = np.linalg.lstsq(design, sw * y, rcond=None)[0][0]
    return fit


def _cn_facet_dims(n):
    """(columns, rows) as chosen by ggplot2::facet_wrap."""
    if n <= 3:
        return n, 1
    if n <= 6:
        return (n + 1) // 2, 2
    if n <= 12:
        return (n + 2) // 3, 3
    rows = math.ceil(math.sqrt(n))
    return math.ceil(n / rows), rows


def _cn_style_axes(ax):
    """Approximates ggplot2::theme_bw."""
    ax.set_axisbelow(True)
    ax.grid(True, color="#EBEBEB", linewidth=0.5)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#333333")
        spine.set_linewidth(0.6)
    ax.tick_params(labelsize=7, color="#333333", labelcolor="#4D4D4D", width=0.6)


def _cn_hlines(ax, levels):
    for level in levels:
        ax.axhline(level, color="red", alpha=0.9, linewidth=0.64, linestyle=(0, (4, 4)))


def _cn_png(fig):
    # no bbox_inches="tight": keeps the exact figure size, like ggsave at 300 dpi
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=300)
    buf.seek(0)
    return buf


def fig_cn_profile(cn_data, aln_basename):
    """Plot 1 of calc_cn.R: faceted per-chromosome copy number scatter + loess trend."""
    import numpy as np
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import MaxNLocator
    plt = _plt()
    chroms = [c for c, _ in cn_data["chrom_summary"]]
    ncol, nrow = _cn_facet_dims(len(chroms))
    with plt.style.context("default"):          # independent of the report's figure style
        fig, axes = plt.subplots(nrow, ncol, figsize=(7, 5.5), sharey=True,
                                 squeeze=False, layout="constrained")
        flat = axes.ravel()
        for ax, chrom in zip(flat, chroms):
            sel = cn_data["labels"] == chrom
            x, y = cn_data["midpoint_mb"][sel], cn_data["copy_number"][sel]
            ok = np.isfinite(y)
            ax.scatter(x[ok], y[ok], s=0.85, linewidths=0, alpha=0.2,
                       c=np.where(y[ok] > 5, "#8B8B00", "#D3D3D3"))
            _cn_hlines(ax, (1.3, 2.7))
            smooth = ok & (y >= 0.3)
            if len(np.unique(x[smooth])) >= 4:
                grid = np.linspace(x[smooth].min(), x[smooth].max(), 80)
                ax.plot(grid, _cn_loess(x[smooth], y[smooth], grid), color="blue", linewidth=0.64)
            _cn_style_axes(ax)
            ax.xaxis.set_major_locator(MaxNLocator(4))
            ax.set_ylim(-0.3, 6.3)
            ax.set_yticks([0, 2, 4, 6])
            ax.add_patch(Rectangle((0, 1), 1, 0.18, transform=ax.transAxes, facecolor="#ecf0f1",
                                   edgecolor="#333333", linewidth=0.6, clip_on=False))
            ax.text(0.5, 1.09, chrom, transform=ax.transAxes, ha="center", va="center", fontsize=7)
            ax.set_title(" ", fontsize=7, pad=4)      # reserves room for the strip
        for ax in flat[len(chroms):]:
            ax.set_visible(False)
        # fig.suptitle(f"Copy Number Profile: {aln_basename}", x=0.01, ha="left", fontsize=13)
        fig.supxlabel("Position (Mbp)", fontsize=9)
        fig.supylabel("Estimated Copy Number", fontsize=9)
        buf = _cn_png(fig)
        plt.close(fig)
    return buf


def fig_cn_chromosomes(cn_data, aln_basename):
    """Plot 2 of calc_cn.R: bar chart of mean copy number per chromosome."""
    import numpy as np
    plt = _plt()
    chroms = [c.replace('chr','') for c, _ in cn_data["chrom_summary"]]
    means = [v for _, v in cn_data["chrom_summary"]]
    with plt.style.context("default"):
        fig, ax = plt.subplots(figsize=(7, 3.8), layout="constrained")
        x = np.arange(len(chroms))
        ax.bar(x, np.nan_to_num(means), width=0.9, color="#3498db", edgecolor="black", linewidth=1.0)
        for xi, v in zip(x, means):
            if math.isfinite(v) and v <= 4.2:
                ax.text(xi, v + 0.03, cn_r_num(round(float(v), 2)), ha="center", va="bottom", fontsize=5.7)
        _cn_hlines(ax, (1.5, 2.5))
        _cn_style_axes(ax)
        ax.set_xticks(x, chroms)
        ax.set_xlim(-0.6, len(chroms) - 0.4)
        ax.set_ylim(-0.2, 4.2)
        ax.set_yticks([0, 1, 2, 3, 4])
        # ax.set_title(f"Mean Copy Number per Chromosome:  {aln_basename}", loc="left", fontsize=11)
        ax.set_xlabel("Chromosome", fontsize=9)
        ax.set_ylabel("Estimated Copy Number", fontsize=9)
        buf = _cn_png(fig)
        plt.close(fig)
    return buf


def _cov_cmap():
    """Red -> orange -> amber -> green. Stops are bunched towards 100% because almost every gene of a
    good exome sits above 90% and those differences are the ones worth seeing."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(
        "cov", [(0.0, "#d9534f"), (0.5, "#ea8f3a"), (0.8, "#f2c94c"), (0.95, "#9ad37f"), (1.0, "#4caf6a")])


def _pct_label(v):
    """One decimal, truncated rather than rounded so a gene is never shown as 100% unless it is."""
    if v >= 100:
        return "100%"
    return f"{math.floor(v * 10 + 1e-9) / 10:.1f}%"


def fig_gene_boxes(rows, min_depth, cols=GENE_PLOT_COLS, max_genes=GENE_PLOT_MAX, rows_per_fig=10):
    """One box per gene, filled left-to-right like a progress bar up to the % of the gene's bases with
    depth >= min_depth, and coloured by that same %.
    -> (list of PNG buffers, genes_shown, genes_total). Genes keep the order of `rows` (the input TSV);
    beyond `max_genes` only the lowest-covered genes are drawn."""
    import numpy as np
    from matplotlib.patches import Rectangle
    plt = _plt()
    key = f"pct_ge_{min_depth}"
    total = len(rows)
    sel = list(rows)
    if total > max_genes:
        sel = sorted(rows, key=lambda r: (r[key], r["mean_depth"]))[:max_genes]
    if not sel:
        return [], 0, total
    cmap = _cov_cmap()
    cell_w, cell_h, leg_h = 7.0 / cols, 0.40, 0.80          # inches
    gx, gy = 0.04 / cell_w, 0.05 / cell_h                    # box gaps as a fraction of a cell
    bufs = []
    for k in range(0, len(sel), cols * rows_per_fig):
        part = sel[k:k + cols * rows_per_fig]
        nrows = math.ceil(len(part) / cols)
        H = nrows * cell_h + leg_h
        fig = plt.figure(figsize=(7.0, H))
        ax = fig.add_axes([0, leg_h / H, 1, nrows * cell_h / H])
        ax.set_xlim(0, cols)
        ax.set_ylim(nrows, 0)
        ax.axis("off")
        w, h = 1 - gx, 1 - gy
        for i, r in enumerate(part):
            row, col = divmod(i, cols)
            x0, y0 = col + gx / 2, row + gy / 2
            frac = max(0.0, min(1.0, r[key] / 100.0))
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="#eef0f3", edgecolor="none"))
            if frac > 0:
                ax.add_patch(Rectangle((x0, y0), w * frac, h, facecolor=cmap(frac), edgecolor="none"))
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="none", edgecolor="#9ca3af", lw=0.5))
            name = r["gene"] if len(r["gene"]) <= 12 else r["gene"][:11] + "\u2026"
            fs = 6.6 if len(name) <= 6 else 5.8 if len(name) <= 9 else 5.0
            ax.text(x0 + w / 2, y0 + h * 0.36, name, ha="center", va="center", fontsize=fs,
                    fontweight="bold", color="#111827")
            ax.text(x0 + w / 2, y0 + h * 0.74, _pct_label(r[key]), ha="center", va="center", fontsize=5.4,
                    color="#111827")
        lg = fig.add_axes([0.30, 0.42 / H, 0.40, 0.12 / H])
        lg.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap, extent=[0, 100, 0, 1])
        lg.set_yticks([])
        ticks = [0, 50, 80, 100]
        lg.set_xticks(ticks)
        lg.set_xticklabels([f"{t}%" for t in ticks], fontsize=5.5)
        lg.tick_params(axis="x", length=2, pad=1.5)
        for sp in lg.spines.values():
            sp.set_edgecolor("#9ca3af")
            sp.set_linewidth(0.5)
        fig.text(0.5, 0.64 / H, f"% of the gene's bases covered at \u2265 {min_depth}X", ha="center",
                 va="bottom", fontsize=6.3)
        bufs.append(_png(fig))
        plt.close(fig)
    return bufs, len(sel), total


# =============================================================================
# PDF (reportlab)
# =============================================================================
STATUS_COLORS = {          # (background, text)
    "PASS": ("#d9f2dd", "#14532d"),
    "WARN": ("#fdecc8", "#7a4b00"),
    "FAIL": ("#fbd5d5", "#7f1d1d"),
    "INFO": ("#eef0f3", "#4b5563"),
    "NA":   ("#eef0f3", "#4b5563"),
    "NOTE": ("#e0ecfb", "#1e3a8a"),
}


def build_methods(R):
    """Content of the 'Methods & definitions' section.
    -> (methods, definitions)
       methods     [(bold_lead, text)]   plain text, escaped by the caller
       definitions [(section, [(term, text)])]  only metrics that are shown in the PDF tables"""
    info = R["info"]
    shown = {s["key"] for s in R["specs_in_report"] if s.get("pdf", True)}
    has_genes = bool(R.get("genes"))
    d = R.get("gene_min_depth", 20)
    meth = [
        ("Inputs",
         f"Coordinate-sorted, duplicate-marked BAM/CRAM, VCF and the exome-kit BED ({info['samtools_version']}). "
         f"Overlapping and adjacent BED intervals are merged so that every target base is counted once "
         f"({info['target_mb']:.1f} Mb of target after merging). BED intervals on contigs that are not in the "
         f"alignment header are ignored."),
        ("Reads",
         "Read counts come from samtools flagstat. The mapped and duplicate percentages use primary alignments "
         "only, so secondary and supplementary records do not inflate them."),
        ("Coverage",
         f"samtools depth -a is run over the merged target, so every target base is reported, including bases "
         f"with no reads ({info['depth_filters']}). Unmapped, secondary, QC-fail and duplicate reads are not "
         f"counted (samtools depth defaults). Mean depth, median depth and every % of bases at \u2265 N X "
         f"are computed over all target bases, zero-depth bases included."),
        ("Depth across the genome",
         f"Target segments are grouped into {R['bin_bp'] / 1e6:g} Mb windows by start position. Each point is "
         f"the mean depth of the target bases in one window; chromosomes are laid end to end and alternate "
         f"in two shades."),
        ("Copy number estimate",
         f"Reads with MAPQ \u2265 {R.get('cn_mapq', 59)} are counted by their 5' end in each "
         f"{R.get('cn_unit', 'interval')} on chromosomes 1\u201322, X and Y; duplicate, secondary and "
         "supplementary reads are included. Counts are divided by interval length and total counted reads, "
         "then scaled so that the mean of the non-zero intervals is a copy number of 2."),
    ]
    if has_genes:
        meth.append(
            ("Gene coverage",
             f"Genes and their intervals come from {info['gene_tsv']}. All intervals of a gene (for example its "
             f"exons) are merged so each base counts once, and the gene is drawn once. samtools depth -a is run "
             f"over these intervals with the same filters, independently of the kit BED, so a gene base outside "
             f"the kit's target counts as uncovered. A gene's coverage is the % of its bases with depth "
             f"\u2265 {d}X; the box fill and its colour both show this value. Genes keep the order of the file."))
    meth += [
        ("Variants",
         "Only records with FILTER = PASS or '.' are analysed; the others are counted as records failing FILTER. "
         "In a multi-sample VCF the chosen sample column is used. A record is a variant site when the sample's "
         "genotype carries at least one ALT allele; hom-ref records are ignored, and records without a GT are "
         "counted with all their ALT alleles. SNV, indel and MNP counts and Ti/Tv are per ALT allele carried by "
         "the sample."),
        ("Sex Check",
         "Reads mapped to chrX and chrY are divided by chromosome length and compared with the same density on "
         "chromosomes 1\u201322 (samtools idxstats on the whole alignment, not limited to the target). Sex is the "
         "majority vote of chrX relative dosage, chrY relative dosage, and X/Y density ratio (log)."),
        ("Status",
         "PASS: inside the reference range. WARN: outside it but inside the warning band set in the baseline. "
         "FAIL: beyond the warning band. INFO: reported without a threshold. NA: not available. The overall "
         "verdict is FAIL if any metric fails, otherwise WARN if any warns, otherwise PASS. Reference ranges are "
         "the pipeline defaults unless --baseline is used; they are indicative and best tuned on the lab's own "
         "runs of the same exome kit."),
    ]
    hidden = [s["label"] for s in R["specs_in_report"]
              if not s.get("pdf", True) and R["status"].get(s["key"]) in ("PASS", "WARN", "FAIL")]
    if hidden:
        lead, txt = meth[-1]
        meth[-1] = (lead, txt + " Also assessed, and counted in the verdict, but not listed in the tables "
                              "(see the txt file): " + ", ".join(hidden) + ".")

    ge = lambda t: f"Percentage of target bases with a depth of at least {t} reads."
    defs = [
        ("Sequencing & Alignment", [
            (("flagstat_total_reads",), "Total reads",
             "All records in the alignment (samtools flagstat \"in total\"), secondary and supplementary alignments "
             "included if present."),
            (("flagstat_mapped_reads",), "Mapped reads", "Primary alignments that are mapped."),
            (("flagstat_mapped_percent",), "% Mapped reads", "Mapped reads divided by primary reads, \u00d7 100."),
            (("properly_paired_percent",), "% Properly paired reads",
             "Percentage of reads flagged as properly paired by the aligner (both mates mapped, expected "
             "orientation and insert size), as reported by flagstat."),
            (("flagstat_duplicates",), "Duplicate reads",
             "Primary reads flagged as duplicates (SAM flag 0x400): PCR or optical copies marked by the "
             "duplicate-marking step."),
            (("dup_rate_percent",), "% Duplicate reads",
             "Duplicate reads divided by mapped reads, \u00d7 100. High values mean low library complexity; "
             "duplicates are excluded from depth."),
        ]),
        ("Depth & Coverage", [
            (("mean_coverage",), "Mean target depth",
             "Sum of per-base depth over the target divided by the number of target bases; bases with no reads "
             "count as 0."),
            (("median_coverage",), "Median target depth", "Depth of the middle target base (zero-depth bases included)."),
            (tuple(f"pct_bases_ge_{t}" for t in COV_THRESHOLDS), "% Target bases \u2265 N X",
             ge("N") + " 20X is a commonly used minimum depth for confident variant calling."),
            (("fold_80_base_penalty",), "Fold-80 base penalty",
             "Mean depth divided by the 20th-percentile depth, both over bases with depth \u2265 1: the extra "
             "sequencing needed to bring 80% of covered bases up to the mean. 1 is perfectly even; higher "
             "means less uniform capture."),
        ]),
        ("Gene coverage plot", [
            (("__genes__",), "% of gene bases covered",
             f"Share of a gene's bases (all its intervals merged, each base once) with depth \u2265 {d}X. It "
             f"sets both the filled length and the colour of the gene's box."),
        ]),
        ("Variant Calling", [
            (("total_variants",), "Total variants",
             "Records with FILTER PASS (or '.') where the sample carries at least one ALT allele."),
            (("snv_count",), "SNVs", "Carried ALT alleles that replace one base with another."),
            (("indel_count",), "Indels",
             "Carried ALT alleles that insert or delete bases relative to REF (one allele is a prefix of the other)."),
            (("mnp_complex_count",), "MNP / complex / symbolic alleles",
             "Carried alleles that are neither SNVs nor simple indels: multi-base substitutions, complex "
             "replacements, spanning deletions (*), symbolic (<...>) and breakend alleles."),
            (("multiallelic_sites",), "Multi-allelic sites", "Sites listing more than one ALT allele."),
            (("filtered_variants",), "Records failing FILTER",
             "Records whose FILTER is neither PASS nor '.'; they are left out of every other variant metric."),
            (("ti_tv",), "Ti/Tv ratio",
             "Transitions (A>G, G>A, C>T, T>C) divided by transversions among carried SNV alleles. Exomes "
             "typically sit close to 3; random errors push it towards 0.5, so low values suggest false positives."),
            (("het_hom",), "Het/Hom ratio",
             "Heterozygous divided by homozygous-alt genotypes (haploid ALT calls count as homozygous). "
             "Values far outside the range can reflect contamination or sample mixing (high), consanguinity "
             "(low) or ancestry."),
        ]),
        ("Sex Check", [
            (("x_aut",), "chrX relative dosage",
             "Reads per base on chrX divided by reads per base on chromosomes 1\u201322. Roughly 0.5 for XY "
             "and 1 for XX samples; the cut-off is 0.72."),
            (("y_aut",), "chrY relative dosage",
             "The same ratio for chrY: male above 0.05, female below 0.01, indeterminate in between."),
            (("log_xy",), "X/Y density ratio (log)",
             "log10 of chrX read density divided by chrY read density: male below 1.84, female above. "
             "Infinite when no read maps to chrY."),
            (("gender",), "Predicted sex",
             "Majority of the three calls above; a tie is decided by chrX relative dosage."),
            (("sex_chr_flag",), "Sex-chromosome aneuploidy screen",
             "Read-density heuristic: Turner (45,X) if X-dosage < 0.72 and Y-dosage < 0.01; Klinefelter "
             "(47,XXY) if X-dosage > 0.72 and Y-dosage > 0.05; 47,XYY if X-dosage < 0.72 and Y-dosage "
             "> 0.12. It raises a suspicion only; confirm with CNV analysis or a karyotype."),
            (("expected_sex",), "Expected sex",
             "Sex declared with --expected-sex; a mismatch with the predicted sex is a FAIL."),
        ]),
    ]
    out = []
    for sec, items in defs:
        keep = [(t, x) for keys, t, x in items
                if t and (("__genes__" in keys and has_genes) or any(k in shown for k in keys))]
        if keep:
            out.append((sec, keep))
    return meth, out


def write_pdf(path, R):
    from reportlab.lib import colors
    from reportlab.lib.enums import TA_LEFT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import cm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.pdfgen import canvas as rl_canvas
    from reportlab.platypus import (Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table,
                                    TableStyle, PageBreak)

    # fonts: DejaVu ships with matplotlib and has the glyphs we use (>=, -, etc.)
    FONT, BOLD = "Helvetica", "Helvetica-Bold"
    try:
        import matplotlib
        d = os.path.join(matplotlib.get_data_path(), "fonts", "ttf")
        for name, fn in (("DejaVu", "DejaVuSans.ttf"), ("DejaVu-Bold", "DejaVuSans-Bold.ttf"),
                         ("DejaVu-Oblique", "DejaVuSans-Oblique.ttf")):
            pdfmetrics.registerFont(TTFont(name, os.path.join(d, fn)))
        pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu-Bold",
                                      italic="DejaVu-Oblique", boldItalic="DejaVu-Bold")
        FONT, BOLD = "DejaVu", "DejaVu-Bold"
    except Exception:
        pass

    hexc = colors.HexColor
    NAVY, GRID, MUTED = hexc("#1f2a44"), hexc("#d1d5db"), hexc("#6b7280")
    st_title = ParagraphStyle("t", fontName=BOLD, fontSize=18, leading=22, textColor=NAVY)
    st_sub = ParagraphStyle("s", fontName=FONT, fontSize=9, leading=12, textColor=MUTED)
    st_h = ParagraphStyle("h", fontName=BOLD, fontSize=11, leading=14, textColor=NAVY, spaceBefore=15, spaceAfter=5)
    st_body = ParagraphStyle("b", fontName=FONT, fontSize=8.5, leading=11.5, textColor=hexc("#111827"), alignment=TA_LEFT)
    st_small = ParagraphStyle("sm", parent=st_body, fontSize=7.5, leading=10, textColor=hexc("#374151"))
    st_cell = ParagraphStyle("c", parent=st_body, fontSize=8, leading=10)
    st_cell_r = ParagraphStyle("cr", parent=st_cell, alignment=2)          # right-aligned
    st_cell_bold_r = ParagraphStyle("crb", parent=st_cell_r, fontName=BOLD)

    m, st, info = R["metrics"], R["status"], R["info"]
    W = A4[0] - 3.2 * cm

    sample_name, sample_id = extract_name_and_format(info['sample'])

    class Numbered(rl_canvas.Canvas):
        def __init__(self, *a, **k):
            super().__init__(*a, **k)
            self._pages = []

        def showPage(self):
            self._pages.append(dict(self.__dict__))
            self._startPage()

        def save(self):
            n = len(self._pages)
            for page in self._pages:
                self.__dict__.update(page)
                self.setFont(FONT, 7)
                self.setFillColor(MUTED)
                self.drawString(1.6 * cm, 1.0 * cm, f"WES QC report · {f'{sample_name} (ID: {sample_id})'} · {info['date']}")
                self.drawRightString(A4[0] - 1.6 * cm, 1.0 * cm, f"Page {self._pageNumber} of {n}")
                super().showPage()
            super().save()

    story = []

    # ---- header: title + overall verdict ------------------------------------------------
    overall = R["overall"]
    bg, fg = STATUS_COLORS[overall]
    counts = R["counts"]
    verdict = Table(
        [[Paragraph(f"<para align='center'><font name='{BOLD}' size='16' color='{fg}'>{overall}</font></para>", st_body)],
         [Paragraph(f"<para align='center'><font size='7' color='{fg}'>{counts['PASS']} pass · {counts['WARN']} warn · "
                    f"{counts['FAIL']} fail</font></para>", st_body)]],
        colWidths=[3.6 * cm])
    verdict.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), hexc(bg)), ("BOX", (0, 0), (-1, -1), 0.6, hexc(fg)),
                                 ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]))
    head = Table([[[Paragraph("WES Pipeline QC Report", st_title),
                    Paragraph(f"Sample: <b>{xml_escape(f'{sample_name} (ID: {sample_id})')}</b>", ParagraphStyle("ss", parent=st_sub, fontSize=11, leading=15, textColor=NAVY))],
                   verdict]], colWidths=[W - 3.8 * cm, 3.8 * cm])
    head.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("LEFTPADDING", (0, 0), (0, 0), 0),
                              ("RIGHTPADDING", (-1, -1), (-1, -1), 0)]))
    story += [head, Spacer(1, 6)]

    # ---- run info grid ---------------------------------------------------------------------
    aln_label = "CRAM" if is_cram(info["bam"]) else "BAM"
    grid = [
        [aln_label, info["bam"], "Target BED", f"{info['bed']}"],
        ["VCF", info["vcf"], "Predicted Sex", m.get("gender").title() or "NA"],
    ]
    gt = Table([[Paragraph(f"<font color='#6b7280'>{xml_escape(a)}</font>", st_small), Paragraph(xml_escape(b), st_small),
                 Paragraph(f"<font color='#6b7280'>{xml_escape(c)}</font>", st_small), Paragraph(xml_escape(d), st_small)]
                for a, b, c, d in grid],
               colWidths=[1.7 * cm, W / 2 - 1.7 * cm, 2.7 * cm, W / 2 - 2.7 * cm])
    gt.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LINEBELOW", (0, 0), (-1, -1), 0.25, GRID),
                            ("LINEABOVE", (0, 0), (-1, 0), 0.25, GRID), ("TOPPADDING", (0, 0), (-1, -1), 2),
                            ("BOTTOMPADDING", (0, 0), (-1, -1), 2), ("LEFTPADDING", (0, 0), (-1, -1), 2)]))
    story += [gt]

    # ---- key findings ------------------------------------------------------------------------
    story.append(Paragraph("Summarized Findings", st_h))
    findings = build_findings(R)
    if not findings:
        findings = [("PASS", "All key metrics are within the reference ranges.")]
    rows = []
    for level, html in findings:
        bgc, fgc = STATUS_COLORS[level]
        rows.append([Paragraph(f"<font name='{BOLD}' color='{fgc}'>{level}</font>", ParagraphStyle("lv", parent=st_cell, alignment=1)),
                     Paragraph(html, st_cell)])
    ft = Table(rows, colWidths=[1.5 * cm, W - 1.5 * cm])
    sty = [("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("LINEBELOW", (0, 0), (-1, -1), 0.25, GRID),
           ("TOPPADDING", (0, 0), (-1, -1), 3), ("BOTTOMPADDING", (0, 0), (-1, -1), 3)]
    for i, (level, _) in enumerate(findings):
        sty.append(("BACKGROUND", (0, i), (0, i), hexc(STATUS_COLORS[level][0])))
    ft.setStyle(TableStyle(sty))
    story.append(ft)

    # ---- metric tables (shared layout) ---------------------------------------------------------
    base_sty = [("FONTNAME", (0, 0), (-1, -1), FONT), ("FONTSIZE", (0, 0), (-1, -1), 8),
                ("BACKGROUND", (0, 0), (-1, 0), NAVY), ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                ("FONTNAME", (0, 0), (-1, 0), BOLD), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LINEBELOW", (0, 0), (-1, -1), 0.25, GRID), ("ALIGN", (1, 0), (1, -1), "RIGHT"),
                ("ALIGN", (3, 0), (3, -1), "CENTER"), ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5), ("RIGHTPADDING", (1, 0), (1, -1), 10)]

    def metric_table(first_col, specs):
        data = [[first_col, "Value", "Reference", "Status"]]
        sty = list(base_sty)
        for spec in specs:
            k = spec["key"]
            status = st[k]
            value = fmt_value(spec, m.get(k), pretty=True)
            if pdfmetrics.stringWidth(value, BOLD, 8) > 3.2 * cm:     # long text (e.g. aneuploidy flag): wrap
                value = Paragraph(xml_escape(value), st_cell_bold_r if status in ("FAIL", "WARN") else st_cell_r)
            data.append([spec["label"], value, spec["ref"] or "\u2014", status])
            r = len(data) - 1
            bgc, fgc = STATUS_COLORS[status]
            sty += [("BACKGROUND", (3, r), (3, r), hexc(bgc)), ("TEXTCOLOR", (3, r), (3, r), hexc(fgc)),
                    ("FONTNAME", (3, r), (3, r), BOLD), ("TEXTCOLOR", (2, r), (2, r), hexc("#4b5563"))]
            if status in ("FAIL", "WARN"):
                sty.append(("FONTNAME", (1, r), (1, r), BOLD))
        t = Table(data, colWidths=[6.4 * cm, 3.6 * cm, W - 12.6 * cm, 2.6 * cm], repeatRows=1)
        t.setStyle(TableStyle(sty))
        return t

    pdf_specs = [s for s in R["specs_in_report"] if s.get("pdf", True)]
    sections = collections.OrderedDict()
    for spec in pdf_specs:
        sections.setdefault(spec["section"], []).append(spec)

    # ---- assessed metrics (page 1): every row of the section tables whose status is not INFO ----
    assessed = [s for specs in sections.values() for s in specs if st[s["key"]] != "INFO"]
    if assessed:
        story += [Paragraph("Key Metrics", st_h), metric_table("Metric", assessed)]

    # ---- metrics table -------------------------------------------------------------------------
    story.append(PageBreak())
    story.append(Paragraph("All Assessed Metrics", st_h))
    for sec_name, sec_specs in sections.items():
        story += [KeepTogether([metric_table(sec_name, sec_specs)]), Spacer(1, 7)]

    # ---- figures ----------------------------------------------------------------------------------
    def fig_flow(title, buf, note=None):
        from reportlab.lib.utils import ImageReader
        iw, ih = ImageReader(buf).getSize()
        buf.seek(0)
        img = Image(buf, width=W, height=W * ih / iw)
        parts = [Paragraph(title, st_h), img]
        if note:
            parts.append(Paragraph(note, st_small))
        return KeepTogether(parts)

    story.append(Spacer(1, 4))
    story.append(fig_flow("Coverage over the target regions", fig_coverage(R["hist"], m),
                          "Left: share of target bases covered at least X-fold. "
                          "Right: distribution of per-base depth."))
    if R.get("regions"):
        story.append(fig_flow("Depth across the genome", fig_regions(R["regions"], R["contigs"], R["bin_bp"], m["mean_coverage"]),
                              "Each point is the mean depth of the target bases in a single window. "
                              "Sustained dips/rises may indicate copy-number changes."))
    gbufs, g_shown, g_total = fig_gene_boxes(R["genes"], R["gene_min_depth"]) if R.get("genes") else ([], 0, 0)
    for i, gbuf in enumerate(gbufs):
        if i == 0:
            gnote = (f"One box per gene ({g_total:,} from {xml_escape(info['gene_tsv'])}); a gene with several "
                     f"intervals (exons) is drawn once. The box fills from the left in proportion to the % of the "
                     f"gene's bases covered at \u2265 {R['gene_min_depth']}X and is coloured by the same value. "
                     f"Genes are in file order.")
            if g_shown < g_total:
                gnote += f" Only the {g_shown} lowest-covered of {g_total:,} genes are drawn."
            gnote += f" Full table: {xml_escape(info['gene_table'])}."
            story.append(fig_flow("Coverage per gene", gbuf, gnote))
        else:
            story.append(fig_flow("Coverage per gene (continued)", gbuf))
    if m.get("x_aut") is not None:
        story.append(fig_flow("Sex Check", fig_sex(m),
                              f"Predicted sex: <b>{m['gender']}</b>. Triangle = this sample; shading shows the "
                              f"thresholds used in the analysis."))

    # ---- dedicated page before the last one: Copy Number plots (port of calc_cn.R) -----------
    cn_data = R.get("cn_data")
    if cn_data:
        story.append(PageBreak())
        story.append(fig_flow(
            "Copy Number Profile", fig_cn_profile(cn_data, info["bam"]),
            f"Estimated copy number per {R['cn_unit']} (dashed red lines at 1.3 and 2.7; "
            f"blue line = loess trend over values of 0.3 or more)."))
        story.append(fig_flow(
            "Mean Copy Number per Chromosome", fig_cn_chromosomes(cn_data, info["bam"]),
            "Mean estimated copy number per chromosome (dashed red lines at 1.5 and 2.5)."))

    # ---- methods & definitions ------------------------------------------------------------------
    story.append(PageBreak())
    meth, defs = build_methods(R)
    story.append(Paragraph("Definitions", st_h))
    # for lead, text in meth:
    #     story.append(Paragraph(f"<b>{xml_escape(lead)}</b>. {xml_escape(text)}", st_small))
    #     story.append(Spacer(1, 3))
    # story.append(Spacer(1, 4))
    drows, dsty = [["Term", "Definition"]], [
        ("FONTNAME", (0, 0), (-1, 0), BOLD), ("FONTSIZE", (0, 0), (-1, 0), 8),
        ("BACKGROUND", (0, 0), (-1, 0), NAVY), ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("VALIGN", (0, 0), (-1, -1), "TOP"), ("LINEBELOW", (0, 0), (-1, -1), 0.25, GRID),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5)]
    for sec, items in defs:
        drows.append([Paragraph(f"<b>{xml_escape(sec)}</b>", st_small), ""])
        r = len(drows) - 1
        dsty += [("SPAN", (0, r), (1, r)), ("BACKGROUND", (0, r), (1, r), hexc("#eef0f3"))]
        for term, text in items:
            drows.append([Paragraph(f"<b>{xml_escape(term)}</b>", st_small), Paragraph(xml_escape(text), st_small)])
    dt = Table(drows, colWidths=[4.6 * cm, W - 4.6 * cm], repeatRows=1)
    dt.setStyle(TableStyle(dsty))
    story.append(dt)

    doc = SimpleDocTemplate(path, pagesize=A4, leftMargin=1.6 * cm, rightMargin=1.6 * cm,
                            topMargin=1.4 * cm, bottomMargin=1.6 * cm,
                            title=f"WES QC report - {info['sample']}", author="wes_qc_pdf_report.py")
    doc.build(story, canvasmaker=Numbered)


# =============================================================================
# TXT
# =============================================================================
def write_txt(path, R):
    m, st = R["metrics"], R["status"]
    order = [SPEC_BY_KEY[k] for k in LEGACY_ORDER] + \
            [s for s in R["specs_in_report"] if s["key"] not in LEGACY_ORDER]
    lines = ["METRIC\tVALUE\tREFERENCE\tSTATUS"]
    for spec in order:
        k = spec["key"]
        if k not in st:          # e.g. expected_sex when not supplied
            continue
        lines.append(f"{spec['txt']}:\t{fmt_value(spec, m.get(k))}\t({spec['ref']})\t{st[k]}")
    lines.append(f"overall_qc_status:\t{R['overall']}\t(PASS: no WARN/FAIL among assessed metrics)\t{R['overall']}")
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


# =============================================================================
# Main
# =============================================================================
def parse_args(argv=None):
    ap = argparse.ArgumentParser(description="WES QC report (PDF + TXT) from BAM/CRAM, VCF and exome-kit BED.")
    ap.add_argument("--bam", "--cram", help="coordinate-sorted BAM or CRAM (duplicates marked), indexed or indexable")
    ap.add_argument("--vcf", help="variant calls (VCF / VCF.gz)")
    ap.add_argument("--bed", help="exome kit target regions (BED)")
    ap.add_argument("--outdir", default=".", help="output directory (default: .)")
    ap.add_argument("--sample", help="sample name used in file names and report "
                                     "(default: alignment @RG SM, else file name)")
    ap.add_argument("--vcf-sample", help="sample column to use when the VCF is multi-sample")
    ap.add_argument("--expected-sex", choices=["M", "F", "MALE", "FEMALE", "m", "f", "male", "female"],
                    help="declared sex; a mismatch with the predicted sex is flagged as FAIL")
    ap.add_argument("--baseline", help="JSON file overriding default thresholds (see --dump-baseline)")
    ap.add_argument("--dump-baseline", action="store_true", help="print default baseline JSON and exit")
    ap.add_argument("--threads", type=int, default=min(8, os.cpu_count() or 1),
                    help="parallel workers for coverage / samtools (default: %(default)s)")
    ap.add_argument("--min-mapq", type=int, default=0, help="minimum MAPQ for depth (default: 0)")
    ap.add_argument("--min-baseq", type=int, default=0, help="minimum base quality for depth (default: 0)")
    ap.add_argument("--collapse-mate-overlap", action="store_true",
                    help="count overlapping mate bases once in depth (samtools depth -s). "
                         "Default counts them twice, as the previous wes_qc.py did.")
    ap.add_argument("--gene-tsv", help="TSV of gene intervals (one row per exon / interval; a gene may have many "
                                       "rows) with columns gene, chrom, start, end. Enables the per-gene coverage "
                                       "plot and <sample>_gene_coverage.tsv. Header row recommended.")
    ap.add_argument("--gene-min-depth", type=int, default=20, choices=ATOM_THRESHOLDS,
                    help="a gene base counts as covered at this depth or more (default: %(default)s)")
    ap.add_argument("--gene-tsv-zero-based", action="store_true",
                    help="start positions in --gene-tsv are 0-based, end exclusive (BED style). "
                         "Default: 1-based, end inclusive.")
    ap.add_argument("--region-bin-mb", type=float, default=10.0,
                    help="window size in Mb for the depth-per-genomic-region plot")
    ap.add_argument("--cn-regions", choices=["bed", "tiles"], default="bed",
                    help="copy number intervals: the kit BED rows, or fixed genome windows (default: %(default)s)")
    ap.add_argument("--cn-interval-kb", type=int, default=50,
                    help="window size in kbp for --cn-regions tiles (default: %(default)s)")
    ap.add_argument("--cn-mapq", type=int, default=59,
                    help="minimum MAPQ for CN estimation (default: %(default)s)")
    ap.add_argument("--no-cn-plot", action="store_true", help="skip copy number estimation (plots and tables)")
    ap.add_argument("--skip-stats", action="store_true", help="skip samtools stats (read length / insert size)")
    ap.add_argument("--no-pdf", action="store_true", help="write only the txt report")
    ap.add_argument("--samtools", help="samtools executable (default: <pipeline>/tools/..., else PATH)")
    ap.add_argument("--verifybamid", help="VerifyBamID2 executable (default: search PATH)")
    ap.add_argument("--verifybamid-svd", help="VerifyBamID2 SVD resource prefix (enables contamination check)")
    ap.add_argument("--reference", help="reference FASTA (required for CRAM and VerifyBamID2)")
    a = ap.parse_args(argv)
    if a.dump_baseline:
        return a
    missing = [n for n in ("bam", "vcf", "bed") if not getattr(a, n)]
    if missing:
        ap.error("the following arguments are required: " + ", ".join("--" + n for n in missing))
    if a.cn_interval_kb < 1:
        ap.error("--cn-interval-kb must be at least 1")
    if is_cram(a.bam) and not a.reference:
        ap.error("--reference is required when --bam is a CRAM (.cram) file")
    return a


def main(argv=None):
    a = parse_args(argv)
    if a.dump_baseline:
        print(dump_baseline())
        return 0
    for p in (a.bam, a.vcf, a.bed) + ((a.gene_tsv,) if a.gene_tsv else ()) + ((a.reference,) if a.reference else ()):
        if not os.path.isfile(p):
            raise QCError(f"file not found: {p}")
    if a.baseline:
        apply_baseline(a.baseline)
    samtools = resolve_tool(a.samtools, DEFAULT_SAMTOOLS, "samtools")
    if not samtools:
        raise QCError("samtools not found (use --samtools or put it on PATH)")
    threads = max(1, a.threads)
    os.makedirs(a.outdir, exist_ok=True)
    warnings = []

    ensure_index(samtools, a.bam, threads, a.reference)
    default_name = re.sub(r"\.(bam|cram)$", "", os.path.basename(a.bam), flags=re.IGNORECASE)
    sample = a.sample or bam_header_info(samtools, a.bam, a.reference) or default_name
    sample_fn = re.sub(r"[^\w.\-]+", "_", sample)
    log(f"Sample: {sample}")
    sv = run([samtools, "--version"]).splitlines()[0].strip()

    # ---- contigs / target ------------------------------------------------------------------------
    idxstats = read_idxstats(samtools, a.bam, a.reference)
    contig_names = [c for c, _, _, _ in idxstats]
    contigs = [(c, L) for c, L, _, _ in idxstats]
    offsets = contig_offsets([L for _, L in contigs])
    segs, dropped_bp, dropped = read_bed(a.bed, contig_names)
    if not segs:
        raise QCError("no BED contig matches an alignment contig (chr prefix mismatch / wrong reference build?)")
    if dropped:
        warnings.append(f"{len(dropped)} BED contig(s) absent from the alignment header were ignored "
                        f"({dropped_bp:,} bp): {', '.join(dropped[:5])}{'...' if len(dropped) > 5 else ''}")
        log("WARNING: " + warnings[-1])
    gene_segs, gene_order = [], []
    if a.gene_tsv:
        gene_segs, gene_order, gene_notes = read_gene_tsv(a.gene_tsv, contig_names, a.gene_tsv_zero_based)
        for note in gene_notes:
            warnings.append(note)
            log("WARNING: " + note)
        log(f"Gene TSV: {len(gene_order):,} gene(s), {len(gene_segs):,} interval(s)")

    metrics = {}
    with tempfile.TemporaryDirectory(prefix="wes_qc_") as tmp:
        plan = plan_depth(segs, contig_names, offsets, threads, tmp, "target")
        merged, atoms, target_bp = plan["merged"], plan["atoms"], plan["bp"]
        merged_bed = os.path.join(tmp, "target.merged.bed")
        with open(merged_bed, "w") as fh:
            for ci, s, e in merged:
                fh.write(f"{contig_names[ci]}\t{s}\t{e}\n")
        gplan = (plan_depth(gene_segs, contig_names, offsets, max(1, min(threads, math.ceil(
                    sum(e - s for _, s, e in merge_segments(gene_segs)) / 5_000_000))), tmp, "gene")
                 if gene_segs else None)

        log(f"Computing alignment / coverage metrics ({len(plan['chunks'])} depth worker(s), "
            f"{target_bp:,} target bp" + (f"; genes: {gplan['bp']:,} bp" if gplan else "") + ")")
        workers = max(len(plan["chunks"]), len(gplan["chunks"]) if gplan else 0)
        with cf.ThreadPoolExecutor(max_workers=3) as tp, cf.ProcessPoolExecutor(max_workers=workers,
                                                       mp_context=multiprocessing.get_context("spawn")) as pp:
            f_align = tp.submit(alignment_metrics, samtools, a.bam, 2, a.reference)
            f_stats = None if a.skip_stats else tp.submit(stats_metrics, samtools, a.bam, 2, a.reference)
            f_ont = tp.submit(count_on_target, samtools, a.bam, merged_bed, 2, a.reference)
            f_cov = submit_depth(pp, plan, samtools, a.bam, a, contig_names, offsets, a.reference)
            f_gene = submit_depth(pp, gplan, samtools, a.bam, a, contig_names, offsets, a.reference) if gplan else []
            parts = [f.result() for f in f_cov]
            gparts = [f.result() for f in f_gene]
            align = f_align.result()
            on_target_reads = f_ont.result()
            if f_stats:
                try:
                    metrics.update(f_stats.result())
                except QCError as e:
                    warnings.append("samtools stats failed; read length / insert size unavailable.")
                    log("WARNING: " + str(e).splitlines()[0])
        hist_arr, sums, nbases, ge = merge_depth(parts)
        hist = {int(d): int(c) for d, c in enumerate(hist_arr) if c}

        genes = []
        gene_table_path = os.path.join(a.outdir, f"{sample_fn}_gene_coverage.tsv")
        if gplan:
            _, gsums, gnb, gge = merge_depth(gparts)
            genes = gene_table(gplan["atoms"], gsums, gnb, gge, gene_order)
            lost = [g for g in gene_order if g not in {r["gene"] for r in genes}]
            if lost:
                warnings.append(f"{len(lost)} gene(s) had no bases counted by samtools depth and are not shown: "
                                f"{', '.join(lost[:8])}{'...' if len(lost) > 8 else ''}")
            with open(gene_table_path, "w") as fh:
                fh.write("gene\tgene_bases\tmean_depth\t" + "\t".join(f"pct_ge_{t}x" for t in ATOM_THRESHOLDS) + "\n")
                for r in genes:
                    fh.write(f"{r['gene']}\t{r['bases']}\t{r['mean_depth']:.2f}\t" +
                             "\t".join(f"{r[f'pct_ge_{t}']:.2f}" for t in ATOM_THRESHOLDS) + "\n")
            log(f"Wrote {gene_table_path} ({len(genes):,} genes)")
        bin_bp = max(1, int(a.region_bin_mb * 1_000_000))
        regions = region_bins(atoms, sums, nbases, contig_names, bin_bp)

        cn_data = None
        if not a.no_cn_plot and not a.no_pdf:
            log("Estimating copy number profile")
            try:
                cn_data = compute_cn_data(samtools, a.bam, contig_names, contigs,
                                          bed=a.bed if a.cn_regions == "bed" else None,
                                          interval_kb=a.cn_interval_kb, mapq=a.cn_mapq,
                                          threads=threads, reference=a.reference)
                if cn_data is None:
                    warnings.append(f"No reads with MAPQ \u2265 {a.cn_mapq} in the copy number intervals; "
                                    f"copy number omitted.")
                # else:
                #     data_path = os.path.join(a.outdir, f"{sample_fn}_cn_data.tsv")
                #     summary_path = os.path.join(a.outdir, f"{sample_fn}_cn_chrom_summary.tsv")
                #     write_cn_tables(cn_data, data_path, summary_path)
                #     log(f"Wrote {data_path}")
                #     log(f"Wrote {summary_path}")
            except (QCError, OSError, ValueError, IndexError) as e:
                warnings.append("Copy number estimation failed; copy number omitted.")
                log("WARNING: " + str(e).splitlines()[0])

        non_dup = align.pop("_non_dup_mapped")
        metrics.update(align)
        metrics["on_target_read_percent"] = (on_target_reads / non_dup * 100.0) if non_dup else None
        metrics.update(coverage_metrics(hist))
        if metrics["bases_counted_for_cov"] != target_bp:
            warnings.append(f"{metrics['bases_counted_for_cov']:,} bases counted vs {target_bp:,} bp in merged BED "
                            f"(samtools depth did not report some target positions).")

        # ---- variants ----------------------------------------------------------------------------
        log("Parsing VCF")
        metrics.update(vcf_variant_stats(a.vcf, a.vcf_sample))

        # ---- identity -----------------------------------------------------------------------------
        metrics.update(determine_sex(idxstats))
        vb = resolve_tool(a.verifybamid, None, "VerifyBamID", "verifybamid2", "verifyBamID2") \
            if (a.verifybamid or a.verifybamid_svd) else None
        metrics["verifybamid_freemix_percent"] = None
        if a.verifybamid_svd and not (a.reference and vb):
            warnings.append("--verifybamid-svd given but --reference or the VerifyBamID2 binary is missing; "
                            "contamination not assessed.")
        if a.verifybamid_svd and a.reference and vb:
            log("Running VerifyBamID2")
            try:
                metrics["verifybamid_freemix_percent"] = run_verifybamid(
                    vb, a.bam, merged_bed, a.verifybamid_svd, a.reference, threads, tmp)
            except (QCError, OSError) as e:
                warnings.append("VerifyBamID2 failed; contamination not assessed.")
                log("WARNING: " + str(e).splitlines()[0])

    # ---- statuses ---------------------------------------------------------------------------------
    specs_in_report = [s for s in SPECS if s["key"] != "expected_sex" or a.expected_sex]
    status = {s["key"]: evaluate(s, metrics.get(s["key"])) for s in specs_in_report}
    if metrics.get("sex_chr_flag") is not None:
        status["sex_chr_flag"] = "PASS" if metrics["sex_chr_flag"] == "NONE" else "WARN"
    else:
        status["sex_chr_flag"] = "NA"
    if a.expected_sex:
        exp = "MALE" if a.expected_sex.upper().startswith("M") else "FEMALE"
        metrics["expected_sex"] = exp
        status["expected_sex"] = "INFO"
        if metrics.get("gender"):
            status["gender"] = "PASS" if metrics["gender"] == exp else "FAIL"
    assessed = [v for v in status.values() if v in ("PASS", "WARN", "FAIL")]
    counts = {k: assessed.count(k) for k in ("PASS", "WARN", "FAIL")}
    overall = "FAIL" if counts["FAIL"] else "WARN" if counts["WARN"] else "PASS"

    R = {"metrics": metrics, "status": status, "overall": overall, "counts": counts, "hist": hist,
         "warnings": warnings, "specs_in_report": specs_in_report,
         "regions": regions, "contigs": contigs, "bin_bp": bin_bp, "genes": genes,
         "gene_min_depth": a.gene_min_depth, "cn_data": cn_data, "cn_mapq": a.cn_mapq,
         "cn_unit": "kit BED interval" if a.cn_regions == "bed" else f"{a.cn_interval_kb} kb window",
         "info": {
             "sample": sample, "date": datetime.datetime.now().strftime("%Y-%m-%d"),
             "bam": os.path.basename(a.bam), "vcf": os.path.basename(a.vcf), "bed": os.path.basename(a.bed),
             "target_mb": target_bp / 1e6, "samtools_version": sv,
             "gene_table": os.path.basename(gene_table_path),
             "gene_tsv": os.path.basename(a.gene_tsv) if a.gene_tsv else "",
             "depth_filters": f"MAPQ ≥ {a.min_mapq}, BQ ≥ {a.min_baseq}, mate overlap "
                              + ("collapsed" if a.collapse_mate_overlap else "counted twice"),
         }}

    txt_path = os.path.join(a.outdir, f"{sample_fn}_QC.txt")
    write_txt(txt_path, R)
    log(f"Wrote {txt_path}")
    if not a.no_pdf:
        pdf_path = os.path.join(a.outdir, f"{sample_fn}_QC.pdf")
        try:
            write_pdf(pdf_path, R)
            log(f"Wrote {pdf_path}")
        except ImportError as e:
            log(f"PDF skipped - missing Python package ({e.name}). Install reportlab and matplotlib "
                f"(pip install reportlab matplotlib); the txt report was written.")
            return 2
    log(f"Overall: {overall}  ({counts['PASS']} pass, {counts['WARN']} warn, {counts['FAIL']} fail)")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except QCError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)