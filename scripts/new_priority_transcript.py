#!/usr/bin/env python3

"""
Description:
    Annotate VCFs with GeneBe API.

Requirements:
    - Python 3.7+
    - aiohttp (Install via: pip3 install aiohttp)
    - pandas  (Install via: pip3 install pandas)
"""

import os
import sys
import csv
import ast
import time
import gzip
import asyncio
import logging
import aiohttp
import numpy as np
import pandas as pd
import subprocess
from datetime import datetime
from urllib.parse import urlparse
from typing import Dict, List, Set
from aiohttp import BasicAuth, ClientTimeout

# ---------- LOGGING SETUP ----------
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S'
)
logger = logging.getLogger(__name__)

# ---------- VARIABLES ----------
GENEBE_URL = "https://api.genebe.net/cloud/api-public/v1/variants"

GENEBE_EMAIL = "30007170100491@sci.asu.edu.eg"
GENEBE_API_KEY = "ak-dU4yP3KIjY1Ub3GA3XtRLq5DEygirq0r"
# GENEBE_EMAIL = "muhammadashraf0100491@sci.asu.edu.eg"
# GENEBE_API_KEY = "ak-pqt0Ux5SjriGKqmhbQGonIkmT"

# script_path = "/mnt/data/WES-Pipeline/scripts/"
script_path = os.path.dirname(os.path.realpath(__file__))

# ---------- Column Definitions ----------
VCF_COLS = ["chr", "pos", "ref", "alt", "genotype", "zygosity"]
GENEBE_COLS = ['acmg_by_gene', 'acmg_classification', 'acmg_criteria', 'acmg_score', 'allele_count_reference_population',
               'alphamissense_prediction', 'alphamissense_score', 'apogee2_prediction', 'apogee2_score', 'bayesdelnoaf_prediction', 'bayesdelnoaf_score',
               'clinvar_classification', 'clinvar_disease', 'clinvar_review_status', 'clinvar_submissions_summary', 'computational_prediction_selected',
               'computational_score_selected', 'computational_source_selected', 'consequences', 'custom_annotations', 'dbscsnv_ada_prediction', 'dbscsnv_ada_score',
               'dbsnp', 'effect', 'frequency_reference_population', 'gene_hgnc_id', 'gene_symbol', 'gnomad_exomes_ac', 'gnomad_exomes_af', 'gnomad_exomes_homalt',
               'gnomad_genomes_ac', 'gnomad_genomes_af', 'gnomad_genomes_homalt', 'gnomad_mito_heteroplasmic', 'gnomad_mito_homoplasmic',
               'hom_count_reference_population', 'mitotip_prediction', 'mitotip_score', 'pathogenicity_classification_combined', 'phenotype_combined',
               'phylop100way_prediction', 'phylop100way_score', 'revel_prediction', 'revel_score', 'splice_prediction_selected', 'splice_score_selected',
               'splice_source_selected', 'spliceai_max_prediction', 'spliceai_max_score', 'transcript']

# ---------- Retry & Concurrency Settings ----------
MAX_RETRIES = 5
INITIAL_BACKOFF = 1.0
BACKOFF_FACTOR = 2.0
MAX_CONCURRENT_REQUESTS = 10  # Max simultaneous API calls

stats = {"total_variants": 0, "processed": 0, "skipped": 0, "failed": 0}

# ---------- Helper Functions ----------
import ast
import pandas as pd

def _isna(v):
    # fast scalar NA check (None / float NaN)
    return v is None or (isinstance(v, float) and v != v)

def extract(consequences, gene_symbol, transcript):
    if pd.isna(consequences):
        return None, None

    items = ast.literal_eval(consequences)   # parsed ONCE per row

    r_vals = (gene_symbol, transcript)
    r_na = (_isna(gene_symbol), _isna(transcript))
    r_str = (str(gene_symbol), str(transcript))
    keys = ('gene_symbol', 'transcript')

    primary = None
    mane = None
    for d in items:
        # primary transcript: first dict matching the row's gene_symbol & transcript
        if primary is None:
            ok = True
            for k, rna, rs in zip(keys, r_na, r_str):
                dv = d.get(k)
                if not ((rna and _isna(dv)) or str(dv) == rs):
                    ok = False
                    break
            if ok:
                primary = d

        # mane transcript starting with NM_
        if mane is None:
            m1 = d.get('mane_select')
            m2 = d.get('transcript')
            if m1 and m1 == 'MANE_Select' and m2 and m2.startswith('NM_'):
                mane = d.get('transcript')

        if primary is not None and mane is not None:
            break

    return primary, mane


def compute_priority_score(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df['priority_score'] = 0        

    ##### 1. Population Frequency #####
    af_exomes = pd.to_numeric(df['gnomad_exomes_af'], errors='coerce').fillna(0.0)
    af_genomes = pd.to_numeric(df['gnomad_genomes_af'], errors='coerce').fillna(0.0)
    max_af = np.maximum(af_exomes, af_genomes)

    conditions_af = [(max_af <= 0.0001),
                     (max_af > 0.0001) & (max_af <= 0.01),
                     (max_af > 0.01)]
    df['priority_score'] += np.select(conditions_af, [10, 7, -10], default=0)

    ##### 2. Variant Effect #####
    high_impact = ['transcript_ablation', 'splice_acceptor_variant', 'splice_donor_variant', 'stop_gained', 'frameshift_variant', 'stop_lost', 'start_lost', 'exon_loss_variant', 'transcript_amplification', 'disruptive_inframe_deletion', 'disruptive_inframe_insertion', 'splice_acceptor', 'splice_donor', 'frameshift', 'start_loss', 'stop_gain', 'stop_loss']
    moderate_impact = ['splice_region_variant', 'conservative_inframe_insertion', 'conservative_inframe_deletion', 'missense_variant', 'protein_altering_variant', 'regulatory_region_ablation', 'initiator_codon_variant', 'splice_region', 'non_frameshift', 'non_synonymous', 'start_gain']
    low_impact = ['synonymous_variant', 'stop_retained_variant', 'start_retained_variant', 'incomplete_terminal_codon_variant', 'coding_sequence_variant', 'mature_mirna_variant', '5_prime_utr_variant', '3_prime_utr_variant', 'intron_variant', 'non_coding_transcript_exon_variant', 'upstream_gene_variant', 'downstream_gene_variant', 'intergenic_variant', 'intragenic_variant', '5_prime_utr_premature_start_codon_gain_variant', 'synonymous', 'downstream', 'intergenic', 'intronic', 'other', 'upstream', 'utr_3', 'utr_5']

    high_pattern = '|'.join([rf"\b{item}\b" for item in high_impact])
    mod_pattern = '|'.join([rf"\b{item}\b" for item in moderate_impact])
    low_pattern = '|'.join([rf"\b{item}\b" for item in low_impact])

    if 'effect' in df.columns:
        str_col = df['effect'].fillna('').str.lower()
        cond_effect = [
            str_col.str.contains(high_pattern, regex=True),
            str_col.str.contains(mod_pattern, regex=True),
            str_col.str.contains(low_pattern, regex=True)
        ]
        df['priority_score'] += np.select(cond_effect, [10, 7, -8], default=0)

    ##### 3. In Silico Predictions (Capped to prevent Missense Bias) #####
    in_silico_delta = pd.Series(0, index=df.index)

    # AlphaMissense
    am_score = pd.to_numeric(df.get('alphamissense_score'), errors='coerce')
    in_silico_delta += np.where(am_score > 0.9, 3, np.where(am_score > 0.564, 1, np.where(am_score < 0.34, -2, 0)))
    # APOGEE2 (Mitochondrial)
    apogee = pd.to_numeric(df.get('apogee2_score'), errors='coerce')
    in_silico_delta += np.where(apogee >= 0.5, 2, 0)
    # MitoTIP (Mitochondrial)
    mitotip = pd.to_numeric(df['mitotip_score'], errors='coerce')
    in_silico_delta += np.where(mitotip >= 16.25, 4, np.where(mitotip >= 12.66, 2, 0))
    # BayesDel
    bd_score = pd.to_numeric(df.get('bayesdelnoaf_score'), errors='coerce')
    in_silico_delta += np.where(bd_score >= -0.057, 1, -1)
    # dbscSNV (Tiered Splicing)
    dbscsnv = pd.to_numeric(df.get('dbscsnv_ada_score'), errors='coerce')
    in_silico_delta += np.where(dbscsnv >= 0.6, 2, 0)    
    # SpliceAI (Tiered Splicing)
    splice_score = pd.to_numeric(df.get('spliceai_max_score'), errors='coerce')
    in_silico_delta += np.where(splice_score >= 0.8, 5, np.where(splice_score >= 0.5, 3, np.where(splice_score >= 0.2, 1, 0)))
    # phyloP
    phylop = pd.to_numeric(df.get('phylop100way_score'), errors='coerce')
    in_silico_delta += np.where(phylop >= 2.27, 1, np.where(phylop < 0, -1, 0))
    # REVEL
    revel_score = pd.to_numeric(df.get('revel_score'), errors='coerce')
    in_silico_delta += np.where(revel_score >= 0.75, 3, np.where(revel_score >= 0.5, 1, np.where(revel_score < 0.29, -2, 0)))

    # Cap net in silico score between -5 and +8 to prevent missense inflation
    df['priority_score'] += in_silico_delta.clip(lower=-5, upper=8)

    ##### 4. ACMG classification #####
    acmg_map = {'pathogenic': 10, 'likely pathogenic': 10, 'uncertain': 0, 'uncertain significance': 0, 'likely benign': -10, 'benign': -10}
    acmg_clean = df['acmg_classification'].fillna('').str.strip().str.lower()
    df['priority_score'] += acmg_clean.map(acmg_map).fillna(0)

    ##### 5. ClinVar information #####
    clinvar_map = {'pathogenic': 7, 'likely pathogenic': 7, 'pathogenic/likely pathogenic': 7, 'conflicting classifications of pathogenicity': 0, 'uncertain significance': 0, 'likely benign': -10, 'benign': -10, 'benign/likely benign': -10}
    cv_clean = df.get('clinvar_classification', pd.Series()).fillna('').str.strip().str.lower()
    base_cv_score = cv_clean.map(clinvar_map).fillna(0)
    status_map = {"no assertion criteria provided": 0, "no classification provided": 0, "criteria provided, conflicting classifications": 1, "criteria provided, single submitter": 1, "criteria provided, multiple submitters, no conflicts": 2, "reviewed by expert panel": 3, "practice guideline": 4}
    status_clean = df.get('clinvar_review_status', pd.Series()).fillna('').str.strip().str.lower()
    status_bonus = status_clean.map(status_map).fillna(0)
    cv_final = np.where(base_cv_score >= 0, base_cv_score + status_bonus, np.where(base_cv_score < 0, base_cv_score - status_bonus, 0))
    df['priority_score'] += cv_final

    ##### 6. Phenotype Association #####
    ratio = pd.to_numeric(df['Matched_HPO_Ratio'], errors='coerce').fillna(0)
    df['priority_score'] += np.where(ratio > 0.75, 8, np.where(ratio > 0.5, 4, np.where(ratio > 0, 2, 0)))
        
    ##### 7. Zygosity Scoring #####
    df['is_AR_gene'] = df['OMIM'].str.contains(', AR', case=True, na=False)
    df['is_AD_gene'] = df['OMIM'].str.contains(', AD', case=True, na=False)
    df['is_XL_gene'] = df['OMIM'].str.contains(', XL', case=True, na=False)
    
    zyg_clean = df['zygosity'].fillna('').str.strip().str.lower()

    ar_hom = (zyg_clean == 'homozygous') & df['is_AR_gene']
    ar_het = (zyg_clean == 'heterozygous') & df['is_AR_gene']
    ad_het = (zyg_clean == 'heterozygous') & df['is_AD_gene']
    ad_hom = (zyg_clean == 'homozygous') & df['is_AD_gene']
    xl_hom = zyg_clean.isin(['homozygous', 'hemizygous']) & df['is_XL_gene']
    xl_het = (zyg_clean == 'heterozygous') & df['is_XL_gene']
    unknown_patt = ~df['is_AR_gene'] & ~df['is_AD_gene'] & ~df['is_XL_gene']

    df.loc[ar_hom, 'priority_score'] += 15
    df.loc[ar_het, 'priority_score'] += 4
    df.loc[ad_hom, 'priority_score'] += 6
    df.loc[ad_het, 'priority_score'] += 8
    df.loc[xl_hom, 'priority_score'] += 8
    df.loc[xl_het, 'priority_score'] += 4
    df.loc[unknown_patt & zyg_clean.isin(['homozygous', 'hemizygous', 'homoplasmic']), 'priority_score'] += 2

    is_path = acmg_clean.isin(['pathogenic', 'likely pathogenic'])
    df.loc[(ar_hom | ad_het | xl_hom) & is_path, 'priority_score'] += 10

    is_y_m = df['chr'].fillna('').str.strip().str.upper().isin(['Y', 'M'])
    df.loc[is_y_m, 'priority_score'] += 10
    df.loc[is_y_m & is_path, 'priority_score'] += 10

    df.loc[df['OMIM'].isna(), 'priority_score'] -= 5

    df.drop(columns=['is_AR_gene', 'is_AD_gene', 'is_XL_gene'], inplace=True)
    df['priority_score'] = df['priority_score'].astype('Int64')
    return df.sort_values('priority_score', ascending=False).reset_index(drop=True)

def get_zygosity(genotype: str) -> str:
    if not genotype or len(genotype) < 3:
        return "."
    return "homozygous" if genotype[0] == genotype[-1] else "heterozygous"

def is_gc_rich(seq, min_len=10, gc_threshold=0.75):
    """Checks if a sequence meets or exceeds the GC ratio threshold.
    min_len prevents filtering single-base SNPs (e.g., a single 'C' or 'G')."""
    if len(seq) < min_len:
        return False
    gc_count = sum(1 for base in seq.upper() if base in ('G', 'C'))
    return (gc_count / len(seq)) >= gc_threshold

def has_homopolymer(seq, min_run_length=7):
    """Detects consecutive runs of the same base (e.g., GGGGG or AAAAA)."""
    seq_upper = seq.upper()
    return any(base * min_run_length in seq_upper for base in ('A', 'C', 'G', 'T'))

def parse_vcf(vcf_path: str) -> List[Dict]:
    variants = []
    try:
        with gzip.open(vcf_path, "rt") as f:
            for line in f:
                if line.startswith("#"): continue           # Skip header lines

                parts = line.strip().split("\t", 9)         # Max splits for speed
                if len(parts) < 10: continue                # Skip malformed lines

                chrom = parts[0].replace("chr", "")
                pos, ref, alt_field, sample = int(parts[1]), parts[3], parts[4], parts[9]

                # if is_gc_rich(ref) or has_homopolymer(ref): continue  # Filter out GC-rich or homopolymer reference sequences

                genotype = sample.split(":")[0]             # Extract genotype (e.g., 0/1, 1/1)

                for a in alt_field.split(","):
                    if a in (".", "*"): continue                        # Skip missing or placeholder alleles
                    # if is_gc_rich(a) or has_homopolymer(a): continue    # Filter out GC-rich or homopolymer alternate sequences
                    if abs(len(a) - len(ref)) > 50: continue            # Filter out indels > 50 bp
                    variants.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": a, "genotype": genotype})
    except Exception as e:
        logger.critical(f"Failed to parse VCF {vcf_path}: {e}")
        sys.exit(1)
    return variants

def variant_key(v: Dict) -> str:
    return f"{v['chrom']}:{v['pos']}:{v['ref']}:{v['alt']}"

def load_completed_keys(output_path: str) -> Set[str]:
    completed = []
    if os.path.exists(output_path + ".gz"):
        subprocess.run(["gunzip", output_path + ".gz"])
    if not os.path.exists(output_path):
        return completed
    with open(output_path, "r") as f:
        reader = f.read().split('\n')
        completed = [":".join(i.split('\t')[0:4]) for i in reader[1::]]
    return completed

def safe_get(data: Dict, *keys, default="."):
    for key in keys:
        if isinstance(data, dict): data = data.get(key, {})
        else: return default
    return data if data != {} else default

async def retry_request(session, method, url, **kwargs):
    attempt = 0
    while attempt <= MAX_RETRIES:
        try:
            async with session.request(method, url, **kwargs) as resp:
                if resp.status == 200:
                    return await resp.json()
                text = await resp.text()
                if 400 <= resp.status < 500:
                    logger.error(f"Client error {resp.status}: {text[:200]}")
                    return None # Do not retry client errors
                raise aiohttp.ClientResponseError(resp.request_info, resp.history, status=resp.status, message=f"Server error {resp.status}")
        except Exception as e:
            attempt += 1
            if attempt > MAX_RETRIES:
                logger.error(f"Request failed after {MAX_RETRIES} attempts: {e}")
                return None
            await asyncio.sleep(INITIAL_BACKOFF * (BACKOFF_FACTOR ** (attempt - 1)))
    return None

class GeneBeAnnotator:
    def __init__(self, session, email, api_key, genome_build):
        self.session = session
        self.auth = BasicAuth(email, api_key)
        self.url = f"{GENEBE_URL}?genome={genome_build}"
        self.headers = {"Accept": "application/json", "Content-Type": "application/json"}
        self.timeout = ClientTimeout(total=60)

    async def annotate_batch(self, variants: List[Dict]) -> List[Dict]:
        if not variants: return []
        payload = [{"chr": f"chr{v['chrom']}", "pos": v["pos"], "ref": v["ref"], "alt": v["alt"]} for v in variants]
        data = await retry_request(self.session, "POST", self.url, json=payload, auth=self.auth, headers=self.headers, timeout=self.timeout)
        
        if data and "variants" in data:
            return data["variants"]
        
        stats["failed"] += len(variants)
        return [{}] * len(variants)

# ---------- Async Orchestration ----------
async def process_chunk(chunk: List[Dict], genebe: GeneBeAnnotator, sem: asyncio.Semaphore, writer, outf, write_lock, start_time):
    """Processes a chunk with bounded concurrency and thread-safe writing."""
    async with sem:
        results = await genebe.annotate_batch(chunk)
    
    # Thread-safe file writing lock
    async with write_lock:
        for v, gb in zip(chunk, results):
            row = {"chr": v['chrom'], "pos": v["pos"], "ref": v["ref"], "alt": v["alt"], "genotype": v["genotype"]}
            row["zygosity"] = get_zygosity(row["genotype"])
            for col in GENEBE_COLS:
                row[col] = safe_get(gb, col, default=".")
            writer.writerow(row)
        
        outf.flush() # Ensure data is written incrementally
        stats["processed"] += len(chunk)

        # Logging progress safely
        if stats["processed"] % 1000 == 0 or stats["processed"] == len(chunk):
            elapsed = time.time() - start_time
            rate = int(stats["processed"] / elapsed) if elapsed > 0 else 0
            eta = int((stats['total_variants'] - stats['processed']) / (rate * 60)) if rate > 0 else 0
            logger.info(f"Processed {stats['processed']}/{stats['total_variants']} variants | Rate: {rate} v/s | ETA: {eta} min")


async def annotate_vcf(vcf_path: str, output_path: str, gender: str = None, batch_size: int = 1000, genome_build: str = "hg38",
                       hpo_data: str = None, genes_phenotypes: str = None, patient_phenotype: str = None):

    logger.info("==================== ANNOTATION STARTING ====================")
    start_time = time.time()

    logger.info(f"Parsing Input VCF: {vcf_path}")
    all_variants = parse_vcf(vcf_path)
    completed_keys = load_completed_keys(output_path)
    to_process = [v for v in all_variants if variant_key(v) not in completed_keys]
    stats["total_variants"] = len(all_variants)
    stats["skipped"] = stats["total_variants"] - len(to_process)
    logger.info(f"Total: {stats['total_variants']} | Annotated: {stats['skipped']} | Remaining: {len(to_process)}")

    if to_process:
        logger.info("Starting concurrent API annotation...")
        file_exists = os.path.exists(output_path)
        
        with open(output_path, "a" if file_exists else "w", newline="") as outf:
            writer = csv.DictWriter(outf, fieldnames=VCF_COLS + GENEBE_COLS, delimiter="\t")
            if not file_exists: writer.writeheader()

            conn = aiohttp.TCPConnector(limit=0)
            async with aiohttp.ClientSession(connector=conn) as session:
                genebe = GeneBeAnnotator(session, GENEBE_EMAIL, GENEBE_API_KEY, genome_build)
                sem = asyncio.Semaphore(MAX_CONCURRENT_REQUESTS)
                write_lock = asyncio.Lock()
                tasks = [process_chunk(to_process[i:i + batch_size], genebe, sem, writer, outf, write_lock, start_time)
                         for i in range(0, len(to_process), batch_size)]
                await asyncio.gather(*tasks)

        logger.info(f"Raw API annotations saved to: {output_path}")

    # --- PANDAS POST-ANNOTATION PROCESSING ---
    logger.info("Loading Raw API Annotations for DataFrame transformations...")

    all_cols = pd.read_csv(output_path, sep='\t', nrows=0).columns
    str_cols = ['alphamissense_prediction', 'apogee2_prediction', 'bayesdelnoaf_prediction', 'computational_prediction_selected', 'dbscsnv_ada_prediction',
                'mitotip_prediction', 'phylop100way_prediction', 'revel_prediction', 'splice_prediction_selected', 'spliceai_max_prediction',
                'chr', 'OMIM_IDs', 'OMIM', 'Diseases_description', 'HPO_IDs', 'HPO_Terms', 'Matched_HPO_Terms']
    
    df = pd.read_csv(output_path, sep='\t',
                     dtype={i: "str" for i in str_cols},
                     na_values=['', '.', 'NA', 'N/A', 'nan', 'NaN', 'null'])
    
    # Gzipping the Raw API annotations file (in the background)
    subprocess.Popen(['gzip', output_path])

    logger.info("Extracting the primary & mane transcripts...")
    res = [extract(c, g, t) for c, g, t in zip(df['consequences'], df['gene_symbol'], df['transcript'])]
    df['primary_transcript'], df['mane_transcript'] = zip(*res)
    df = df.drop(columns=['consequences'])
    df_unpacked = df['primary_transcript'].apply(pd.Series)
    df_unpacked = df_unpacked.drop(columns=['gene_symbol', 'gene_hgnc_id', 'consequences', 'transcript', 'mane_select'], errors='ignore')
    df = pd.concat([df, df_unpacked], axis=1)
    df = df.drop(columns=['primary_transcript'])

    # Formatting adjustments (ACMG, Effect, ACMG Criteria, Zygosity, Integer Columns)
    df['acmg_classification'] = df['acmg_classification'].astype(str).str.replace('_', ' ').str.title()
    df['effect'] = df['effect'].str.replace(',', ' - ')
    df['acmg_criteria'] = df['acmg_criteria'].str.replace(',', ' - ')
    
    df.loc[df['chr'] == 'M', 'zygosity'] = df.loc[df['chr'] == 'M', 'zygosity'].str.replace('zygous', 'plasmic')
    if gender and gender.lower() == 'male':
        df.loc[(df['chr'].isin(['X', 'Y']) & (df['genotype'].str[0] == df['genotype'].str[-1])), 'zygosity'] = 'hemizygous'

    int_cols = ['aa_end', 'aa_length', 'aa_start', 'cdna_end', 'cdna_length', 'cdna_start', 'cds_end', 'cds_length', 'cds_start', 'exon_count', 'exon_rank', 'exon_rank_end', 'intron_rank', 'intron_rank_end']
    [df.__setitem__(col, pd.to_numeric(df[col], errors='coerce').astype('Int64')) for col in int_cols if col in df.columns]

    # Integration with HPO data and patient phenotypes
    if hpo_data:
        try:
            logger.info("Integrating HPO Data...")
            hpo_df = pd.read_csv(hpo_data, sep='\t')
            df = pd.merge(df, hpo_df, how='left', on='gene_symbol')
            df['NCBI_gene'] = df['NCBI_gene'].astype('Int64')
        except Exception as e:
            logger.error(f"Failed to integrate HPO data: {e}")
            df[['NCBI_gene', 'OMIM_gene', 'OMIM_IDs', 'OMIM', 'Diseases_description', 'HPO_IDs', 'HPO_Terms', 'Gene_description']] = ""
    else:
        logger.warning("No HPO data provided.")
        df[['NCBI_gene', 'OMIM_gene', 'OMIM_IDs', 'OMIM', 'Diseases_description', 'HPO_IDs', 'HPO_Terms', 'Gene_description']] = ""

    if genes_phenotypes and patient_phenotype:
        try:
            logger.info("Integrating Patient Phenotype...")
            with open(patient_phenotype) as f:
                patient_hpo_terms = [line.strip().split('\t')[0] for line in f if line.strip()]        
            
            gene_matches = {}
            with open(genes_phenotypes) as f:
                for line in f:
                    gene, _, hpo_terms = line.strip().split('\t')
                    hpo_set = hpo_terms.split('; ')
                    matched_terms = [t for t in patient_hpo_terms if t in hpo_set]
                    if matched_terms:
                        gene_matches.setdefault(gene, set()).update(matched_terms)

            rows = [(g, len(t), "; ".join(sorted(t))) for g, t in gene_matches.items()]
            hpo_matches_df = pd.DataFrame(rows, columns=["gene_symbol", "Matched_HPO_Count", "Matched_HPO_Terms"])
            df = pd.merge(df, hpo_matches_df, how='left', on='gene_symbol')
            
            df['Matched_HPO_Count'] = df['Matched_HPO_Count'].fillna(0).astype('Int64')
            df['Matched_HPO_Terms'] = df['Matched_HPO_Terms'].fillna("")
            df["Matched_HPO_Ratio"] = (df["Matched_HPO_Count"] / len(patient_hpo_terms)).round(2)
        except Exception as e:
            logger.error(f"Failed to integrate patient phenotypes: {e}")
            df[['Matched_HPO_Count', 'Matched_HPO_Terms', 'Matched_HPO_Ratio']] = ""
    else:
        logger.warning("No patient phenotype data provided.")
        df[['Matched_HPO_Count', 'Matched_HPO_Terms', 'Matched_HPO_Ratio']] = ""

    logger.info("Computing priority scores...")
    df = compute_priority_score(df)
    
    priority_out = output_path.replace("_raw_api.tsv", "_annotated.tsv")
    df.to_csv(priority_out, sep='\t', index=False)
    subprocess.Popen(['gzip', '-f', priority_out])

    clinical_df = df[df['priority_score'] >= 0].copy()
    
    gene_counts_out = output_path.replace("_raw_api.tsv", "_gene_counts.tsv")
    clinical_df[clinical_df['priority_score'] >= 20]['gene_symbol'].value_counts().reset_index().to_csv(gene_counts_out, sep='\t', header=False, index=False)

    clinical_df["Franklin Class"] = '<a href="https://franklin.genoox.com/clinical-db/variant/snp/' + clinical_df["chr"].astype(str) + '-' + clinical_df["pos"].astype(str) + '-' + clinical_df["ref"].astype(str) + '-' + clinical_df["alt"].astype(str) + '-hg38" target="_blank">link</a>'

    # Mapping and Rendering
    col_mapping = {
        'chr':'Chromosome', 'pos':'Position', 'ref':'Reference', 'alt':'Alternate', 'dbsnp':'dbSNP', 'zygosity':'Zygosity', 'genotype':'Genotype',
        'gene_symbol':'Gene', 'NCBI_gene':'NCBI Gene ID', 'OMIM_gene':'OMIM Gene ID', 'gene_hgnc_id':'HGNC ID', 'transcript':'Transcript ID', 'hgvs_c':'hgvsc', 'hgvs_p':'hgvsp', 'effect':'Effect',
        'Franklin Class':'Franklin Class', 'acmg_classification':'GeneBe ACMG Class', 'acmg_score':'GeneBe ACMG Score', 'acmg_criteria':'GeneBe ACMG Criteria', 'clinvar_classification':'ClinVar Classification', 'clinvar_disease':'ClinVar Disease', 'clinvar_review_status':'ClinVar Review Status', 'clinvar_submissions_summary':'ClinVar Submissions',
        'OMIM':'OMIM', 'OMIM_IDs':'OMIM Phenotype IDs', 'Matched_HPO_Count':'Matched HPO Count', 'Matched_HPO_Terms':'Matched HPO Terms', 'Matched_HPO_Ratio':'Matched HPO Ratio', 'HPO_IDs':'HPO IDs', 'HPO_Terms':'HPO Terms', 'Diseases_description':'Disease Summary', 'Gene_description':'Gene Description', 'priority_score':'Priority Score',
        'gnomad_exomes_af':'GnomAD Exomes AF', 'gnomad_genomes_af':'GnomAD Genomes AF', 'gnomad_mito_heteroplasmic':'GnomAD Mito Heteroplasmic AF', 'gnomad_mito_homoplasmic':'GnomAD Mito Homoplasmic AF',
        'alphamissense_prediction':'AlphaMissense Prediction', 'alphamissense_score':'AlphaMissense Score', 'apogee2_prediction':'Apogee2 Prediction', 'apogee2_score':'Apogee2 Score', 'bayesdelnoaf_prediction':'BayesDel NoAF Prediction', 'bayesdelnoaf_score':'BayesDel NoAF Score', 'dbscsnv_ada_prediction':'DbscSNV ADA Prediction', 'dbscsnv_ada_score':'DbscSNV ADA Score', 'mitotip_prediction':'MitoTIP Prediction', 'mitotip_score':'MitoTIP Score', 'phylop100way_prediction':'Phylop 100way Prediction', 'phylop100way_score':'Phylop 100way Score', 'revel_prediction':'REVEL Prediction', 'revel_score':'REVEL Score', 'spliceai_max_prediction':'SpliceAI Max Prediction', 'spliceai_max_score':'SpliceAI Max Score',
        'mane_transcript':'Mane Select', 'aa_alt':'AA Alt', 'aa_end':'AA End', 'aa_length':'AA Length', 'aa_ref':'AA Ref', 'aa_start':'AA Start', 'cdna_end':'cDNA End', 'cdna_length':'cDNA Length', 'cdna_start':'cDNA Start', 'cds_end':'CDS End', 'cds_length':'CDS Length', 'cds_start':'CDS Start', 'exon_count':'Exon Count', 'exon_rank':'Exon Rank', 'exon_rank_end':'Exon Rank End', 'intron_rank':'Intron Rank', 'intron_rank_end':'Intron Rank End'
    }
    
    # Only retain columns that exist in mapping to avoid KeyError
    clinical_df = clinical_df.loc[:, [
        'chr', 'pos', 'ref', 'alt', 'acmg_classification', 'gene_symbol', 'zygosity', 'genotype', 'Franklin Class', 'OMIM', 'OMIM_IDs', 'effect', 'hgvs_c', 'hgvs_p',
        'Matched_HPO_Count', 'Matched_HPO_Terms', 'Matched_HPO_Ratio', 'priority_score', 'NCBI_gene', 'OMIM_gene', 'transcript', 'mane_transcript', 'dbsnp',
        'acmg_score', 'acmg_criteria', 'clinvar_classification', 'clinvar_disease', 'clinvar_review_status', 'clinvar_submissions_summary', 'gene_hgnc_id',
        'gnomad_exomes_af', 'gnomad_genomes_af', 'gnomad_mito_heteroplasmic', 'gnomad_mito_homoplasmic', 'alphamissense_prediction', 'alphamissense_score',
        'apogee2_prediction', 'apogee2_score', 'bayesdelnoaf_prediction', 'bayesdelnoaf_score', 'dbscsnv_ada_prediction', 'dbscsnv_ada_score', 'mitotip_prediction',
        'mitotip_score', 'phylop100way_prediction', 'phylop100way_score', 'revel_prediction', 'revel_score', 'spliceai_max_prediction', 'spliceai_max_score',
        'aa_alt', 'aa_end', 'aa_length', 'aa_ref', 'aa_start', 'cdna_end', 'cdna_length', 'cdna_start', 'cds_end', 'cds_length', 'cds_start', 'exon_count',
        'exon_rank', 'exon_rank_end', 'intron_rank', 'intron_rank_end', 'Gene_description', 'Diseases_description', 'HPO_IDs', 'HPO_Terms']
    ].rename(columns=col_mapping)

    if "OMIM Gene ID" in clinical_df.columns: clinical_df["OMIM Gene ID"] = clinical_df["OMIM Gene ID"].astype(str).str.replace(".0", "", regex=False)
    if "HGNC ID" in clinical_df.columns: clinical_df["HGNC ID"] = clinical_df["HGNC ID"].astype(str).str.replace(".0", "", regex=False)
    if "Gene" in clinical_df.columns: clinical_df["Gene"] = '<a href="https://omim.org/entry/' + clinical_df["OMIM Gene ID"].astype(str) + '" target="_blank">' + clinical_df["Gene"].astype(str) + '</a>'
    if "HGNC ID" in clinical_df.columns: clinical_df["HGNC ID"] = '<a href="https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/' + clinical_df["HGNC ID"].astype(str) + '" target="_blank">' + clinical_df["HGNC ID"].astype(str) + '</a>'
    if "dbSNP" in clinical_df.columns: clinical_df["dbSNP"] = '<a href="https://www.ncbi.nlm.nih.gov/snp/' + clinical_df["dbSNP"].astype(str) + '" target="_blank">' + clinical_df["dbSNP"].astype(str) + '</a>'
    if "OMIM Phenotype IDs" in clinical_df.columns: 
        clinical_df["OMIM Phenotype IDs"] = clinical_df["OMIM Phenotype IDs"].apply(lambda row: '<br>'.join(f'<a href="https://omim.org/entry/{i.replace("OMIM:", "").strip()}" target="_blank">{i.strip()}</a>' for i in str(row).split(';')) if pd.notnull(row) else '')
    
    clinical_output = output_path.replace("_raw_api.tsv", "_clinical.tsv")
    score_10_output = output_path.replace("_raw_api.tsv", "_score_10.tsv")
    score_00_output = output_path.replace("_raw_api.tsv", "_score_00.tsv")
    clinical_df[clinical_df['Priority Score'] >= 20].to_csv(clinical_output, sep='\t', index=False)
    clinical_df[(clinical_df['Priority Score'] < 20) & (clinical_df['Priority Score'] >= 10)].to_csv(score_10_output, sep='\t', index=False)
    clinical_df[(clinical_df['Priority Score'] < 10) & (clinical_df['Priority Score'] >= 00)].to_csv(score_00_output, sep='\t', index=False)
    logger.info(f"Clinical variants saved to: {clinical_output}")

    # Safe Subprocess Execution for HTML Rendering
    try:
        logger.info("Executing HTML renderer...")
        subprocess.run(["python3", os.path.join(script_path, "html_render.py"), clinical_output, os.path.join(script_path, "snv_template.html")], check=True, capture_output=True, text=True)
        subprocess.run(["python3", os.path.join(script_path, "html_render.py"), score_10_output, os.path.join(script_path, "snv_template.html")], check=True, capture_output=True, text=True)
        subprocess.run(["python3", os.path.join(script_path, "html_render.py"), score_00_output, os.path.join(script_path, "snv_template.html")], check=True, capture_output=True, text=True)
        if os.path.exists(clinical_output): os.remove(clinical_output)
        if os.path.exists(score_10_output): os.remove(score_10_output)
        if os.path.exists(score_00_output): os.remove(score_00_output)
    except subprocess.CalledProcessError as e:
        logger.error(f"HTML rendering failed. Stderr: {e.stderr}")
    except FileNotFoundError:
        logger.error("Could not find HTML rendering script or template.")

    # Summary
    elapsed = int(time.time() - start_time)
    rate = int(stats["processed"] / elapsed) if elapsed > 0 else 0
    logger.info("========== SUMMARY ==========")
    logger.info(f"Processed: {stats['processed']} newly annotated | Failed: {stats['failed']}")
    logger.info(f"Time Elapsed: {int(elapsed/60)} mins | Rate: {rate*60} vari/min")
    logger.info("==================== ANNOTATION COMPLETE ====================")

# ---------- CLI ----------
def main():
    import argparse
    parser = argparse.ArgumentParser(description="Annotate VCF with GeneBe API")
    parser.add_argument("vcf", help="Input VCF.GZ file")
    parser.add_argument("--output-prefix", default=None, help="Output TSV file prefix")
    parser.add_argument("--gender", default=None, type=str, help="Patient gender for zygosity inference")
    parser.add_argument("--batch-size", default=1000, type=int, help="GeneBe batch size [1-1000]")
    parser.add_argument("--hpo-data", default=None, help="HPO/OMIM tsv")
    parser.add_argument("--genes-phenotypes", default=None, help="phenotype_to_genes.txt")
    parser.add_argument("--patient-phenotype", default=None, help="header-less TSV of patient HPO terms")
    args = parser.parse_args()

    if not os.path.exists(args.vcf):
        logger.critical("FATAL ERROR: Can't find the specified input VCF. Aborting...")
        sys.exit(1)
    
    if not args.output_prefix: args.output_prefix = args.vcf.replace(".vcf.gz", "")
    output_path = f"{args.output_prefix}_raw_api.tsv"  

    if not (1 <= args.batch_size <= 1000):
        logger.warning('GeneBe batch size must be 1-1000. Using default 1000.')
        args.batch_size = 1000
    
    for file_arg, file_path in [('--hpo-data', args.hpo_data), ('--genes-phenotypes', args.genes_phenotypes), ('--patient-phenotype', args.patient_phenotype)]:
        if file_path and not os.path.exists(file_path):
            logger.warning(f"{file_arg} file not found. Data integration for this metric will be skipped.")
            if file_arg == '--hpo-data': args.hpo_data = None
            else: args.genes_phenotypes, args.patient_phenotype = None, None

    asyncio.run(annotate_vcf(args.vcf, output_path, args.gender, args.batch_size, "hg38", args.hpo_data, args.genes_phenotypes, args.patient_phenotype))

if __name__ == "__main__":
    main()
