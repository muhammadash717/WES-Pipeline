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
import pandas as pd
import subprocess

# ---------- VARIABLES ----------
script_path = os.path.dirname(os.path.realpath(__file__))

input_tsv = sys.argv[1]

str_cols = {i: "str" for i in ['chr', 'apogee2_prediction', 'mitotip_prediction', 'OMIM_IDs', 'OMIM', 'Diseases_description', 'HPO_IDs', 'HPO_Terms', 'Matched_HPO_Terms']}
df = pd.read_csv(input_tsv, sep='\t', dtype=str_cols, na_values=['', '.', 'NA', 'N/A', 'nan', 'NaN', 'null'])

str_cols = ['alphamissense_prediction', 'apogee2_prediction', 'bayesdelnoaf_prediction', 'computational_prediction_selected', 'dbscsnv_ada_prediction',
            'mitotip_prediction', 'phylop100way_prediction', 'revel_prediction', 'splice_prediction_selected', 'spliceai_max_prediction',
            'chr', 'OMIM_IDs', 'OMIM', 'Diseases_description', 'HPO_IDs', 'HPO_Terms', 'Matched_HPO_Terms']

df = pd.read_csv(input_tsv, sep='\t',
                    dtype={i: "str" for i in str_cols},
                    na_values=['', '.', 'NA', 'N/A', 'nan', 'NaN', 'null'])


# converted_df = df[df['priority_score'] >= 10].copy()
converted_df = df.copy()

converted_df["Franklin Class"] = '<a href="https://franklin.genoox.com/clinical-db/variant/snp/' + converted_df["chr"].astype(str) + '-' + converted_df["pos"].astype(str) + '-' + converted_df["ref"].astype(str) + '-' + converted_df["alt"].astype(str) + '-hg38" target="_blank">link</a>'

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
converted_df = converted_df.loc[:, [
    'chr', 'pos', 'ref', 'alt', 'acmg_classification', 'gene_symbol', 'zygosity', 'genotype', 'Franklin Class', 'OMIM', 'OMIM_IDs', 'effect', 'hgvs_c', 'hgvs_p',
    'Matched_HPO_Count', 'Matched_HPO_Terms', 'Matched_HPO_Ratio', 'priority_score', 'NCBI_gene', 'OMIM_gene', 'transcript', 'mane_transcript', 'dbsnp',
    'acmg_score', 'acmg_criteria', 'clinvar_classification', 'clinvar_disease', 'clinvar_review_status', 'clinvar_submissions_summary', 'gene_hgnc_id',
    'gnomad_exomes_af', 'gnomad_genomes_af', 'gnomad_mito_heteroplasmic', 'gnomad_mito_homoplasmic', 'alphamissense_prediction', 'alphamissense_score',
    'apogee2_prediction', 'apogee2_score', 'bayesdelnoaf_prediction', 'bayesdelnoaf_score', 'dbscsnv_ada_prediction', 'dbscsnv_ada_score', 'mitotip_prediction',
    'mitotip_score', 'phylop100way_prediction', 'phylop100way_score', 'revel_prediction', 'revel_score', 'spliceai_max_prediction', 'spliceai_max_score',
    'aa_alt', 'aa_end', 'aa_length', 'aa_ref', 'aa_start', 'cdna_end', 'cdna_length', 'cdna_start', 'cds_end', 'cds_length', 'cds_start', 'exon_count',
    'exon_rank', 'exon_rank_end', 'intron_rank', 'intron_rank_end', 'Gene_description', 'Diseases_description', 'HPO_IDs', 'HPO_Terms']
].rename(columns=col_mapping)

if "OMIM Gene ID" in converted_df.columns: converted_df["OMIM Gene ID"] = converted_df["OMIM Gene ID"].astype(str).str.replace(".0", "", regex=False)
if "HGNC ID" in converted_df.columns: converted_df["HGNC ID"] = converted_df["HGNC ID"].astype(str).str.replace(".0", "", regex=False)
if "Gene" in converted_df.columns: converted_df["Gene"] = '<a href="https://omim.org/entry/' + converted_df["OMIM Gene ID"].astype(str) + '" target="_blank">' + converted_df["Gene"].astype(str) + '</a>'
if "HGNC ID" in converted_df.columns: converted_df["HGNC ID"] = '<a href="https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/' + converted_df["HGNC ID"].astype(str) + '" target="_blank">' + converted_df["HGNC ID"].astype(str) + '</a>'
if "dbSNP" in converted_df.columns: converted_df["dbSNP"] = '<a href="https://www.ncbi.nlm.nih.gov/snp/' + converted_df["dbSNP"].astype(str) + '" target="_blank">' + converted_df["dbSNP"].astype(str) + '</a>'
if "OMIM Phenotype IDs" in converted_df.columns: 
    converted_df["OMIM Phenotype IDs"] = converted_df["OMIM Phenotype IDs"].apply(lambda row: '<br>'.join(f'<a href="https://omim.org/entry/{i.replace("OMIM:", "").strip()}" target="_blank">{i.strip()}</a>' for i in str(row).split(';')) if pd.notnull(row) else '')

converted_output = input_tsv.replace(".tsv", "_converted_clinical.tsv")
converted_df.to_csv(converted_output, sep='\t', index=False)

subprocess.run(["python3", os.path.join(script_path, "html_render.py"), converted_output, os.path.join(script_path, "snv_template.html")], check=True, capture_output=True, text=True)
os.rename(converted_output.replace(".tsv", ".html"), input_tsv.replace(".tsv", ".html"))
if os.path.exists(converted_output): os.remove(converted_output)