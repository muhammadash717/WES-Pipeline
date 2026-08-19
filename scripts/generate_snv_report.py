import sys
import os
import re
import requests
import pandas as pd
from docx import Document
from docx.shared import Inches
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_ALIGN_VERTICAL
import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)

def add_hyperlink(paragraph, url, text, color="0000FF", underline=True):

    # Create the relationship ID
    part = paragraph.part
    r_id = part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)

    # Create the w:hyperlink tag and add needed attributes
    hyperlink = OxmlElement('w:hyperlink')
    hyperlink.set(qn('r:id'), r_id)

    # Create the w:r element (run)
    new_run = OxmlElement('w:r')

    # Create w:rPr element (run properties)
    rPr = OxmlElement('w:rPr')

    # Color
    color_elem = OxmlElement('w:color')
    color_elem.set(qn('w:val'), color)
    rPr.append(color_elem)

    # Underline
    if underline:
        u = OxmlElement('w:u')
        u.set(qn('w:val'), 'single')
        rPr.append(u)
    else:
        u = OxmlElement('w:u')
        u.set(qn('w:val'), 'none')
        rPr.append(u)

    # Set font size (optional)
    sz = OxmlElement('w:sz')
    sz.set(qn('w:val'), '20')  # 10pt
    rPr.append(sz)

    # Add the text
    text_elem = OxmlElement('w:t')
    text_elem.text = text

    # Append all together
    new_run.append(rPr)
    new_run.append(text_elem)
    hyperlink.append(new_run)
    paragraph._p.append(hyperlink)

    return new_run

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

def center_table_content(table, horizontal=True, vertical=True):   
    for row in table.rows:
        for cell in row.cells:
            if horizontal:
                for paragraph in cell.paragraphs:
                    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            if vertical:
                cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

# Set Input and Output files names
input_tsv = sys.argv[1]

file_name = os.path.basename(input_tsv).split(".")[0]
patient_name, patient_id = extract_name_and_format(file_name)

try:
    output_doc = sys.argv[2]
except:
    output_doc = os.path.dirname(input_tsv) + f"./{patient_name} {patient_id} WES Report.docx"

# Load TSV file into DataFrame
df = pd.read_csv(input_tsv, sep="\t", keep_default_na=False)

if "Report" not in df.columns: # For older versions before adding "Report" column (deprecated)
    df["Report"] = "Primary"

empty_row = pd.DataFrame([[None] * len(df.columns)], columns=df.columns)
primary_variants = df[df["Report"] == "Primary"]
secondary_variants = df[df["Report"] == "Secondary"]
attached_variants = df[df["Report"] == "Attached"]

# Create a new Word Document
doc = Document()

# Set margins
for section in doc.sections:
    section.top_margin = Inches(1)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(0.5)
    section.right_margin = Inches(0.5)


### Header & Personal Information Section ###

doc.add_heading("GENETIC DIAGNOSTIC REPORT", 0)

doc.add_heading('Patient Information', level=1)
table = doc.add_table(rows=2, cols=4)
table.style = 'Light Grid'

# Headers
hdr_cells = table.rows[0].cells
hdr_cells[0].text = 'Patient Name'
hdr_cells[1].text = 'Sample ID'
hdr_cells[2].text = 'Sex'
hdr_cells[3].text = 'Service'
# Rows
row_cells = table.rows[1].cells
row_cells[0].text = patient_name
row_cells[1].text = patient_id
row_cells[2].text = '*'
row_cells[3].text = 'WES + CNV'

table.alignment = WD_TABLE_ALIGNMENT.CENTER
table.allow_autofit = True
center_table_content(table)

doc.add_heading("Single Nucleotide Variants and Small INDELs", level=1)


### Primary Findings Section ###
if len(primary_variants) > 0:
    doc.add_heading('Primary Findings', level=2)
    table = doc.add_table(rows=1, cols=5)
    table.style = 'Light Shading'
    hdr_cells = table.rows[0].cells
    hdr_cells[0].text = 'Gene'
    hdr_cells[1].text = 'Variant'
    hdr_cells[2].text = 'Zygosity'
    hdr_cells[3].text = 'Class'
    hdr_cells[4].text = 'Disease'

    for _, row in pd.concat([primary_variants, empty_row], ignore_index=True).iterrows():
        r = table.add_row().cells
        gene = str(row.get("Gene"))
        gene_omim_id = str(row.get("OMIM Gene ID"))

        r[0].text = gene + "\n(" + str(row.get("Transcript ID")).split(".")[0] + ")"
        r[1].text = str(row.get("hgvsc")) + ("; " + str(row.get("hgvsp")) if row.get("hgvsp") else "")
        r[2].text = str(row.get(f"Zygosity"))
        r[3].text = ' '.join(re.findall(r'[A-Z][a-z]*', str(row.get("GeneBe ACMG Class"))))

        r[4].text = "- " + str(row.get("OMIM")).replace(" | ", "\n- ") + "\n"
        add_hyperlink(r[4].paragraphs[-1], f"https://www.omim.org/entry/{gene_omim_id}", f"{gene} - OMIM: {gene_omim_id}")

    last_row = table.rows[len(table.rows) - 1]
    table._tbl.remove(last_row._tr)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.allow_autofit = True
    center_table_content(table)


### Secondary Findings Section ###
if len(secondary_variants) > 0:
    doc.add_heading('Secondary Findings', level=2)
    table = doc.add_table(rows=1, cols=5)
    table.style = 'Light Shading'
    hdr_cells = table.rows[0].cells
    hdr_cells[0].text = 'Gene'
    hdr_cells[1].text = 'Variant'
    hdr_cells[2].text = 'Zygosity'
    hdr_cells[3].text = 'Class'
    hdr_cells[4].text = 'Disease'

    for _, row in pd.concat([secondary_variants, empty_row], ignore_index=True).iterrows():
        r = table.add_row().cells
        gene = str(row.get("Gene"))
        gene_omim_id = str(row.get("OMIM Gene ID"))

        r[0].text = gene + "\n(" + str(row.get("Transcript ID")).split(".")[0] + ")"
        r[1].text = str(row.get("hgvsc")) + ("; " + str(row.get("hgvsp")) if row.get("hgvsp") else "")
        r[2].text = str(row.get(f"Zygosity"))
        r[3].text = ' '.join(re.findall(r'[A-Z][a-z]*', str(row.get("GeneBe ACMG Class"))))

        r[4].text = "- " + str(row.get("OMIM")).replace(" | ", "\n- ") + "\n"
        add_hyperlink(r[4].paragraphs[-1], f"https://www.omim.org/entry/{gene_omim_id}", f"{gene} - OMIM: {gene_omim_id}")

    last_row = table.rows[len(table.rows) - 1]
    table._tbl.remove(last_row._tr)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.allow_autofit = True
    center_table_content(table)


### Attached Findings Section ###
if len(attached_variants) > 0:
    doc.add_heading('Attached Findings', level=2)
    table = doc.add_table(rows=1, cols=5)
    table.style = 'Light Shading'
    hdr_cells = table.rows[0].cells
    hdr_cells[0].text = 'Gene'
    hdr_cells[1].text = 'Variant'
    hdr_cells[2].text = 'Zygosity'
    hdr_cells[3].text = 'Class'
    hdr_cells[4].text = 'Disease'

    for _, row in pd.concat([attached_variants, empty_row], ignore_index=True).iterrows():
        r = table.add_row().cells
        gene = str(row.get("Gene"))
        gene_omim_id = str(row.get("OMIM Gene ID"))

        r[0].text = gene + "\n(" + str(row.get("Transcript ID")).split(".")[0] + ")"
        r[1].text = str(row.get("hgvsc")) + ("; " + str(row.get("hgvsp")) if row.get("hgvsp") else "")
        r[2].text = str(row.get(f"Zygosity"))
        r[3].text = ' '.join(re.findall(r'[A-Z][a-z]*', str(row.get("GeneBe ACMG Class"))))

        r[4].text = "- " + str(row.get("OMIM")).replace(" | ", "\n- ") + "\n"
        add_hyperlink(r[4].paragraphs[-1], f"https://www.omim.org/entry/{gene_omim_id}", f"{gene} - OMIM: {gene_omim_id}")

    last_row = table.rows[len(table.rows) - 1]
    table._tbl.remove(last_row._tr)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.allow_autofit = True
    center_table_content(table)


### Biological Interpretation of Primary Variants Section ###
if len(primary_variants) > 0:
    doc.add_heading('Biological Interpretation of Primary Findings', level=1)

    for _, row in primary_variants.iterrows():

        variant_type = str(row.get("Effect", ""))
        hgvsc = str(row.get("hgvsc", ""))
        hgvsp = str(row.get("hgvsp", ""))
        zygosity = str(row.get(f"Zygosity", ""))
        exon_rank = str(row.get("Exon Rank", ""))
        exon_count = str(row.get("Exon Count", ""))
        intron_rank = str(row.get("Intron Rank", ""))
        amino_acid = f'{str(row.get("AA Start", ""))}/{str(row.get("AA Length", ""))}'

        if len(exon_rank) > 0:
            segment = 'exon'
            segment_number = f'{int(exon_rank)}/{exon_count}'
        else:
            segment = 'intron'
            segment_number = f'{int(intron_rank)}/{int(exon_count)-1}'

        transcript_id = str(row.get("Transcript ID", ""))
        gene = str(row.get("Gene", ""))
        disease = str(row.get("OMIM", ""))
        acmg = str(row.get("GeneBe ACMG Class", ""))
        clinvar_class = str(row.get("ClinVar Classification", ""))
        hgnc_id = str(row.get("HGNC ID", ""))
        gene_description = str(row.get("Gene Description", ""))
        gene_omim_id = str(row.get("OMIM Gene ID", ""))
        disease_omim_ids = str(row.get("OMIM Phenotype IDs", ""))
        dbsnp = str(row.get("dbSNP"))
        diseases_description = str(row.get("Disease Summary", ""))

        variant_paragraph = f"The {variant_type} variant {hgvsc}, is found in {zygosity} state in {segment} {segment_number} of transcript {transcript_id} of the {gene} gene. "

        if len(hgvsp) > 0:
            variant_paragraph = variant_paragraph + f"The protein-level change is {hgvsp} affecting amino acid(s) {amino_acid}. "

        variant_paragraph = variant_paragraph + f"In silico prediction algorithms estimate that this variant would have the following effects: "

        computational_sources = ["REVEL", "AlphaMissense", "BayesDel NoAF", "Phylop 100way", "SpliceAI Max", "DbscSNV ADA", "Apogee2", "MitoTIP"]
        for tool in computational_sources:
            score = str(row.get(tool+" Score", ""))
            if len(score) > 0:
                pred = str(row.get(f"{tool} Prediction"))
                variant_paragraph = variant_paragraph + f"{pred} ({tool} = {score}), "

        variant_paragraph = variant_paragraph[:-2] + ". "

        if len(clinvar_class) > 0:
            variant_paragraph = variant_paragraph + f"In the NCBI ClinVar database, it is described as a \"{clinvar_class}\" variant. "
        else:
            variant_paragraph = variant_paragraph + "In the NCBI ClinVar database, it has not been described. "
        
        if dbsnp != "nan":
            variant_paragraph = variant_paragraph + f'It has the dbSNP accession number {dbsnp}. '
        else:
            variant_paragraph = variant_paragraph + "It does not have a dbSNP accession number. "
        
        gnomad_exomes_af = str(row.get("GnomAD Exomes AF"))
        gnomad_genomes_af = str(row.get("GnomAD Genomes AF"))
        if len(gnomad_genomes_af) > 0 or len(gnomad_exomes_af) > 0:
            variant_paragraph = variant_paragraph + f"Finally, it has been identified in gnomAD with frequency (AF): gnomAD Exome={gnomad_exomes_af or None} and gnomAD Genome={gnomad_genomes_af or None}. "
        else:
            variant_paragraph = variant_paragraph + "Finally, it has not been identified in gnomAD. "
        
        variant_paragraph = variant_paragraph + f"With this information, we classify this change as {' '.join(re.findall(r'[A-Z][a-z]*', acmg))}."
        
        doc.add_heading(f"{hgvsc} in the gene {gene}", level=2)
        doc.add_paragraph(variant_paragraph)
        for disease in diseases_description.split(" | "):
            doc.add_paragraph(f"** OMIM description for " + disease)
        doc.add_paragraph(f"** NCBI Summary for the gene {gene}: {gene_description}")

### Biological Interpretation of Secondary Variants Section ###
if len(secondary_variants) > 0:
    doc.add_heading('Biological Interpretation of Secondary Findings', level=1)

    for _, row in secondary_variants.iterrows():

        variant_type = str(row.get("Effect", ""))
        hgvsc = str(row.get("hgvsc", ""))
        hgvsp = str(row.get("hgvsp", ""))
        zygosity = str(row.get(f"Zygosity", ""))
        exon_rank = str(row.get("Exon Rank", ""))
        exon_count = str(row.get("Exon Count", ""))
        intron_rank = str(row.get("Intron Rank", ""))
        amino_acid = f'{str(row.get("AA Start", ""))}/{str(row.get("AA Length", ""))}'

        if len(exon_rank) > 0:
            segment = 'exon'
            segment_number = f'{int(exon_rank)}/{exon_count}'
        else:
            segment = 'intron'
            segment_number = f'{int(intron_rank)}/{int(exon_count)-1}'

        transcript_id = str(row.get("Transcript ID", ""))
        gene = str(row.get("Gene", ""))
        disease = str(row.get("OMIM", ""))
        acmg = str(row.get("GeneBe ACMG Class", ""))
        clinvar_class = str(row.get("ClinVar Classification", ""))
        hgnc_id = str(row.get("HGNC ID", ""))
        gene_description = str(row.get("Gene Description", ""))
        gene_omim_id = str(row.get("OMIM Gene ID", ""))
        disease_omim_ids = str(row.get("OMIM Phenotype IDs", ""))
        dbsnp = str(row.get("dbSNP"))
        diseases_description = str(row.get("Disease Summary", ""))

        variant_paragraph = f"The {variant_type} variant {hgvsc}, is found in {zygosity} state in {segment} {segment_number} of transcript {transcript_id} of the {gene} gene. "

        if len(hgvsp) > 0:
            variant_paragraph = variant_paragraph + f"The protein-level change is {hgvsp} affecting amino acid(s) {amino_acid}. "

        variant_paragraph = variant_paragraph + f"In silico prediction algorithms estimate that this variant would have the following effects: "

        computational_sources = ["REVEL", "AlphaMissense", "BayesDel NoAF", "Phylop 100way", "SpliceAI Max", "DbscSNV ADA", "Apogee2", "MitoTIP"]
        for tool in computational_sources:
            score = str(row.get(tool+" Score", ""))
            if len(score) > 0:
                pred = str(row.get(f"{tool} Prediction"))
                variant_paragraph = variant_paragraph + f"{pred} ({tool} = {score}), "

        variant_paragraph = variant_paragraph[:-2] + ". "

        if len(clinvar_class) > 0:
            variant_paragraph = variant_paragraph + f"In the NCBI ClinVar database, it is described as a \"{clinvar_class}\" variant. "
        else:
            variant_paragraph = variant_paragraph + "In the NCBI ClinVar database, it has not been described. "
        
        if dbsnp != "nan":
            variant_paragraph = variant_paragraph + f'It has the dbSNP accession number {dbsnp}. '
        else:
            variant_paragraph = variant_paragraph + "It does not have a dbSNP accession number. "
        
        gnomad_exomes_af = str(row.get("GnomAD Exomes AF"))
        gnomad_genomes_af = str(row.get("GnomAD Genomes AF"))
        if len(gnomad_genomes_af) > 0 or len(gnomad_exomes_af) > 0:
            variant_paragraph = variant_paragraph + f"Finally, it has been identified in gnomAD with frequency (AF): gnomAD Exome={gnomad_exomes_af or None} and gnomAD Genome={gnomad_genomes_af or None}. "
        else:
            variant_paragraph = variant_paragraph + "Finally, it has not been identified in gnomAD. "
        
        variant_paragraph = variant_paragraph + f"With this information, we classify this change as {' '.join(re.findall(r'[A-Z][a-z]*', acmg))}."
        
        doc.add_heading(f"{hgvsc} in the gene {gene}", level=2)
        doc.add_paragraph(variant_paragraph)
        for disease in diseases_description.split(" | "):
            doc.add_paragraph(f"** OMIM description for " + disease)
        doc.add_paragraph(f"** NCBI Summary for the gene {gene}: {gene_description}")

### Biological Interpretation of Attached Variants Section ###
if len(attached_variants) > 0:
    doc.add_heading('Biological Interpretation of Attached Findings', level=1)

    for _, row in attached_variants.iterrows():

        variant_type = str(row.get("Effect", ""))
        hgvsc = str(row.get("hgvsc", ""))
        hgvsp = str(row.get("hgvsp", ""))
        zygosity = str(row.get(f"Zygosity", ""))
        exon_rank = str(row.get("Exon Rank", ""))
        exon_count = str(row.get("Exon Count", ""))
        intron_rank = str(row.get("Intron Rank", ""))
        amino_acid = f'{str(row.get("AA Start", ""))}/{str(row.get("AA Length", ""))}'

        if len(exon_rank) > 0:
            segment = 'exon'
            segment_number = f'{int(exon_rank)}/{exon_count}'
        else:
            segment = 'intron'
            segment_number = f'{int(intron_rank)}/{int(exon_count)-1}'

        transcript_id = str(row.get("Transcript ID", ""))
        gene = str(row.get("Gene", ""))
        disease = str(row.get("OMIM", ""))
        acmg = str(row.get("GeneBe ACMG Class", ""))
        clinvar_class = str(row.get("ClinVar Classification", ""))
        hgnc_id = str(row.get("HGNC ID", ""))
        gene_description = str(row.get("Gene Description", ""))
        gene_omim_id = str(row.get("OMIM Gene ID", ""))
        disease_omim_ids = str(row.get("OMIM Phenotype IDs", ""))
        dbsnp = str(row.get("dbSNP"))
        diseases_description = str(row.get("Disease Summary", ""))

        variant_paragraph = f"The {variant_type} variant {hgvsc}, is found in {zygosity} state in {segment} {segment_number} of transcript {transcript_id} of the {gene} gene. "

        if len(hgvsp) > 0:
            variant_paragraph = variant_paragraph + f"The protein-level change is {hgvsp} affecting amino acid(s) {amino_acid}. "

        variant_paragraph = variant_paragraph + f"In silico prediction algorithms estimate that this variant would have the following effects: "

        computational_sources = ["AlphaMissense", "Apogee2", "BayesDel NoAF", "DbscSNV ADA", "MitoTIP", "Phylop 100way", "REVEL", "SpliceAI Max"]
        for tool in computational_sources:
            score = str(row.get(tool+" Score", ""))
            if len(score) > 0:
                pred = str(row.get(f"{tool} Prediction"))
                variant_paragraph = variant_paragraph + f"{pred} ({tool} = {score}), "

        variant_paragraph = variant_paragraph[:-2] + ". "

        if len(clinvar_class) > 0:
            variant_paragraph = variant_paragraph + f"In the NCBI ClinVar database, it is described as a \"{clinvar_class}\" variant. "
        else:
            variant_paragraph = variant_paragraph + "In the NCBI ClinVar database, it has not been described. "
        
        if dbsnp != "nan":
            variant_paragraph = variant_paragraph + f'It has the dbSNP accession number {dbsnp}. '
        else:
            variant_paragraph = variant_paragraph + "It does not have a dbSNP accession number. "
        
        gnomad_exomes_af = str(row.get("GnomAD Exomes AF"))
        gnomad_genomes_af = str(row.get("GnomAD Genomes AF"))
        if len(gnomad_genomes_af) > 0 or len(gnomad_exomes_af) > 0:
            variant_paragraph = variant_paragraph + f"Finally, it has been identified in gnomAD with frequency (AF): gnomAD Exome={gnomad_exomes_af or None} and gnomAD Genome={gnomad_genomes_af or None}. "
        else:
            variant_paragraph = variant_paragraph + "Finally, it has not been identified in gnomAD. "
        
        variant_paragraph = variant_paragraph + f"With this information, we classify this change as {' '.join(re.findall(r'[A-Z][a-z]*', acmg))}."
        
        doc.add_heading(f"{hgvsc} in the gene {gene}", level=2)
        doc.add_paragraph(variant_paragraph)
        for disease in diseases_description.split(" | "):
            doc.add_paragraph(f"** OMIM description for " + disease)
        doc.add_paragraph(f"** NCBI Summary for the gene {gene}: {gene_description}")

# 4. Additional Fields
doc.add_heading('Methodology', level=1)
doc.add_paragraph("1. DNA extraction and quantification.\n2. Preparation of a genomic DNA library.\n3. Capture of the target regions by hybridization with probes in solution.\n4. Clonal amplification and sequencing of the selected gene through paired-end strategy.\n5. The average read depth of this sample is above 40x.\n6. Bioinformatics study of the DNA sequence obtained by comparison with a reference genomic sequence (GRCh38). Target regions include exons and adjacent intronic regions (±20bp) of the gene analysed.\n7. According to the information available about the patient, our diagnostic algorithm consists of:\n    - Selection of gene associated with the clinical phenotype of the patient:\n    - Study of point mutations and small InDels:\n a) Analysis of variants described in ClinVar (Pathogenic and probably pathogenic) or with a deleterious effect (frameshift, stop codon, nonsense, essential splicing, etc.).\n b) This analysis considers those variants with a number of readings >= 10x and a variant/reading ratio >0,2.\n c) Confirmation by Sanger sequencing of the pathogenic and probably pathogenic indels longer than 1bp, with low quality value and/or located in complex regions.\n    - Screening of CNVs:\n a) Clinical evaluation of CNVs identified in the gene analysed. Only those variants in genes whose associated phenotypes could be compatible with the suspected diagnosis in the patient will be reported. The CNVs analyzed will be classified into one of the following categories: pathogenic, probably pathogenic, variant of uncertain significance, probably benign or benign. This classification will be made based on the information available and taking into account the recommendations proposed in the ACMG guidelines. Probably benign and benign CNVs will not be reported.\n b) Automatic selection of control samples according to the coverage characteristics of the sample under study (10-20 control samples with an R2>= 0.9).\n c) Normalisation of the data of each sample based on the size of the fragment library and other biases.\n d) Comparison of the analysed sample with the reference samples and copy number calling.\n e) Annotation of candidate CNVs if:\n * It has a Copy Number value <= 1.5 (deletion) or >= 2.5 (duplication).\n * It includes >= 4 bins (panel) / 6 bins (exome).\n * It has a CNid score value >= 5.\n * The proportion of conflicting windows is <50%.\nOnly those CNVs with a statistical significance lower than p<0.05 (False Discovery Rate<5%) are reported. Those CNVs that do not meet these criteria are not analysed.")

doc.add_heading('Technical Limitations', level=1)
doc.add_paragraph("- In this analysis there may be regions with coverage less than the limit indicated above. The regions with special sensitivity to coverage decrease are those with high complexity (high CG content, repetitive regions, etc.).\n- The NGS technology based on the capture/enrichment through hybridization probes is not able to distinguish between high homology regions (homologous gene, pseudogenes, gene families, etc.) and may lead to false positives / negatives.\n- This study is based on the sequencing of the coding regions and adjacent intronic areas. Large deletions and rearrangements, or deep intronic mutations, would not be detected with this methodology.\n- This study is focused on the analysis of monogenic diseases in which it is possible to establish a cause-effect relationship between the presence of a variant and the development of the disease. Haplotypes or risk polymorphisms associated with diseases require other factors for their development, so they are beyond the scope of this analysis and will not be reported.\n- This methodology does not allow the detection of low proportion-mosaicisms.\n- The genes analysed in this study are directly related to the patient's clinical information provided by the physician.\n- The CNVs present in this screening report must be confirmed using an additional methodology for diagnostic purposes.\n- The NGS methodology does not allow the detection of mosaicisms, balanced chromosomal rearrangements or nucleotide expansions.\n- The chromosomal location reported refers to the CNV detected by NGS data. The technology used, based on capture probes, only covers exonic regions and essential splicing regions, so the real size of the CNV may differ from that reported in this study, as well as the break points involved in the formation of the CNV.\n- The number of copies identified in conflict regions can lead to false positives / negatives, therefore they are not reported. These results are due to variations in coverage in regions with a high proportion of conflictive windows (> 50% of windows). We consider a window as conflictive if it has overlap with a repetitive genomic element, with pseudogenes or regions of high homology, low coverage in all control samples, GC content lower than 20% or higher than 70%.")

doc.add_heading('Notes', level=1)
doc.add_paragraph("1. We assumed the existence of informed consent.\n2. Patient details included in this study are confidential and must be handled with strict confidentiality criteria.\n3. Clinical and biological interpretations are based on the bibliography currently available.\n4. The results obtained in this report should be considered in the context of other clinical and pathological factors of the patient.\n5. Paragraphs starting with ** are auto-generated and may not be available for some genes/diseases.")

doc.add_heading('Filters Used', level=1)
doc.add_paragraph("1. Read depth >= 20\n2. Variant frequency in gnomAD < 1%\n3. Gene is associated with OMIM disease.\n4. ACMG Class I, II, or III (P, LP, VUS).\n5. For CNVs: Some breakpoints affect a gene that is associated with OMIM disease")

# Save the document
doc.save(output_doc)
print(f"DOCX report has been saved to {output_doc}")
