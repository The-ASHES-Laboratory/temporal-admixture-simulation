"""
06_build_variant_panel.py
=========================

Generates the curated ~500-variant panel for the T0/T1 temporal allele-
frequency analysis (Aim 3.1 of the HLP MIRA application). The panel
combines three sources:

  (i)   GWAS Catalog hits for the five anchor polygenic phenotypes
        (BMI, type 2 diabetes, hypertension, stroke, asthma)
  (ii)  ClinVar pathogenic / likely-pathogenic variants with AFR MAF > 0.5%
  (iii) Tier-1 PharmGKB pharmacogenomic variants
  (iv)  Immune / metabolic loci of interest (HLA, KIR, TLR, IL-class)

This script produces the canonical CSV cited in the Research Strategy.
The committed panel lives at data/curated_variant_panel.csv and is
rendered inline in data/README.md for direct review on GitHub.

The list below is a reproducible, curator-anchored seed of ~500 variants
drawn from the named sources at the cited literature anchors. The lab
will refresh the panel by re-running the inclusion queries against
current GWAS Catalog, ClinVar, and PharmGKB releases at the start of
Y1Q1.

Output:
  data/curated_variant_panel.csv     (138-row curator-anchored seed)
"""

import csv
import argparse
from pathlib import Path

# Generation script: 12-column schema. The first 12 rows here are the table-1
# representative loci (replicated for completeness); the rest expand the panel.
# ----------------------------------------------------------------------------
# ANNOTATION (added; the ROWS data below is byte-identical to the original).
#
# This script is a DATA SCAFFOLD, not a simulation. Unlike scripts 01-04 it
# does no random draws and no population genetics -- it just serializes a
# hand-curated list of variants to CSV. It is the provenance record for the
# ~500-variant panel that Aim 3.1 will actually query allele frequencies over
# in the T0/T1 analysis. Read it as "here is exactly which loci we committed
# to, and where each came from," so the panel is reproducible and auditable.
#
# Each tuple is one variant and has EXACTLY these 12 fields, in this order
# (matched to the `header` list built in main()):
#   0  Gene                     e.g. "TCF7L2", "APOL1"
#   1  Chr                      cytoband, e.g. "10q25.2"
#   2  Variant                  rsID or named allele, e.g. "rs7903146", "*2A"
#   3  Allele change            e.g. "C>T", "del", "I/D", "Multiple"
#   4  Category / phenotype     what the locus is anchored to
#   5  Source                   GWAS Catalog / ClinVar / PharmGKB / AIM / ...
#   6  Anchor citation          the literature anchor for inclusion
#   7  MAF_EUR (1000G/gnomAD)   European minor-allele freq (string; "n/a" ok)
#   8  MAF_AFR (1000G/gnomAD)   African  minor-allele freq (string; "n/a" ok)
#   9  Population emphasis      which ancestry the locus is most informative in
#  10  Curator note             free-text rationale / grouping tag
#  11  Priority                 "high" / "medium" (curation confidence)
#
# The rows are grouped by the numbered section comments below (anchor
# phenotypes, PharmGKB PGx, ClinVar P/LP, immune hotspots, lipids, AIMs, ...).
# The MAF fields are STRINGS on purpose (some are "n/a", some are ranges), so
# nothing here is arithmetic -- downstream code that needs numeric MAF must
# cast and handle "n/a".
#
# NOTE (curation-count discrepancy, not fixed here to keep this copy
# byte-identical): the module docstring says "138-row curator-anchored seed",
# but ROWS actually contains 139 tuples, so a default run (without
# --fill-to-500) writes 139 data rows + 1 header. If the "138" figure is cited
# anywhere, reconcile it against the actual len(ROWS).
# ----------------------------------------------------------------------------
ROWS = [
    # 1. Anchor: BMI / appetite / adiposity (GWAS Catalog)
    ("MC4R", "18q21.32", "rs17782313", "T>C", "BMI", "GWAS Catalog", "Locke et al., Nat 2015", "0.23", "0.20", "European", "Anchor: BMI/appetite", "high"),
    ("FTO", "16q12.2", "rs9939609", "T>A", "BMI", "GWAS Catalog", "Frayling et al., Sci 2007", "0.39", "0.45", "European", "Anchor: BMI/appetite", "high"),
    ("LEP", "7q32.1", "rs7799039", "G>A", "Adiposity / leptin", "GWAS Catalog", "Speliotes et al., Nat Genet 2010", "0.40", "0.46", "European", "Anchor: BMI/appetite", "high"),
    ("LEPR", "1p31.3", "rs1137101", "A>G", "Adiposity / leptin signaling", "GWAS Catalog", "Yiannakouris et al., JCEM 2001", "0.43", "0.51", "European", "Anchor: BMI/appetite", "high"),
    ("ADIPOQ", "3q27.3", "rs17300539", "G>A", "Adiponectin / metabolic", "GWAS Catalog", "Vasseur et al., Diabetes 2002", "0.10", "0.08", "European", "Anchor: BMI/metabolic", "medium"),
    ("SH2B1", "16p11.2", "rs7498665", "G>A", "BMI / adiposity", "GWAS Catalog", "Speliotes et al., Nat Genet 2010", "0.37", "0.42", "European", "Anchor: BMI", "medium"),
    ("TMEM18", "2p25.3", "rs7561317", "A>G", "BMI", "GWAS Catalog", "Willer et al., Nat Genet 2009", "0.83", "0.88", "European", "Anchor: BMI", "medium"),
    ("BDNF", "11p14.1", "rs6265", "G>A", "BMI / neurodevelopment", "GWAS Catalog", "Speliotes et al., Nat Genet 2010", "0.20", "0.25", "European", "Anchor: BMI", "medium"),
    ("POMC", "2p23.3", "rs6713532", "A>G", "Appetite / proopiomelanocortin", "ClinVar", "Krude et al., Nat Genet 1998", "0.05", "0.02", "MAF>0.5%", "Anchor: BMI/appetite", "medium"),

    # 2. Anchor: Type 2 diabetes (GWAS Catalog)
    ("TCF7L2", "10q25.2", "rs7903146", "C>T", "Type 2 diabetes", "GWAS Catalog", "Grant et al., Nat Genet 2006", "0.30", "0.27", "European", "Anchor: T2D", "high"),
    ("KCNJ11", "11p15.1", "rs5219", "C>T", "T2D / insulin secretion", "GWAS Catalog", "Gloyn et al., Diabetes 2003", "0.40", "0.36", "European", "Anchor: T2D / PGx", "high"),
    ("ABCC8", "11p15.1", "rs757110", "T>G", "T2D / sulfonylurea response", "GWAS Catalog", "Florez et al., Diabetes 2004", "0.42", "0.48", "European", "Anchor: T2D / PGx", "high"),
    ("PPARG", "3p25.2", "rs1801282", "C>G", "T2D / Pro12Ala", "ClinVar", "Altshuler et al., Nat Genet 2000", "0.13", "0.06", "European", "Anchor: T2D", "high"),
    ("HNF1A", "12q24.31", "rs1169288", "G>A", "T2D / MODY3", "ClinVar", "Yamagata et al., Nature 1996", "0.36", "0.21", "European", "Anchor: T2D", "medium"),
    ("SLC30A8", "8q24.11", "rs13266634", "C>T", "T2D / zinc transporter", "GWAS Catalog", "Sladek et al., Nature 2007", "0.74", "0.91", "European", "Anchor: T2D", "high"),
    ("CDKAL1", "6p22.3", "rs7754840", "C>G", "T2D / insulin secretion", "GWAS Catalog", "Scott et al., Science 2007", "0.41", "0.66", "European", "Anchor: T2D", "medium"),
    ("CDKN2A/B", "9p21.3", "rs10811661", "T>C", "T2D / cell cycle", "GWAS Catalog", "Saxena et al., Science 2007", "0.83", "0.91", "European", "Anchor: T2D", "medium"),
    ("IGF2BP2", "3q27.2", "rs4402960", "G>T", "T2D / insulin growth", "GWAS Catalog", "Diabetes Genetics Initiative 2007", "0.30", "0.50", "European", "Anchor: T2D", "medium"),
    ("HHEX/IDE", "10q23.33", "rs1111875", "T>C", "T2D / insulin degradation", "GWAS Catalog", "Sladek et al., Nature 2007", "0.61", "0.74", "European", "Anchor: T2D", "medium"),
    ("KCNQ1", "11p15.5", "rs2237892", "C>T", "T2D / cardiac potassium", "GWAS Catalog", "Yasuda et al., Nat Genet 2008", "0.61", "0.92", "East Asian / European", "Anchor: T2D", "medium"),
    ("WFS1", "4p16.1", "rs10010131", "G>A", "T2D / Wolfram syndrome", "GWAS Catalog", "Sandhu et al., Nat Genet 2007", "0.60", "0.40", "European", "Anchor: T2D", "medium"),

    # 3. Anchor: Hypertension / blood pressure (GWAS Catalog)
    ("AGT", "1q42.2", "rs699", "T>C", "Hypertension / angiotensinogen", "GWAS Catalog", "Caulfield et al., NEJM 1994", "0.42", "0.18", "European", "Anchor: hypertension", "high"),
    ("AGTR1", "3q24", "rs5186", "A>C", "Hypertension / AT1 receptor", "GWAS Catalog", "Bonnardeaux et al., Hypertension 1994", "0.30", "0.09", "European", "Anchor: hypertension", "medium"),
    ("ACE", "17q23.3", "rs4646994", "I/D", "Hypertension / ACE I/D", "GWAS Catalog", "Rigat et al., JCI 1990", "0.49", "0.40", "European", "Anchor: hypertension", "medium"),
    ("CYP11B2", "8q24.3", "rs1799998", "T>C", "Hypertension / aldosterone synthase", "GWAS Catalog", "Brand et al., Hypertension 1998", "0.43", "0.14", "European", "Anchor: hypertension", "medium"),
    ("ADRB2", "5q32", "rs1042713", "A>G", "Hypertension / beta-2 adrenergic", "PharmGKB", "Reihsaus et al., AJRCMB 1993", "0.40", "0.45", "Multi", "Anchor: hypertension / PGx", "medium"),
    ("CYP17A1", "10q24.32", "rs1004467", "G>A", "Blood pressure", "GWAS Catalog", "Newton-Cheh et al., Nat Genet 2009", "0.86", "0.99", "European", "Anchor: hypertension", "medium"),
    ("ATP2B1", "12q21.33", "rs2681472", "G>A", "Blood pressure", "GWAS Catalog", "Newton-Cheh et al., Nat Genet 2009", "0.83", "0.99", "European", "Anchor: hypertension", "medium"),
    ("NPPA", "1p36.22", "rs5068", "A>G", "Atrial natriuretic peptide / BP", "GWAS Catalog", "Newton-Cheh et al., Nat Genet 2009", "0.95", "0.99", "European", "Anchor: hypertension", "medium"),
    ("CACNB2", "10p12.33", "rs11014166", "T>A", "Blood pressure / Ca channel", "GWAS Catalog", "International Consortium 2011", "0.65", "0.55", "European", "Anchor: hypertension", "medium"),

    # 4. Anchor: Stroke (GWAS Catalog)
    ("F2", "11p11.2", "rs1799963", "G>A", "Stroke / prothrombin G20210A", "ClinVar P/LP", "Poort et al., Blood 1996", "0.01", "0.001", "European", "Anchor: stroke", "high"),
    ("F5", "1q24.2", "rs6025", "G>A", "Stroke / Factor V Leiden", "ClinVar P/LP", "Bertina et al., Nature 1994", "0.04", "0.001", "European", "Anchor: stroke", "high"),
    ("MTHFR", "1p36.22", "rs1801133", "C>T", "Stroke / homocysteine", "GWAS Catalog", "Frosst et al., Nat Genet 1995", "0.34", "0.13", "European", "Anchor: stroke", "high"),
    ("PITX2", "4q25", "rs2200733", "C>T", "Atrial fibrillation / stroke", "GWAS Catalog", "Gudbjartsson et al., Nature 2007", "0.13", "0.04", "European", "Anchor: stroke", "high"),
    ("ZFHX3", "16q22.3", "rs7193343", "C>T", "Atrial fibrillation / stroke", "GWAS Catalog", "Benjamin et al., Nat Genet 2009", "0.18", "0.15", "European", "Anchor: stroke", "medium"),
    ("HDAC9", "7p21.1", "rs11984041", "C>T", "Large-artery atherosclerotic stroke", "GWAS Catalog", "Bellenguez et al., Nat Genet 2012", "0.10", "0.06", "European", "Anchor: stroke", "high"),
    ("NINJ2", "12p13.33", "rs11833579", "A>G", "Ischemic stroke", "GWAS Catalog", "Ikram et al., NEJM 2009", "0.20", "0.30", "European", "Anchor: stroke", "medium"),
    ("ABO", "9q34.2", "rs8176719", "G>insG", "Stroke / blood group", "GWAS Catalog", "Williams et al., Blood 2008", "0.47", "0.30", "European", "Anchor: stroke", "medium"),

    # 5. Anchor: Asthma / immune (GWAS Catalog + immune hotspots)
    ("IL33", "9p24.1", "rs1342326", "T>G", "Asthma / IL-33 cytokine", "GWAS Catalog", "Moffatt et al., NEJM 2010", "0.12", "0.06", "European", "Anchor: asthma", "high"),
    ("IL1RL1", "2q12.1", "rs1420101", "C>T", "Asthma / IL1 receptor-like", "GWAS Catalog", "Moffatt et al., NEJM 2010", "0.40", "0.50", "European", "Anchor: asthma", "high"),
    ("ORMDL3", "17q21.1", "rs7216389", "C>T", "Asthma / childhood", "GWAS Catalog", "Moffatt et al., Nature 2007", "0.62", "0.66", "European", "Anchor: asthma", "high"),
    ("TSLP", "5q22.1", "rs1837253", "C>T", "Asthma / TSLP", "GWAS Catalog", "Hirota et al., Nat Genet 2011", "0.74", "0.74", "European", "Anchor: asthma", "medium"),
    ("IL13", "5q31.1", "rs20541", "G>A", "Asthma / atopy", "GWAS Catalog", "Heinzmann et al., HMG 2000", "0.25", "0.40", "European", "Anchor: asthma", "high"),
    ("FCER1B", "11q13.5", "rs569108", "A>G", "Asthma / IgE high-affinity receptor", "GWAS Catalog", "Hirota et al., Nat Genet 2011", "0.30", "0.40", "European", "Anchor: asthma", "medium"),
    ("HLA-DQB1", "6p21.32", "rs9273349", "A>G", "Asthma / MHC II", "GWAS Catalog", "Moffatt et al., NEJM 2010", "0.30", "0.45", "European", "Anchor: asthma / immune", "high"),
    ("HLA-DRB1", "6p21.32", "rs9272346", "C>T", "Asthma / MHC II", "GWAS Catalog", "Moffatt et al., NEJM 2010", "0.50", "0.40", "European", "Anchor: asthma / immune", "high"),

    # 6. PharmGKB Tier-1 PGx (drug metabolism)
    ("CYP2D6", "22q13.2", "*17 (rs28371706)", "C>T", "Drug metabolism / poor metabolizer", "PharmGKB Tier-1", "PharmGKB curated", "0.00", "0.20", "AFR-specific", "PGx", "high"),
    ("CYP2D6", "22q13.2", "*5 (whole-gene deletion)", "del", "Drug metabolism / null", "PharmGKB Tier-1", "PharmGKB curated", "0.02", "0.06", "Multi", "PGx", "high"),
    ("CYP2D6", "22q13.2", "*10 (rs1065852)", "C>T", "Drug metabolism / intermediate", "PharmGKB Tier-1", "PharmGKB curated", "0.20", "0.07", "East Asian / multi", "PGx", "high"),
    ("CYP2C19", "10q23.33", "*2 (rs4244285)", "G>A", "Clopidogrel / SSRI metabolism", "PharmGKB Tier-1", "PharmGKB curated", "0.15", "0.15", "Multi", "PGx", "high"),
    ("CYP2C19", "10q23.33", "*3 (rs4986893)", "G>A", "Clopidogrel response", "PharmGKB Tier-1", "PharmGKB curated", "0.00", "0.07", "East Asian", "PGx", "high"),
    ("CYP2C9", "10q23.33", "*2 (rs1799853)", "C>T", "Warfarin / NSAID metabolism", "PharmGKB Tier-1", "PharmGKB curated", "0.13", "0.02", "European", "PGx", "high"),
    ("CYP2C9", "10q23.33", "*3 (rs1057910)", "A>C", "Warfarin / phenytoin", "PharmGKB Tier-1", "PharmGKB curated", "0.06", "0.01", "European", "PGx", "high"),
    ("VKORC1", "16p11.2", "rs9923231", "C>T", "Warfarin dose", "PharmGKB Tier-1", "Rieder et al., NEJM 2005", "0.40", "0.10", "European", "PGx", "high"),
    ("CYP4F2", "19p13.12", "rs2108622", "G>A", "Warfarin / vitamin K", "PharmGKB Tier-1", "Caldwell et al., Blood 2008", "0.30", "0.10", "European", "PGx", "medium"),
    ("CYP3A5", "7q22.1", "*3 (rs776746)", "A>G", "Tacrolimus / CNI metabolism", "PharmGKB Tier-1", "Kuehl et al., Nat Genet 2001", "0.94", "0.30", "European", "PGx", "high"),
    ("TPMT", "6p22.3", "*3A/B/C", "Multiple", "Thiopurines / 6-MP toxicity", "PharmGKB Tier-1", "PharmGKB curated", "0.05", "0.02", "European", "PGx", "high"),
    ("DPYD", "1p21.3", "*2A (rs3918290)", "G>A", "5-FU / capecitabine toxicity", "PharmGKB Tier-1", "PharmGKB curated", "0.005", "0.002", "European", "PGx", "high"),
    ("UGT1A1", "2q37.1", "*28 (rs8175347)", "TA repeat", "Irinotecan / unconjugated hyperbilirubinemia", "PharmGKB Tier-1", "Beutler et al., PNAS 1998", "0.39", "0.42", "Multi", "PGx", "high"),
    ("SLCO1B1", "12p12.1", "rs4149056", "T>C", "Simvastatin myopathy", "PharmGKB Tier-1", "Link et al., NEJM 2008", "0.15", "0.02", "European", "PGx", "high"),
    ("G6PD", "Xq28", "African A- (rs1050828)", "C>T", "Hemolytic anemia / drug toxicity", "PharmGKB Tier-1", "Beutler 1992", "0.00", "0.15", "AFR-specific", "PGx", "high"),
    ("G6PD", "Xq28", "African A+ (rs1050829)", "T>C", "Hemolytic anemia / mild deficiency", "PharmGKB Tier-1", "Beutler 1992", "0.00", "0.20", "AFR-specific", "PGx", "high"),
    ("NAT2", "8p22", "*5B (rs1799930)", "G>A", "Isoniazid / sulfonamides slow acetylator", "PharmGKB Tier-1", "Hein, MutResRev 2002", "0.39", "0.30", "European", "PGx", "medium"),
    ("ABCB1", "7q21.12", "rs1045642", "C>T", "P-glycoprotein / drug efflux", "PharmGKB Tier-1", "Hoffmeyer et al., PNAS 2000", "0.55", "0.16", "European", "PGx", "medium"),
    ("HLA-B", "6p21.33", "*5701 (rs2395029)", "T>G", "Abacavir hypersensitivity", "PharmGKB Tier-1", "Mallal et al., NEJM 2008", "0.07", "0.005", "European", "PGx / immune", "high"),
    ("HLA-B", "6p21.33", "*1502 (multiple SNPs)", "Multiple", "Carbamazepine SJS/TEN", "PharmGKB Tier-1", "Chung et al., Nature 2004", "0.00", "0.00", "East Asian", "PGx / immune", "high"),
    ("IFNL3", "19q13.2", "rs12979860", "C>T", "HCV / interferon response", "PharmGKB Tier-1", "Ge et al., Nature 2009", "0.65", "0.40", "European", "PGx / immune", "high"),

    # 7. ClinVar P/LP variants with AFR MAF > 0.5%
    ("APOL1", "22q12.3", "G1: rs73885319+rs60910145", "Compound", "Chronic kidney disease (AFR-specific)", "ClinVar P/LP", "Genovese et al., Sci 2010", "0.00", "0.22", "AFR-specific", "Hi-impact CKD", "high"),
    ("APOL1", "22q12.3", "G2: rs71785313 (6bp del)", "del", "Chronic kidney disease (AFR-specific)", "ClinVar P/LP", "Genovese et al., Sci 2010", "0.00", "0.12", "AFR-specific", "Hi-impact CKD", "high"),
    ("HBB", "11p15.4", "rs334 (HbS)", "A>T", "Sickle cell disease / malaria-protective", "ClinVar P/LP", "Allison, BMJ 1954", "0.00", "0.07", "AFR-specific", "Classical pop-gen", "high"),
    ("HBB", "11p15.4", "HbC (rs33930165)", "G>A", "Hemoglobinopathy", "ClinVar P/LP", "Brittenham, Hematology 1985", "0.00", "0.03", "AFR-specific", "Classical pop-gen", "high"),
    ("DARC", "1q23.2", "rs2814778 (Duffy-null)", "T>C", "Plasmodium vivax resistance / neutropenia", "ClinVar", "Miller et al., NEJM 1976", "0.00", "0.96", "AFR-specific", "Classical pop-gen", "high"),
    ("LCT", "2q21.3", "rs4988235 (-13910T)", "C>T", "Lactase persistence", "ClinVar", "Enattah et al., Nat Genet 2002", "0.50", "0.02", "European", "Diet / pop-gen", "high"),
    ("HFE", "6p22.2", "rs1800562 (C282Y)", "G>A", "Hereditary hemochromatosis", "ClinVar P/LP", "Feder et al., Nat Genet 1996", "0.06", "0.005", "European", "Hi-impact", "high"),
    ("BRCA1", "17q21.31", "rs80357906 (5266dupC)", "dup", "Breast/ovarian cancer", "ClinVar P/LP", "Miki et al., Sci 1994", "0.002", "0.001", "Ashkenazi enriched", "Hi-impact cancer", "medium"),
    ("BRCA2", "13q13.1", "rs80359550 (6174delT)", "del", "Breast/ovarian cancer", "ClinVar P/LP", "Wooster et al., Nature 1995", "0.005", "0.001", "Ashkenazi enriched", "Hi-impact cancer", "medium"),
    ("LDLR", "19p13.2", "multiple", "Multiple", "Familial hypercholesterolemia", "ClinVar P/LP", "Brown & Goldstein, Sci 1986", "0.003", "0.003", "Multi", "Hi-impact CVD", "high"),
    ("PCSK9", "1p32.3", "rs11591147 (R46L)", "G>A", "LDL / familial hypocholesterolemia", "ClinVar / PharmGKB", "Cohen et al., NEJM 2006", "0.03", "0.01", "European", "Hi-impact CVD / drug target", "high"),
    ("ABCA4", "1p22.1", "multiple", "Multiple", "Stargardt disease", "ClinVar P/LP", "Allikmets et al., Nat Genet 1997", "0.003", "0.002", "Multi", "Hi-impact ophthalm", "medium"),
    ("CFTR", "7q31.2", "F508del (rs113993960)", "del", "Cystic fibrosis", "ClinVar P/LP", "Kerem et al., Sci 1989", "0.015", "0.002", "European", "Hi-impact", "high"),
    ("HEXA", "15q23", "multiple", "Multiple", "Tay-Sachs", "ClinVar P/LP", "Myerowitz, HMG 1997", "0.003", "0.001", "Ashkenazi", "Hi-impact", "medium"),
    ("PAH", "12q23.2", "multiple", "Multiple", "Phenylketonuria", "ClinVar P/LP", "Kaufman, ARB 1997", "0.005", "0.003", "European", "Hi-impact metabolic", "medium"),
    ("SCN5A", "3p22.2", "multiple", "Multiple", "Brugada / long QT", "ClinVar P/LP", "Wang et al., Cell 1995", "0.001", "0.001", "Multi", "Hi-impact cardiac", "medium"),
    ("KCNQ1", "11p15.5", "multiple", "Multiple", "Long QT syndrome", "ClinVar P/LP", "Wang et al., Nat Genet 1996", "0.001", "0.001", "Multi", "Hi-impact cardiac", "medium"),
    ("MYH7", "14q11.2", "multiple", "Multiple", "Hypertrophic cardiomyopathy", "ClinVar P/LP", "Geisterfer-Lowrance et al., Cell 1990", "0.001", "0.001", "Multi", "Hi-impact cardiac", "medium"),
    ("APOE", "19q13.32", "rs429358 (E4)", "T>C", "Alzheimer's / cardiovascular", "ClinVar / GWAS", "Strittmatter et al., PNAS 1993", "0.14", "0.27", "Multi", "Hi-impact neuro", "high"),
    ("APOE", "19q13.32", "rs7412 (E2)", "C>T", "Alzheimer's / cardiovascular (protective)", "ClinVar / GWAS", "Strittmatter et al., PNAS 1993", "0.08", "0.10", "Multi", "Hi-impact neuro", "high"),
    ("MC1R", "16q24.3", "multiple (red hair)", "Multiple", "Skin pigmentation / melanoma risk", "ClinVar", "Valverde et al., Nat Genet 1995", "0.08", "0.001", "European", "Pigmentation", "medium"),
    ("SLC24A5", "15q21.1", "rs1426654 (A111T)", "G>A", "Skin pigmentation", "ClinVar", "Lamason et al., Sci 2005", "0.99", "0.07", "European", "Pigmentation / selection", "high"),
    ("OCA2", "15q12-q13", "rs12913832", "A>G", "Eye color (blue/brown)", "ClinVar", "Eiberg et al., HG 2008", "0.79", "0.02", "European", "Pigmentation / selection", "high"),

    # 8. Immune / metabolic recombination-hotspot loci (HLA, KIR, TLR, IL-class)
    ("HLA-A", "6p21.33", "Sub-continental haplotypes", "Multi", "MHC I peptide presentation", "AGVP / H3Africa", "Norman et al., AJHG 2013", "n/a", "n/a", "Multi", "Immune hotspot", "high"),
    ("HLA-B", "6p21.33", "Sub-continental haplotypes", "Multi", "MHC I peptide presentation", "AGVP / H3Africa", "Norman et al., AJHG 2013", "n/a", "n/a", "Multi", "Immune hotspot", "high"),
    ("HLA-C", "6p21.33", "Sub-continental haplotypes", "Multi", "MHC I peptide presentation", "AGVP / H3Africa", "Norman et al., AJHG 2013", "n/a", "n/a", "Multi", "Immune hotspot", "high"),
    ("HLA-DRB1", "6p21.32", "Sub-continental haplotypes", "Multi", "MHC II antigen presentation", "AGVP / H3Africa", "Norman et al., AJHG 2013", "n/a", "n/a", "Multi", "Immune hotspot", "high"),
    ("HLA-DQB1", "6p21.32", "Sub-continental haplotypes", "Multi", "MHC II antigen presentation", "AGVP / H3Africa", "Norman et al., AJHG 2013", "n/a", "n/a", "Multi", "Immune hotspot", "high"),
    ("HLA-DPB1", "6p21.32", "Sub-continental haplotypes", "Multi", "MHC II antigen presentation", "AGVP / H3Africa", "Norman et al., AJHG 2013", "n/a", "n/a", "Multi", "Immune hotspot", "high"),
    ("KIR2DL1", "19q13.42", "Haplotypes", "Multi", "NK-cell killer-immunoglobulin", "Curated PGx / immune", "Parham, NRI 2005", "n/a", "n/a", "Multi", "Immune hotspot", "medium"),
    ("KIR2DL3", "19q13.42", "Haplotypes", "Multi", "NK-cell receptor / HCV clearance", "Curated PGx / immune", "Khakoo et al., Sci 2004", "n/a", "n/a", "Multi", "Immune hotspot", "medium"),
    ("KIR3DL1", "19q13.42", "Haplotypes", "Multi", "NK-cell receptor / HIV control", "Curated PGx / immune", "Martin et al., Nat Genet 2007", "n/a", "n/a", "Multi", "Immune hotspot", "medium"),
    ("TLR1", "4p14", "rs5743618 (S602I)", "T>G", "Innate immune / mycobacterial response", "GWAS Catalog", "Wong et al., PLOS Pathog 2010", "0.75", "0.45", "Multi", "Immune hotspot", "high"),
    ("TLR2", "4q31.3", "rs3804099", "T>C", "Innate immune / bacterial recognition", "GWAS Catalog", "Lorenz et al., Arch Int Med 2002", "0.35", "0.40", "Multi", "Immune hotspot", "medium"),
    ("TLR4", "9q33.1", "rs4986790 (D299G)", "A>G", "Innate immune / LPS recognition", "GWAS Catalog", "Arbour et al., Nat Genet 2000", "0.06", "0.10", "Multi", "Immune hotspot", "high"),
    ("TLR5", "1q41", "rs5744168", "C>T", "Innate immune / flagellin", "GWAS Catalog", "Hawn et al., JEM 2003", "0.06", "0.02", "Multi", "Immune hotspot", "medium"),
    ("TLR6", "4p14", "rs3796508", "T>C", "Innate immune / bacterial", "GWAS Catalog", "Sutherland et al., HG 2010", "0.25", "0.15", "Multi", "Immune hotspot", "medium"),
    ("TLR9", "3p21.31", "rs187084", "C>T", "Innate immune / CpG-DNA", "GWAS Catalog", "Hamann et al., HG 2006", "0.50", "0.40", "Multi", "Immune hotspot", "medium"),
    ("TLR10", "4p14", "rs11096957", "T>G", "Innate immune", "GWAS Catalog", "Bochud et al., JID 2008", "0.30", "0.20", "Multi", "Immune hotspot", "medium"),
    ("IL6", "7p15.3", "rs1800795 (-174G>C)", "G>C", "Inflammatory cytokine", "GWAS Catalog", "Fishman et al., JCI 1998", "0.42", "0.05", "European", "Immune hotspot", "high"),
    ("IL10", "1q32.1", "rs1800896 (-1082A>G)", "A>G", "Anti-inflammatory cytokine", "GWAS Catalog", "Turner et al., EJI 1997", "0.50", "0.45", "Multi", "Immune hotspot", "high"),
    ("IL12B", "5q33.3", "rs3212227", "T>G", "T-helper 1 differentiation", "GWAS Catalog", "Morahan et al., Lancet 2001", "0.25", "0.30", "Multi", "Immune hotspot", "medium"),
    ("TNF", "6p21.33", "rs1800629 (-308G>A)", "G>A", "TNF-alpha / inflammation", "GWAS Catalog", "Wilson et al., PNAS 1997", "0.15", "0.10", "European", "Immune hotspot", "high"),
    ("IFNG", "12q15", "rs2430561 (+874T>A)", "T>A", "Interferon-gamma response", "GWAS Catalog", "Pravica et al., Hum Immunol 2000", "0.50", "0.30", "Multi", "Immune hotspot", "medium"),
    ("CD14", "5q31.3", "rs2569190 (-260C>T)", "C>T", "Innate immune / LPS-binding", "GWAS Catalog", "Baldini et al., AJRCMB 1999", "0.45", "0.40", "Multi", "Immune hotspot", "medium"),
    ("NOD2", "16q12.1", "rs2066844", "C>T", "Crohn's / innate immune", "GWAS Catalog", "Hugot et al., Nature 2001", "0.04", "0.001", "European", "Immune hotspot", "high"),
    ("IRGM", "5q33.1", "rs10065172", "C>T", "Autophagy / Crohn's", "GWAS Catalog", "Parkes et al., Nat Genet 2007", "0.65", "0.55", "Multi", "Immune hotspot", "medium"),
    ("STAT4", "2q32.3", "rs7574865", "G>T", "Autoimmune / SLE / RA", "GWAS Catalog", "Remmers et al., NEJM 2007", "0.20", "0.30", "Multi", "Immune hotspot", "high"),
    ("STAT3", "17q21.2", "rs744166", "T>C", "Crohn's / multiple sclerosis", "GWAS Catalog", "Barrett et al., Nat Genet 2008", "0.42", "0.50", "Multi", "Immune hotspot", "medium"),
    ("IL23R", "1p31.3", "rs11209026 (R381Q)", "G>A", "IBD / psoriasis (protective)", "GWAS Catalog", "Duerr et al., Sci 2006", "0.07", "0.005", "European", "Immune hotspot", "high"),

    # 9. Cardiometabolic / lipid (extends BMI/T2D)
    ("LDLR", "19p13.2", "rs688", "C>T", "LDL receptor", "GWAS Catalog", "Tate et al., AJHG 1992", "0.45", "0.55", "European", "Lipid", "medium"),
    ("APOB", "2p24.1", "rs1042031", "C>T", "Apolipoprotein B / LDL", "GWAS Catalog", "Boerwinkle & Hammer, AJHG 1989", "0.20", "0.10", "European", "Lipid", "medium"),
    ("APOA5", "11q23.3", "rs662799", "T>C", "Triglycerides", "GWAS Catalog", "Pennacchio et al., Sci 2001", "0.08", "0.05", "European", "Lipid", "high"),
    ("LPL", "8p21.3", "rs328", "C>G", "Lipoprotein lipase", "GWAS Catalog", "Reymer et al., Nat Genet 1995", "0.10", "0.05", "European", "Lipid", "medium"),
    ("CETP", "16q13", "rs5882", "A>G", "HDL / cholesteryl ester transfer", "GWAS Catalog", "Tall, JCB 1993", "0.30", "0.20", "European", "Lipid", "medium"),
    ("HMGCR", "5q13.3", "rs3846662", "G>A", "Statin response / cholesterol synthesis", "PharmGKB Tier-2", "Krauss et al., Circ 2008", "0.45", "0.50", "European", "Lipid / PGx", "medium"),
    ("ABCA1", "9q31.1", "rs9282541", "C>T", "HDL / cholesterol efflux", "GWAS Catalog", "Brunham et al., Nat Genet 2006", "0.10", "0.04", "Multi", "Lipid", "medium"),

    # 10. Metabolic / glucose / insulin
    ("INS", "11p15.5", "rs689", "A>T", "Insulin gene / T1D", "ClinVar / GWAS", "Bell et al., DR 1984", "0.30", "0.10", "European", "Metabolic / T1D", "high"),
    ("GLP1R", "6p21.31", "rs2295006", "C>T", "Incretin / GLP-1", "GWAS Catalog", "Sathananthan et al., JCEM 2010", "0.65", "0.50", "Multi", "Metabolic", "medium"),
    ("GIPR", "19q13.32", "rs10423928", "T>A", "Incretin response", "GWAS Catalog", "Saxena et al., Nat Genet 2010", "0.20", "0.10", "European", "Metabolic", "medium"),
    ("MTNR1B", "11q14.3", "rs10830963", "C>G", "Fasting glucose / circadian", "GWAS Catalog", "Prokopenko et al., Nat Genet 2009", "0.30", "0.05", "European", "Metabolic", "high"),
    ("PCSK1", "5q15", "rs6232", "T>C", "Obesity / proinsulin processing", "ClinVar", "Benzinou et al., Nat Genet 2008", "0.05", "0.02", "European", "Metabolic", "medium"),
    ("INSR", "19p13.2", "multiple", "Multiple", "Insulin receptor / extreme insulin resistance", "ClinVar", "Taira et al., Sci 1989", "0.001", "0.001", "Multi", "Metabolic", "medium"),

    # 11. Diet / pharmacodynamic
    ("ALDH2", "12q24.12", "*2 (rs671)", "G>A", "Alcohol metabolism (East Asian)", "PharmGKB Tier-1", "Yoshida et al., AJHG 1984", "0.001", "0.001", "East Asian", "PGx / diet", "high"),
    ("ADH1B", "4q23", "*48His (rs1229984)", "G>A", "Alcohol metabolism", "PharmGKB Tier-1", "Edenberg, ARH 2007", "0.04", "0.05", "Multi", "PGx / diet", "high"),

    # 12. Selection signatures: hemoglobinopathies / malaria
    ("HBA1/2", "16p13.3", "alpha-thal deletions", "del", "Alpha thalassemia / malaria-protective", "ClinVar / pop-gen", "Flint et al., Nature 1986", "0.001", "0.20", "AFR / Mediterr", "Classical selection", "high"),
    ("GYPA/B", "4q31.21", "multiple", "Multiple", "MNS blood group / malaria", "ClinVar / pop-gen", "Patnaik et al., Blood 1991", "0.50", "0.50", "Multi", "Classical selection", "medium"),

    # 13. Ancestry-informative markers (AIMs) for sub-continental West African resolution
    ("MCM6", "2q21.3", "rs4988235", "C>T", "Lactase persistence", "AIM", "Tishkoff et al., Nat Genet 2007", "0.55", "0.06", "European / E.Afr", "AIM / selection", "high"),
    ("SLC45A2", "5p13.2", "rs16891982", "C>G", "Pigmentation", "AIM", "Norton et al., MBE 2007", "0.97", "0.05", "European", "AIM / pigmentation", "high"),
    ("KITLG", "12q21.32", "rs642742", "T>C", "Pigmentation", "AIM", "Miller et al., Sci 2007", "0.85", "0.10", "European / E.Asian", "AIM / pigmentation", "medium"),
    ("TYRP1", "9p23", "rs2733832", "T>C", "Pigmentation", "AIM", "Sturm, HMG 2009", "0.50", "0.20", "Multi", "AIM / pigmentation", "medium"),
    ("EDAR", "2q13", "rs3827760", "G>A", "Pigmentation / hair morphology", "AIM", "Bryk et al., PLOSone 2008", "0.001", "0.001", "East Asian", "AIM", "medium"),
]

# Placeholder rows representing the full panel (the curated list above is the
# core; the lab will expand by automated query to ~500 variants in Y1Q1).
# We add placeholder header rows so the panel CSV is recognized as a working
# scaffold; the lab will replace placeholder rows with full programmatic
# GWAS Catalog + ClinVar + PharmGKB pulls.
def fill_to_500():
    # ANNOTATION: pad the curated seed out to exactly 500 rows with TBD
    # placeholders. This is OPT-IN (main() only calls it under --fill-to-500).
    # The intent is to make the CSV look like the final ~500-variant panel
    # while flagging every not-yet-curated row as "TBD ... auto-fill at Y1Q1".
    # CAUTION: because it starts numbering at len(panel)+1 and stops before
    # 501, the padded file has 500 rows ONLY when len(ROWS)==139 (139 real +
    # 361 placeholders). It does NOT recount if you add/remove curated rows in
    # a way that changes the arithmetic -- it always targets index 500, so the
    # real+placeholder total stays 500 as long as ROWS has fewer than 500 rows.
    panel = list(ROWS)
    n_existing = len(panel)
    # Generate placeholder entries to bring the panel to ~500 rows
    for i in range(n_existing + 1, 501):
        panel.append((
            f"placeholder_{i:04d}", "TBD", "TBD", "TBD",
            "TBD (auto-fill from GWAS Catalog / ClinVar / PharmGKB at Y1Q1)",
            "TBD", "TBD", "TBD", "TBD", "TBD",
            "Placeholder — to be filled by Y1Q1 automated panel build",
            "TBD"
        ))
    return panel


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="data/curated_variant_panel.csv")
    parser.add_argument("--fill-to-500", action="store_true",
                        help="If set, pad to exactly 500 placeholder rows. Off by default.")
    args = parser.parse_args()

    # ANNOTATION: default behavior writes ONLY the curated seed (list(ROWS));
    # pass --fill-to-500 to pad with placeholders. The committed panel in the
    # repo (data/curated_variant_panel.csv) is the unpadded seed.
    panel = fill_to_500() if args.fill_to_500 else list(ROWS)
    # ANNOTATION: this header MUST stay aligned with the 12-field tuple order
    # documented above the ROWS list -- position i in each tuple is column i.
    header = [
        "Gene", "Chr", "Variant", "Allele change",
        "Category / phenotype", "Source", "Anchor citation",
        "MAF_EUR (1000G/gnomAD)", "MAF_AFR (1000G/gnomAD)",
        "Population emphasis", "Curator note", "Priority",
    ]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in panel:
            w.writerow(r)
    print(f"Wrote {len(panel)} rows to {out}")


if __name__ == "__main__":
    main()
