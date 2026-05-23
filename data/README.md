# data/

CSV outputs from `scripts/` and curated reference panels.

## `curated_variant_panel.csv`

The curator-anchored seed panel for the T₀/T₁ temporal allele-frequency
analysis (Aim 3.1 of the HLP MIRA application). 138 variants spanning:

1. GWAS Catalog hits for the five anchor polygenic phenotypes (BMI, type 2
   diabetes, hypertension, stroke, asthma)
2. PharmGKB Tier-1 pharmacogenomic variants (CYP2D6, CYP2C19, CYP2C9, VKORC1,
   TPMT, DPYD, UGT1A1, SLCO1B1, G6PD, HLA-B *5701 / *1502, IFNL3, etc.)
3. ClinVar pathogenic / likely-pathogenic variants with AFR MAF > 0.5%
   (APOL1 G1/G2, HBB HbS/HbC, DARC Duffy-null, HFE C282Y, CFTR F508del,
   LDLR, APOE E2/E4, etc.)
4. Immune / metabolic hotspots (HLA-A/B/C/DRB1/DQB1/DPB1, KIR2DL1/3/3DL1,
   TLR1-10, IL6, IL10, IL12B, TNF, IFNG, NOD2, IRGM, STAT3/4, IL23R)
5. Ancestry-informative markers (AIMs) for sub-continental West African
   resolution (MCM6, SLC45A2, KITLG, TYRP1, EDAR, SLC24A5, OCA2)

### Schema

| Column | Description |
| --- | --- |
| `Gene` | HGNC symbol (or compound locus, e.g. `HHEX/IDE`) |
| `Chr` | Cytoband |
| `Variant` | rsID or named allele (e.g. `*17 (rs28371706)`, `F508del`) |
| `Allele change` | Reference > alternate, or descriptor (`del`, `Multiple`) |
| `Category / phenotype` | Trait or mechanism |
| `Source` | GWAS Catalog / ClinVar / PharmGKB Tier-1 / AIM |
| `Anchor citation` | Primary literature anchor |
| `MAF_EUR (1000G/gnomAD)` | European MAF |
| `MAF_AFR (1000G/gnomAD)` | African MAF |
| `Population emphasis` | Where the variant is most informative |
| `Curator note` | Free text |
| `Priority` | high / medium |

### Provenance

Mirror of the public reference sheet:
<https://docs.google.com/spreadsheets/d/1PgNbjHhkIVGyn_wHwb6RbfHVDVlju609ctNNcnU-2R4>.
The companion script `scripts/06_build_variant_panel.py` regenerates an
equivalent CSV from the in-code `ROWS` list (use `--fill-to-500` to pad
with placeholders for the planned Y1Q1 automated panel build).

The lab will refresh the panel by re-running inclusion queries against the
current GWAS Catalog, ClinVar, and PharmGKB releases at the start of Y1Q1.
