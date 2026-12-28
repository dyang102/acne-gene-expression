# Acne scarring and gene expression

Inflamed acne bumps can heal with or without leaving indented scars. This project uses Python to reanalyze [GSE108110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108110), a public dataset of RNA measurements from back-skin biopsies. The main question is whether the difference in the **FABP5 minus CRABP2 RNA signal** between early and 21-day papules varies by a person's tendency to scar. Both genes encode proteins involved in retinoic acid signaling. Their selection was motivated by a separate study that mapped RNA signals in human acne skin. [Carlavan et al., 2018](https://doi.org/10.1111/bjd.16680) · [Durgin et al., 2026](https://doi.org/10.1172/jci.insight.198021)

## Main finding

The average day-21-minus-early difference was **+0.042** log₂ signal units in the scar-prone group and **+0.093** in the non-scar-prone group. The estimated group difference was **−0.051 log₂ signal units** (95% confidence interval **−0.378 to +0.275**, two-sided Welch p = **0.743**). The estimate was small relative to its uncertainty. The interval allows for a larger difference in either group. [Group averages](results/group_contrasts.csv) · [Main result](results/contrast_estimates.csv)

![Two panels show each participant's FABP5 minus CRABP2 signal in nonlesional skin, an early papule, and a day-21 papule. Thick lines show group averages.](results/paired_expression_profiles.png)

**Figure 1. RNA signal balance relative to each participant's nonlesional skin.** Each thin line connects biopsies from one person. The thick line shows the group mean. Each person's skin without a visible acne lesion is set to zero as a reference. The two papules were distinct lesions, so the lines connect paired samples of different ages. The main comparison is the difference between the Early and Day 21 points. [Download the editable Excel charts](results/acne_figures.xlsx)

## Study design and analysis

Carlavan and colleagues collected **54 biopsies from 18 people** with acne, nine per scarring group. Each person contributed a biopsy of nonlesional back skin and biopsies of two papules, one less than 48 hours old and one 21 days old. A papule is a small, inflamed bump. The scarring labels describe the participants. To establish whether a particular papule eventually left a scar would require following that lesion. [Original study](https://pubmed.ncbi.nlm.nih.gov/29663317/) · [Sample manifest](results/sample_manifest.csv)

The script reads the normalized microarray signals deposited by the study team. It matches probe sets to target genes using the platform annotation. For each biopsy, it subtracts the CRABP2 log₂ signal from the FABP5 log₂ signal. It then subtracts the early papule's balance from the day-21 papule's balance within each person. This gives **one difference per person** and keeps biopsies from the same person together in the analysis. [Python script](analyze_acne.py) · [Probe selection](results/probe_map.csv)

Welch's two-sample method compares the mean of these differences between groups and allows for different variability in the two groups. A separate check reassigns the group labels among the 18 participant-level differences, keeping nine per group. It gave a similar two-sided p-value of **0.761**. [Participant differences](results/participant_contrasts.csv) · [Run summary](results/run_summary.json)

## Exploratory analysis of lipid-production genes

The lipid-production index averages the whole-skin log₂ signals for **FASN, AWAT1, ACACA, and SREBF1**. Durgin and colleagues used those genes alongside AWAT2 in their spatial analysis of sebaceous glands. AWAT2 had no matching gene name or NCBI Gene ID in the deposited platform annotation for this dataset. When more than one probe set was eligible for a gene, the script used the median so every gene received equal weight in the index. [Durgin et al., Figure 3E](https://doi.org/10.1172/jci.insight.198021) · [Probe selection](results/probe_map.csv)

The index was lower in older than in early papules on average in the scar-prone group (−0.512 log₂ units) and higher on average in the non-scar-prone group (+0.493). The exploratory group difference was **−1.006** (nominal 95% confidence interval **−1.895 to −0.116**). This interval is unadjusted for the multiple secondary comparisons, so the pattern warrants checking in an independent dataset. The index summarizes RNA signals related to lipid production. Directly measuring sebum production would require a separate assay. [Group averages](results/group_contrasts.csv) · [Contrast estimates](results/contrast_estimates.csv)

Within scarring groups, a more positive day-21-minus-early difference in the two-gene balance tended to go with a more negative difference in the lipid-production index. The exploratory slope was **−1.06** (95% confidence interval **−2.42 to +0.30**), leaving the direction of the association uncertain. [Exploratory results](results/run_summary.json)

## How to interpret the findings

The main estimate is based on nine people per group. When the analysis omitted one person at a time, the estimate ranged from **−0.112 to +0.056** log₂ units. Differences in lesion severity or in the piece of skin sampled could contribute to the variation between early and older papules. Whole-skin RNA can also differ because the biopsies contain a different mix of cells, because individual cells produce different amounts of RNA, or both. The bulk RNA measurements alone cannot distinguish those explanations. [Sensitivity results](results/leave_one_participant_out.csv) · [Spatial RNA study](https://doi.org/10.1172/jci.insight.198021)

A larger follow-up could map and photograph individual papules over time to record which ones eventually leave a scar. Sampling separate papules at comparable ages and measuring RNA within tissue sections could help identify which cells contribute the signals seen here and whether the lipid-production pattern reflects differences within sebaceous glands. [Example of prospective lesion tracking](https://pubmed.ncbi.nlm.nih.gov/28686774/)

## Array quality checks

![The left panel plots median RNA signal for each array in GEO file order. The right panel shows a principal component analysis of the arrays by scarring group and sample type.](results/array_quality.png)

**Figure 2. Checks on the deposited expression measurements.** The left panel shows the median signal of each array in the order the samples appear in the GEO file. The right panel summarizes variation across biopsies using principal component analysis on the 500 most variable non-control probe sets. The first two components explain 40.3% and 13.9% of the variation in those selected signals. These plots describe how samples vary overall. All 54 arrays were retained for the analysis. [Quality-check data](results/array_quality.csv)

## Reproduce the analysis

Use Python 3.12. On a Mac, open Terminal, type `cd` followed by a space, drag the folder containing `analyze_acne.py` into the Terminal window, and press Return. Run the commands below from that folder.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p data
curl -fL --retry 2 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108110/soft/GSE108110_family.soft.gz' -o data/GSE108110_family.soft.gz
python analyze_acne.py --soft data/GSE108110_family.soft.gz --out rerun
```

The input is the **SOFT formatted family file** on the [GEO study page](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108110). It includes the processed expression signals and their annotations. If the download command fails, download the file from GEO and save it compressed at `data/GSE108110_family.soft.gz`. The script writes a fresh set of tables and figures into `rerun/`. Compare the first row below the header in `rerun/contrast_estimates.csv` with the same row in the [saved results](results/contrast_estimates.csv).

| File | What it contains |
|---|---|
| [analyze_acne.py](analyze_acne.py) | Reads the dataset, calculates the comparisons, and produces the figures. |
| [requirements.txt](requirements.txt) | Python package versions used to run the analysis. |
| [results/](results/) | Analysis tables, probe selection decisions, figure previews, and sensitivity checks. |
| [acne_figures.xlsx](results/acne_figures.xlsx) | Native Excel charts and the cells that supply their data. |

The Python analysis and repository documentation were prepared with assistance from ChatGPT.
