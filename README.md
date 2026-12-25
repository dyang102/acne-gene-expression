# Acne scarring and gene expression

**Does the difference in gene expression between newer and older acne bumps vary with a person's tendency to develop indented acne scars?** This Python project reanalyzes public RNA measurements from [NCBI GEO study GSE108110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108110).

## What the analysis found

The comparison was inconclusive. On average, the difference between 21-day and early papules in the FABP5 minus CRABP2 signal was **0.051 log₂ signal units lower** in the scar-prone group. The 95% confidence interval for the group difference ran from **−0.378 to +0.275**, with a two-sided Welch p-value of **0.743**. The interval includes both lower and higher values for the scar-prone group. The first data row in [the results table](results/contrast_estimates.csv) contains these numbers.

![Participant profiles for the FABP5 minus CRABP2 signal in each scarring group](results/paired_expression_profiles.webp)

**Figure 1. FABP5 minus CRABP2 RNA signal relative to skin without a visible acne lesion.** Each thin line connects three biopsies from one participant. The thick line shows the group average. Each person's nonlesional biopsy is their zero reference. The early and day-21 samples came from two different papules on the same person. The lines connect paired samples and do not trace a single papule as it heals.

## What was compared

The original study collected 54 back-skin biopsies from 18 people with acne. Nine were classified as scar-prone and nine as non-scar-prone. Each person contributed a biopsy from skin without a visible lesion, one from a papule less than 48 hours old, and one from a different papule aged 21 days. A papule is a small, raised, inflamed bump.

1. For each biopsy, the script subtracts the CRABP2 log₂ RNA signal from the FABP5 log₂ RNA signal.
2. For each person, it subtracts the early papule's balance from the day-21 papule's balance. This gives one difference per person.
3. It compares the mean difference in the scar-prone group with the mean difference in the non-scar-prone group using Welch's two-sample method. The reported estimate is scar-prone minus non-scar-prone. The script also checks the result by reassigning the group labels in every possible way while keeping the group sizes fixed.

An exploratory analysis asks whether the early-to-day-21 difference in this balance is associated with the difference in a four-gene average for lipid production. The four genes are **FASN, AWAT1, ACACA, and SREBF1**. Durgin and colleagues also used AWAT2 in their study, but AWAT2 had no match in the deposited chip annotation by gene name or NCBI Gene ID. The script estimates the association using variation within the original scarring groups. Results are in [the run summary](results/run_summary.json).

## What the measurements can tell us

Each RNA measurement combines the cells in a whole-skin biopsy. A signal can differ because the sample contains a different mix of cells, because gene activity differs within cells, or both. Measuring receptor activity or sebum production would require separate measurements. Following the course of an individual papule would require repeated observations of that papule. This is a small secondary analysis of 18 participants.

## Run it yourself

Use Python 3.12. On a Mac, you can open Terminal, type `cd` followed by a space, drag the folder that contains `analyze_acne.py` into the Terminal window, and press Return. Then run these commands from that folder.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p data
curl -fL --retry 2 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108110/soft/GSE108110_family.soft.gz' -o data/GSE108110_family.soft.gz
python analyze_acne.py --soft data/GSE108110_family.soft.gz --out rerun
```

The virtual environment (`.venv`) keeps this project's Python packages in one folder. The download is the **SOFT formatted family file** listed on the GEO study page. It contains the already processed expression measurements and their sample and chip annotations. If `curl` fails, download that file from the study page and place the compressed file at `data/GSE108110_family.soft.gz`. If you already have the family file under another name, use its actual path after `--soft`.

The script writes new tables and PNG figures to `rerun/`. Compare the first data row of `rerun/contrast_estimates.csv` with the same row in the results table above. The saved images in this repository are WebP copies of the original plots.

## Files to open

| File | What it contains |
|---|---|
| [analyze_acne.py](analyze_acne.py) | The Python analysis, from reading the GEO file to writing the results. |
| [requirements.txt](requirements.txt) | The four Python packages and versions used in the original run. |
| [sample_manifest.csv](results/sample_manifest.csv) | The GEO sample ID, participant, scarring group, and skin or papule category for each biopsy. |
| [probe_map.csv](results/probe_map.csv) | The chip signals considered for each gene and the selection decisions. |
| [participant_contrasts.csv](results/participant_contrasts.csv) | The differences calculated within each participant. |
| [group_contrasts.csv](results/group_contrasts.csv) | The mean differences within each scarring group. |
| [contrast_estimates.csv](results/contrast_estimates.csv) | The differences between the two groups, with confidence intervals. |
| [run_summary.json](results/run_summary.json) | Sample counts, the main result, the exploratory association, and software versions. |

The [results folder](results/) also contains array quality checks, individual probe results, and checks that repeat calculations after leaving out one person or one lipid-production gene at a time.

## Sources and credit

- Carlavan I, et al. (2018). Original acne scarring study and source of the expression data. [Paper](https://doi.org/10.1111/bjd.16680) · [GEO dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108110)
- Durgin JS, et al. (2026). Spatial RNA study that motivated the gene selection. [Paper](https://doi.org/10.1172/jci.insight.198021)

The Python analysis and repository documentation were prepared with assistance from ChatGPT.
