"""Reproduce the targeted GSE108110 reanalysis from the GEO SOFT family file."""

from __future__ import annotations

import argparse
import gzip
import itertools
import json
import platform
import re
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import scipy
from scipy import stats

matplotlib.use("Agg")
import matplotlib.pyplot as plt


STAGES = ("Nonlesional", "Early", "Day 21")
GROUPS = ("Non-scar-prone", "Scar-prone")
SOURCE_STAGE = {
    "non-lesional skin": "Nonlesional",
    "papule less than 48 H old": "Early",
    "papule at 21 days": "Day 21",
}
TITLE_STAGE = {"L-NI": "Nonlesional", "L1": "Early", "L3": "Day 21"}
TARGET_IDS = {
    "FABP5": "2171",
    "CRABP2": "1382",
    "FASN": "2194",
    "AWAT1": "158833",
    "AWAT2": "158835",
    "ACACA": "31",
    "SREBF1": "6720",
}
LIPOGENESIS_GENES = ("FASN", "AWAT1", "ACACA", "SREBF1")
CONTRASTS = {
    "day21_minus_early": ("Day 21", "Early"),
    "early_minus_nonlesional": ("Early", "Nonlesional"),
    "day21_minus_nonlesional": ("Day 21", "Nonlesional"),
}


def read_soft(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Read platform annotation, sample metadata and normalized probe-set values."""
    samples = {}
    values = {}
    platform_id = None
    series_id = None
    current_sample = None
    probes = []
    with gzip.open(path, "rt", encoding="utf-8-sig") as source:
        for line in source:
            line = line.rstrip("\r\n")
            if line.startswith("^SERIES = "):
                series_id = line.removeprefix("^SERIES = ")
            elif line.startswith("^PLATFORM = "):
                platform_id = line.removeprefix("^PLATFORM = ")
            elif line.lower() == "!platform_table_begin":
                header = next(source).rstrip("\r\n").split("\t")
                columns = [header.index(k) for k in ("ID", "Gene Symbol", "ENTREZ_GENE_ID")]
                for row in source:
                    if row.strip().lower() == "!platform_table_end":
                        break
                    fields = row.rstrip("\r\n").split("\t")
                    probes.append(tuple(fields[k].strip() for k in columns))
            elif line.startswith("^SAMPLE = "):
                current_sample = line.removeprefix("^SAMPLE = ")
                if current_sample in samples:
                    raise ValueError(f"Duplicate sample accession {current_sample}.")
                samples[current_sample] = {}
            elif line.startswith("!Sample_") and current_sample is not None:
                key, _, value = line.partition(" = ")
                if key in {"!Sample_title", "!Sample_source_name_ch1", "!Sample_platform_id",
                           "!Sample_data_processing", "!Sample_data_row_count",
                           "!Sample_characteristics_ch1", "!Sample_series_id"}:
                    samples[current_sample][key.removeprefix("!Sample_")] = value
            elif line.lower() == "!sample_table_begin":
                header = next(source).rstrip("\r\n").split("\t")
                if header != ["ID_REF", "VALUE"] or current_sample in values:
                    raise ValueError(f"Unexpected table structure for {current_sample}.")
                sample_values = {}
                for row in source:
                    if row.strip().lower() == "!sample_table_end":
                        break
                    probe, value = row.rstrip("\r\n").split("\t")
                    if probe in sample_values:
                        raise ValueError(f"Duplicate probe set {probe} in {current_sample}.")
                    sample_values[probe] = float(value)
                values[current_sample] = pd.Series(sample_values, dtype=float)

    if series_id != "GSE108110" or platform_id != "GPL570" or len(samples) != 54:
        raise ValueError("Expected GSE108110, GPL570 and 54 biopsies.")
    annotation = pd.DataFrame(probes, columns=["probe_set", "gene_symbol", "entrez_id"])
    if len(annotation) != 54675 or annotation["probe_set"].duplicated().any():
        raise ValueError("Unexpected platform annotation size or repeated probe-set ID.")
    if set(samples) != set(values):
        raise ValueError("A sample is missing its expression table.")
    probe_ids = set(annotation["probe_set"])
    for accession, row in samples.items():
        if (
            row["series_id"] != series_id or row["platform_id"] != platform_id
            or "RMA normalization" not in row["data_processing"]
            or row["characteristics_ch1"] != "tissue: Whole skin"
            or int(row["data_row_count"]) != len(probe_ids)
            or set(values[accession].index) != probe_ids
        ):
            raise ValueError(f"Inconsistent metadata or probe coverage for {accession}.")
    matrix = pd.DataFrame(values).loc[annotation["probe_set"]]
    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("Nonfinite expression values in the deposited matrix.")
    return pd.DataFrame.from_dict(samples, orient="index"), annotation, matrix


def sample_manifest(metadata: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for accession, row in metadata.iterrows():
        match = re.fullmatch(r"(\d+_(NPS|PS)\d+)_(L-NI|L1|L3)", row["title"])
        if match is None:
            raise ValueError(f"Sample title cannot be parsed for {accession}.")
        person, group_code, stage_code = match.groups()
        group = {"NPS": GROUPS[0], "PS": GROUPS[1]}[group_code]
        stage = TITLE_STAGE[stage_code]
        source = row["source_name_ch1"]
        if not source.lower().startswith(group.lower() + " "):
            raise ValueError(f"Group disagrees with tissue metadata in {accession}.")
        if SOURCE_STAGE.get(source[len(group) + 1:]) != stage:
            raise ValueError(f"Stage disagrees with tissue metadata in {accession}.")
        rows.append((accession, row["title"], person, group, stage))
    manifest = pd.DataFrame(rows, columns=["gsm", "title", "participant", "group", "stage"])
    sizes = manifest.groupby(["participant", "group"])["stage"].agg(set)
    counts = sizes.groupby(level="group").size().to_dict()
    if (
        manifest.duplicated(["participant", "stage"]).any()
        or manifest.groupby("participant")["group"].nunique().max() != 1
        or counts != dict.fromkeys(GROUPS, 9)
        or any(stages != set(STAGES) for stages in sizes)
    ):
        raise ValueError("The expected nine complete biopsy triplets per phenotype were not found.")
    return manifest


def select_probes(annotation: pd.DataFrame) -> pd.DataFrame:
    records = []
    symbol = annotation["gene_symbol"].str.split(" /// ", regex=False)
    ids = annotation["entrez_id"].str.split(" /// ", regex=False)
    for gene, entrez in TARGET_IDS.items():
        relevant = symbol.map(lambda parts: gene in parts) | ids.map(lambda parts: entrez in parts)
        matches = annotation.loc[relevant]
        if matches.empty:
            records.append((gene, entrez, "", "", "", False, "No platform match"))
        for row in matches.itertuples(index=False):
            if row.gene_symbol != gene or row.entrez_id != entrez:
                reason = "Ambiguous annotation or symbol/ID disagreement"
            elif not re.fullmatch(r"\d+(?:_[as])?_at", row.probe_set):
                reason = "Cross-hybridizing or unsupported probe-set suffix"
            else:
                reason = "Unique matching annotation and eligible suffix"
            records.append((gene, entrez, row.probe_set, row.gene_symbol, row.entrez_id,
                            reason.startswith("Unique"), reason))
    probes = pd.DataFrame(records, columns=[
        "target_gene", "target_entrez_id", "probe_set", "annotated_symbol",
        "annotated_entrez_id", "included", "decision",
    ])
    expected = {"FABP5", "CRABP2", *LIPOGENESIS_GENES}
    if set(probes.loc[probes["included"], "target_gene"]) != expected:
        raise ValueError("The deposited target mapping differs from the documented mapping.")
    return probes


def array_quality(matrix: pd.DataFrame, manifest: pd.DataFrame, output: Path) -> dict:
    expressions = matrix.to_numpy().T
    quantiles = np.quantile(expressions, [0, .25, .5, .75, 1], axis=1).T
    variable = matrix.loc[~matrix.index.str.startswith("AFFX")].var(axis=1)
    features = variable.nlargest(500).index
    centered = matrix.loc[features].to_numpy().T
    centered = centered - centered.mean(axis=0)
    u, singular, _ = np.linalg.svd(centered, full_matrices=False)
    coordinate = u[:, :2] * singular[:2]
    explained = 100 * singular[:2]**2 / (singular**2).sum()
    array_cor = np.corrcoef(expressions)
    other_array_cor = array_cor[~np.eye(len(array_cor), dtype=bool)].reshape(len(array_cor), -1)
    qc = manifest.set_index("gsm").loc[matrix.columns].reset_index(names="gsm")
    qc[["minimum", "q25", "median", "q75", "maximum"]] = quantiles
    qc["median_correlation_with_other_arrays"] = np.median(other_array_cor, axis=1)
    qc[["pc1", "pc2"]] = coordinate
    qc.to_csv(output / "array_quality.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    for group, color, marker in zip(GROUPS, ["#257783", "#A85642"], ["o", "s"]):
        group_rows = qc["group"].eq(group)
        axes[0].scatter(np.flatnonzero(group_rows) + 1, qc.loc[group_rows, "median"],
                        color=color, marker=marker, s=17, alpha=.85, label=group)
        for stage, style in zip(STAGES, ["none", "full", "left"]):
            rows = group_rows & qc["stage"].eq(stage)
            axes[1].plot(qc.loc[rows, "pc1"], qc.loc[rows, "pc2"], linestyle="none",
                         marker=marker, color=color, fillstyle=style, markersize=6,
                         label=f"{group}, {stage.lower()}")
    axes[0].set(xlabel="Array in GEO file order", ylabel="Median RMA log₂ signal")
    axes[0].legend(frameon=False, fontsize=8)
    axes[1].set(xlabel=f"PC1 ({explained[0]:.1f}%)", ylabel=f"PC2 ({explained[1]:.1f}%)")
    axes[1].legend(frameon=False, fontsize=7, loc="best")
    fig.savefig(output / "array_quality.png", dpi=185)
    plt.close(fig)
    return {
        "array_median_min": float(quantiles[:, 2].min()),
        "array_median_max": float(quantiles[:, 2].max()),
        "min_array_median_correlation": float(qc["median_correlation_with_other_arrays"].min()),
        "pca_explained_percent": explained.tolist(),
    }


def mean_interval(values: np.ndarray) -> tuple[float, float, float]:
    mean = float(np.mean(values))
    margin = float(stats.t.ppf(.975, len(values) - 1) * stats.sem(values))
    return mean, mean - margin, mean + margin


def welch_difference(sp: np.ndarray, nsp: np.ndarray) -> dict:
    difference = float(np.mean(sp) - np.mean(nsp))
    a, b = sp.var(ddof=1) / len(sp), nsp.var(ddof=1) / len(nsp)
    se = np.sqrt(a + b)
    if se == 0:
        raise ValueError("Both group variances are zero for the requested contrast.")
    df = (a + b)**2 / (a*a / (len(sp) - 1) + b*b / (len(nsp) - 1))
    margin = stats.t.ppf(.975, df) * se
    return {
        "scar_prone_minus_non_scar_prone": difference, "standard_error": se,
        "df": df, "ci_low": difference - margin, "ci_high": difference + margin,
        "p_two_sided": 2 * stats.t.sf(abs(difference / se), df),
    }


def permutation_p(sp: np.ndarray, nsp: np.ndarray) -> tuple[int, float]:
    """Enumerate every relabeling of the participant contrasts with fixed group sizes."""
    pooled = np.r_[sp, nsp]
    combinations = np.array(list(itertools.combinations(range(len(pooled)), len(sp))))
    sums = pooled[combinations].sum(axis=1)
    null = sums / len(sp) - (pooled.sum() - sums) / len(nsp)
    observed = abs(sp.mean() - nsp.mean())
    return len(null), float(np.mean(np.abs(null) >= observed - 1e-12))


def group_values(values: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    return tuple(values.xs(group, level="group").to_numpy() for group in GROUPS[::-1])


def contrasts_for_score(by_stage: pd.DataFrame, score: str) -> dict[str, pd.Series]:
    values = by_stage[score]
    contrasts = {
        name: values[later] - values[earlier] for name, (later, earlier) in CONTRASTS.items()
    }
    contrasts["change_in_absolute_nonlesional_deviation"] = (
        contrasts["day21_minus_nonlesional"].abs() - contrasts["early_minus_nonlesional"].abs()
    )
    return contrasts


def associate_changes(changes: pd.DataFrame) -> dict:
    """Estimate association between scores after removing each phenotype mean."""
    x = changes["fabp5_minus_crabp2"]
    y = changes["lipogenesis_index"]
    xc = (x - x.groupby(level="group").transform("mean")).to_numpy()
    yc = (y - y.groupby(level="group").transform("mean")).to_numpy()
    slope = float(xc @ yc / (xc @ xc))
    correlation = float(xc @ yc / np.sqrt((xc @ xc) * (yc @ yc)))
    df = len(yc) - len(GROUPS) - 1
    se = np.sqrt(np.sum((yc - slope * xc)**2) / df / (xc @ xc))
    margin = stats.t.ppf(.975, df) * se
    return {"n": len(yc), "slope": slope, "ci_low": slope - margin, "ci_high": slope + margin,
            "partial_correlation": correlation, "residual_df": df}


def plot_paired_profiles(profiles: pd.DataFrame, output: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(9.3, 4.15), sharey=True, layout="constrained")
    relative = profiles["fabp5_minus_crabp2"].loc[:, list(STAGES)].copy()
    relative = relative.sub(relative["Nonlesional"], axis=0)
    for ax, group, color in zip(axes, GROUPS, ["#257783", "#A85642"]):
        lines = relative.xs(group, level="group").to_numpy()
        ax.plot(range(3), lines.T, color=color, alpha=.34, marker="o", markersize=3)
        ax.plot(range(3), lines.mean(axis=0), color=color, linewidth=2.5, marker="o", markersize=5,
                label="Group mean")
        ax.axhline(0, color=".55", linewidth=.75, linestyle="--")
        ax.set(title=group, xticks=range(3), xticklabels=["Nonlesional", "Early", "Day 21"])
        ax.legend(frameon=False, fontsize=8)
    axes[0].set_ylabel("FABP5 minus CRABP2, relative to nonlesional\n(log₂ signal units)")
    fig.savefig(output / "paired_expression_profiles.png", dpi=185)
    plt.close(fig)


def analyze(path: Path, output: Path) -> None:
    metadata, annotation, matrix = read_soft(path)
    manifest = sample_manifest(metadata)
    probes = select_probes(annotation)
    output.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(output / "sample_manifest.csv", index=False)
    probes.to_csv(output / "probe_map.csv", index=False)
    quality = array_quality(matrix, manifest, output)

    scores = manifest.set_index("gsm")[["participant", "group", "stage"]].copy()
    kept = probes.loc[probes["included"]]
    for gene, rows in kept.groupby("target_gene"):
        scores[gene] = matrix.loc[rows["probe_set"]].median(axis=0)
    scores["fabp5_minus_crabp2"] = scores["FABP5"] - scores["CRABP2"]
    scores["lipogenesis_index"] = scores[list(LIPOGENESIS_GENES)].mean(axis=1)
    by_stage = scores.set_index(["participant", "group", "stage"]).unstack("stage")
    primary_score = "fabp5_minus_crabp2"
    targets = [primary_score, "FABP5", "CRABP2", "lipogenesis_index", *LIPOGENESIS_GENES]
    effects, group_means, participant_changes = [], [], {}
    for score in targets:
        for label, contrast in contrasts_for_score(by_stage, score).items():
            sp, nsp = group_values(contrast)
            effect = welch_difference(sp, nsp)
            primary = score == primary_score and label == "day21_minus_early"
            if not primary:
                effect.pop("p_two_sided")
            effects.append({"measure": score, "contrast": label, "primary": primary,
                            "n_scar_prone": len(sp), "n_non_scar_prone": len(nsp), **effect})
            for group, values in zip(GROUPS[::-1], [sp, nsp]):
                mean, low, high = mean_interval(values)
                group_means.append({"measure": score, "contrast": label, "group": group,
                                    "n": len(values), "mean": mean, "ci_low": low, "ci_high": high})
            participant_changes[f"{score}__{label}"] = contrast
    effects = pd.DataFrame(effects)
    effects.to_csv(output / "contrast_estimates.csv", index=False)
    pd.DataFrame(group_means).to_csv(output / "group_contrasts.csv", index=False)
    changes = pd.DataFrame(participant_changes)
    changes.to_csv(output / "participant_contrasts.csv")
    plot_paired_profiles(by_stage, output)

    change_label = "day21_minus_early"
    paired = changes[[f"{key}__{change_label}" for key in (primary_score, "lipogenesis_index")]]
    paired = paired.set_axis([primary_score, "lipogenesis_index"], axis=1)
    association = associate_changes(paired)
    sp, nsp = group_values(paired[primary_score])
    permutations, permutation_probability = permutation_p(sp, nsp)
    influence = []
    for person in paired.index:
        reduced = paired.drop(index=person)
        a, b = group_values(reduced[primary_score])
        influence.append({
            "omitted_participant": person[0], "omitted_group": person[1],
            "primary_estimate": float(a.mean() - b.mean()),
            "lipogenesis_association_slope": associate_changes(reduced)["slope"],
        })
    pd.DataFrame(influence).to_csv(output / "leave_one_participant_out.csv", index=False)

    # Show how the exploratory association depends on membership of the four-gene index.
    omitted_genes, probe_effects = [], []
    for omitted_gene in LIPOGENESIS_GENES:
        used = [f"{gene}__{change_label}" for gene in LIPOGENESIS_GENES if gene != omitted_gene]
        alternative = paired.assign(lipogenesis_index=changes[used].mean(axis=1))
        a, b = group_values(alternative["lipogenesis_index"])
        omitted_genes.append({"omitted_gene": omitted_gene, **associate_changes(alternative),
                              "index_contrast_scar_prone_minus_non_scar_prone": a.mean() - b.mean()})
    pd.DataFrame(omitted_genes).to_csv(output / "leave_one_lipogenesis_gene_out.csv", index=False)
    for row in kept.itertuples(index=False):
        intensities = matrix.loc[row.probe_set]
        stage = scores[["participant", "group", "stage"]].assign(signal=intensities)
        stage = stage.pivot(index=["participant", "group"], columns="stage", values="signal")
        a, b = group_values(stage["Day 21"] - stage["Early"])
        estimate = welch_difference(a, b)
        estimate.pop("p_two_sided")
        probe_effects.append({"gene": row.target_gene, "probe_set": row.probe_set, **estimate})
    pd.DataFrame(probe_effects).to_csv(output / "probe_level_contrasts.csv", index=False)

    primary = effects.loc[effects["primary"]].iloc[0].to_dict()
    assert np.isclose(primary["scar_prone_minus_non_scar_prone"], sp.mean() - nsp.mean())
    assert np.allclose(paired[primary_score], changes[f"FABP5__{change_label}"]
                       - changes[f"CRABP2__{change_label}"])
    audit = {
        "series": "GSE108110", "platform": "GPL570", "source_filename": path.name,
        "biopsies": len(manifest), "participants": int(manifest["participant"].nunique()),
        "participants_per_group": {group: 9 for group in GROUPS},
        "probe_sets_per_biopsy": len(matrix), "nonfinite_values": 0, "excluded_arrays": 0,
        "array_quality": quality, "primary": primary,
        "primary_permutation_count": permutations, "primary_permutation_p_two_sided": permutation_probability,
        "exploratory_lipogenesis_association": association,
        "software": {"python": platform.python_version(), "numpy": np.__version__,
                     "pandas": pd.__version__, "scipy": scipy.__version__,
                     "matplotlib": matplotlib.__version__},
    }
    (output / "run_summary.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(f"GSE108110 complete. {len(manifest)} biopsies. Output in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--soft", required=True, type=Path, help="Path to GEO family SOFT .gz")
    parser.add_argument("--out", required=True, type=Path, help="Directory for output")
    args = parser.parse_args()
    analyze(args.soft, args.out)
