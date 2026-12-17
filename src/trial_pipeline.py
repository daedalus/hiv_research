"""Track 4 - Queryable dashboard of the 2026 HIV vaccine/cure trial pipeline.

Reads data/trials_2026.csv (curated from the 2026 HVTN/IAVI/AVAC pipeline
reports) and produces summary tables, a markdown briefing, and charts.
The dataset is intentionally small and hand-curated; treat counts as
representative of the bnAb-induction pipeline, not a complete registry.
"""
from __future__ import annotations

import os

import pandas as pd

DATA = os.path.join(os.path.dirname(__file__), "..", "data")
OUT = os.path.join(os.path.dirname(__file__), "..", "outputs")

# canonicalise the many spellings of a bnAb target site
CANON = {
    "CD4BS": "CD4 binding site",
    "VH1-46 CD4BS": "CD4 binding site",
    "CD4BS + V3-Glycan": "Multi-target",
    "V2 Apex": "V2 apex",
    "V3-Glycan": "V3 glycan",
    "MPER": "MPER",
    "Fusion Peptide": "Fusion peptide",
    "Platform/Adjuvant": "Platform/adjuvant",
    "Multiple": "Multi-target",
    "Provirus (LTR/Gag)": "Provirus",
}


def load() -> pd.DataFrame:
    df = pd.read_csv(os.path.join(DATA, "trials_2026.csv"))
    df["target_class"] = df["target"].map(lambda t: CANON.get(t, t))
    df["status"] = df["status"].str.strip()
    return df


def summarize(df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    return {
        "by_type": df.groupby("type").size().sort_values(ascending=False).to_frame("n"),
        "by_status": df.groupby("status").size().sort_values(ascending=False).to_frame("n"),
        "target_x_status": pd.crosstab(df["target_class"], df["status"]),
        "vaccine_targets": (df[df["category"] == "vaccine"]
                            .groupby("target_class").size().sort_values(ascending=False)
                            .to_frame("n")),
    }


def write_markdown(df: pd.DataFrame, summ: dict[str, pd.DataFrame], path: str) -> None:
    lines = ["# 2026 HIV vaccine/cure trial pipeline dashboard", "",
             f"Curated trials in dataset: **{len(df)}**", "",
             "## By trial type", "", summ["by_type"].to_markdown(), "",
             "## By status", "", summ["by_status"].to_markdown(), "",
             "## bnAb target site x status", "", summ["target_x_status"].to_markdown(), "",
             "## Vaccine targets (most contested sites)", "",
             summ["vaccine_targets"].to_markdown(), ""]
    with open(path, "w") as fh:
        fh.write("\n".join(lines))


def plot(df: pd.DataFrame, path: str) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    xt = pd.crosstab(df["target_class"], df["status"])
    xt.plot(kind="barh", stacked=True, ax=axes[0], colormap="tab10")
    axes[0].set_xlabel("number of trials")
    axes[0].set_ylabel("")
    axes[0].set_title("Trials by bnAb target site and status")
    axes[0].legend(fontsize=7, title="status")

    tp = df.groupby(["type", "category"]).size().unstack(fill_value=0)
    tp.plot(kind="bar", ax=axes[1], colormap="Set2")
    axes[1].set_xlabel("")
    axes[1].set_ylabel("number of trials")
    axes[1].set_title("Trials by type and category")
    axes[1].legend(fontsize=7)
    plt.setp(axes[1].get_xticklabels(), rotation=0)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main() -> None:
    os.makedirs(OUT, exist_ok=True)
    df = load()
    summ = summarize(df)
    write_markdown(df, summ, os.path.join(OUT, "TRIAL_DASHBOARD.md"))
    plot(df, os.path.join(OUT, "trial_pipeline.png"))
    for name, s in summ.items():
        print(f"\n== {name} ==")
        print(s.to_string())


if __name__ == "__main__":
    main()
