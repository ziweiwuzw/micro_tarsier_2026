"""Combine all three-group limma-enriched SGBs and genera into one CSV."""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[2]
ROOT = PROJECT / "data"
LIMMA = ROOT / "statiscal/three_group_limma"
OUTPUT = ROOT / "figure3/derived/three_group_limma_significant_SGB_genus_282_features.csv"


def read_csv(path: Path, delimiter: str = ",") -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def clean_taxon(value: str) -> str:
    return value.split("__", 1)[-1] if "__" in value else value


def significant_row(row: dict[str, str], feature_type: str,
                    taxonomy: dict[str, str] | None = None) -> dict[str, str]:
    group = row["significant_group"]
    assert group in {"Western", "Herbivores", "Omnivores"}
    h = row["Focal_vs_Herbivores_q_bonferroni"]
    o = row["Focal_vs_Omnivores_q_bonferroni"]
    oh = row["Omnivores_vs_Herbivores_q_bonferroni"]
    if group == "Western":
        comparison_p = ("", h, o)
        assert float(h) < 0.05 and float(o) < 0.05
        assert float(row["Focal_vs_Herbivores_ln_difference"]) > 0
        assert float(row["Focal_vs_Omnivores_ln_difference"]) > 0
    elif group == "Herbivores":
        comparison_p = (h, "", oh)
        assert float(h) < 0.05 and float(oh) < 0.05
        assert float(row["Focal_vs_Herbivores_ln_difference"]) < 0
        assert float(row["Omnivores_vs_Herbivores_ln_difference"]) < 0
    else:
        comparison_p = (o, oh, "")
        assert float(o) < 0.05 and float(oh) < 0.05
        assert float(row["Focal_vs_Omnivores_ln_difference"]) < 0
        assert float(row["Omnivores_vs_Herbivores_ln_difference"]) > 0

    if feature_type == "SGB":
        assert taxonomy is not None
        feature_id = row["sgb_id"]
        species = clean_taxon(taxonomy["species"])
        genus = clean_taxon(taxonomy["genus"])
        family = clean_taxon(taxonomy["family"])
    else:
        feature_id = row["genus_id"]
        species = ""
        genus = clean_taxon(row["genus"])
        family = clean_taxon(row["family"])

    return {
        "Feature ID": feature_id,
        "Feature type": feature_type,
        "species": species,
        "genus": genus,
        "family": family,
        "Significantly enriched group": {
            "Western": "Western tarsier",
            "Herbivores": "Herbivores",
            "Omnivores": "Omnivores",
        }[group],
        "limma adjusted P (vs Western tarsier)": comparison_p[0],
        "limma adjusted P (vs Herbivores)": comparison_p[1],
        "limma adjusted P (vs Omnivores)": comparison_p[2],
    }


def main() -> None:
    taxonomy = {
        row["sgb_id"]: row
        for row in read_csv(ROOT / "meta/sgb_taxonomy_gtdbtk.tsv", "\t")
    }
    sgb = read_csv(LIMMA / "sgb_all_2978_group_assignments.csv")
    genera = read_csv(LIMMA / "genus/genus_all_708_group_assignments.csv")
    assert len(sgb) == 2978 and len(genera) == 708
    significant_sgb = [r for r in sgb if r["significant_group"] != "Not higher than both"]
    significant_genera = [r for r in genera if r["significant_group"] != "Not higher than both"]
    assert len(significant_sgb) == 189 and len(significant_genera) == 93
    assert all(r["sgb_id"] in taxonomy for r in significant_sgb)
    rows = [significant_row(r, "SGB", taxonomy[r["sgb_id"]])
            for r in significant_sgb]
    rows += [significant_row(r, "Genus") for r in significant_genera]
    group_order = {"Western tarsier": 0, "Herbivores": 1, "Omnivores": 2}
    rows.sort(key=lambda r: (
        group_order[r["Significantly enriched group"]],
        0 if r["Feature type"] == "SGB" else 1,
        (r["species"] or r["genus"] or r["Feature ID"]).casefold(),
        r["Feature ID"],
    ))
    assert len({(r["Feature type"], r["Feature ID"]) for r in rows}) == 282
    assert Counter(r["Significantly enriched group"] for r in rows) == {
        "Western tarsier": 235, "Herbivores": 5, "Omnivores": 42,
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(OUTPUT)


if __name__ == "__main__":
    main()
