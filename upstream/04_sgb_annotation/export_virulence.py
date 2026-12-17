#!/usr/bin/env python3
"""Export VFDB Set A hits and SGB-level category summaries."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path

from trait_io import dict_writer


HIT_FIELDS = ("mag_id", "orf_id", "source", "reference_id", "class", "description",
              "reference_source", "pident", "query_coverage", "subject_coverage",
              "evalue", "bitscore")
LONG_FIELDS = ("sgb_id", "feature", "members_with_feature", "members_total", "prevalence",
               "orf_count_across_members", "mean_orfs_per_member")


def header_id(description: str, prefix: str) -> str:
    matches = set(re.findall(rf"\b{prefix}\d+\b", description))
    return next(iter(matches)) if len(matches) == 1 else ""


def export(out: Path) -> None:
    with (out / "input_manifest.tsv").open(newline="", encoding="utf-8") as handle:
        manifest = list(csv.DictReader(handle, delimiter="\t"))
    membership = {row["mag_id"]: row["sgb_id"] for row in manifest}
    if not membership or len(membership) != len(manifest):
        raise ValueError("Empty or duplicate MAG in manifest")
    members: dict[str, set[str]] = defaultdict(set)
    for mag, sgb in membership.items():
        members[sgb].add(mag)

    member_counts: Counter[tuple[str, str]] = Counter()
    orf_counts: Counter[tuple[str, str]] = Counter()
    destination = out / "12_final_tables/vfdb"
    hit_count = 0
    with dict_writer(destination / "gene_x_vfdb_setA.tsv.gz",
                     ["sgb_id", *HIT_FIELDS, "vf_id", "vfc_id"]) as writer:
        for mag, sgb in membership.items():
            folder = out / "06_homology" / mag
            if not (folder / ".done").is_file():
                raise ValueError(f"Incomplete VFDB result: {mag}")
            seen_orfs = set()
            categories: dict[str, set[str]] = defaultdict(set)
            with (folder / "vfdb_A_best_hits.tsv").open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                if not set(HIT_FIELDS) <= set(reader.fieldnames or ()):
                    raise ValueError(f"Unexpected VFDB header: {folder}")
                for row in reader:
                    orf = row["orf_id"]
                    if (row["mag_id"] != mag or row["source"] != "vfdb_A" or
                            row["class"] != "virulence_candidate" or
                            not orf.startswith(mag + "_contig_") or orf in seen_orfs):
                        raise ValueError(f"Foreign or duplicate VFDB hit: {mag}: {orf}")
                    seen_orfs.add(orf)
                    category = header_id(row["description"], "VFC") or "unclassified"
                    categories[category].add(orf)
                    writer.writerow({"sgb_id": sgb,
                                     **{field: row[field] for field in HIT_FIELDS},
                                     "vf_id": header_id(row["description"], "VF"),
                                     "vfc_id": category})
                    hit_count += 1
            for category, orfs in categories.items():
                member_counts[sgb, category] += 1
                orf_counts[sgb, category] += len(orfs)

    with dict_writer(destination / "sgb_x_vfdb_category_long.tsv", LONG_FIELDS) as writer:
        for sgb, category in sorted(member_counts):
            total = len(members[sgb])
            positive = member_counts[sgb, category]
            count = orf_counts[sgb, category]
            writer.writerow({"sgb_id": sgb, "feature": category,
                             "members_with_feature": positive, "members_total": total,
                             "prevalence": f"{positive / total:.8g}",
                             "orf_count_across_members": count,
                             "mean_orfs_per_member": f"{count / total:.8g}"})
    print(f"VFDB: MAGs={len(membership)} SGBs={len(members)} hits={hit_count}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    export(parser.parse_args().out)
