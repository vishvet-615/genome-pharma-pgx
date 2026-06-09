import csv
from pathlib import Path

from pgx_pipeline.models.diplotype import DiplotypeCall
from pgx_pipeline.rules.recommendation_engine import RecommendationEngine


def _write_tsv(path: Path, fieldnames, rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def test_reads_explicit_evidence_level(tmp_path):
    _write_tsv(
        tmp_path / "rulesstar_alleles.tsv",
        ["drug", "gene", "diplotype", "phenotype", "effect", "recommendation", "evidence_level"],
        [
            {
                "drug": "example",
                "gene": "CYP2C19",
                "diplotype": "*1/*2",
                "phenotype": "IM",
                "effect": "example effect",
                "recommendation": "example recommendation",
                "evidence_level": "B",
            }
        ],
    )
    _write_tsv(
        tmp_path / "rulessnp_rules.tsv",
        ["drug", "gene", "marker_id", "genotype_rule", "effect", "recommendation"],
        [],
    )

    engine = RecommendationEngine(str(tmp_path))
    calls = [
        DiplotypeCall(
            sample="S1",
            gene="CYP2C19",
            diplotype="*1/*2",
            phenotype="IM",
            confidence="HIGH",
        )
    ]

    recommendations = engine.generate_recommendations(calls)

    assert len(recommendations) == 1
    assert recommendations[0].evidence_level == "B"


def test_defaults_to_level_a_for_legacy_rules(tmp_path):
    _write_tsv(
        tmp_path / "rulesstar_alleles.tsv",
        ["drug", "gene", "diplotype", "phenotype", "effect", "recommendation"],
        [
            {
                "drug": "example",
                "gene": "CYP3A5",
                "diplotype": "*1/*3",
                "phenotype": "IM",
                "effect": "example effect",
                "recommendation": "example recommendation",
            }
        ],
    )
    _write_tsv(
        tmp_path / "rulessnp_rules.tsv",
        ["drug", "gene", "marker_id", "genotype_rule", "effect", "recommendation"],
        [],
    )

    engine = RecommendationEngine(str(tmp_path))
    calls = [
        DiplotypeCall(
            sample="S1",
            gene="CYP3A5",
            diplotype="*1/*3",
            phenotype="IM",
            confidence="HIGH",
        )
    ]

    recommendations = engine.generate_recommendations(calls)

    assert recommendations[0].evidence_level == "A"
