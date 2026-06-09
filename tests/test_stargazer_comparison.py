from pgx_pipeline.external.stargazer_runner import compare_stargazer_calls


def test_reversed_diplotype_is_a_match():
    rows = compare_stargazer_calls(
        {("S1", "CYP2C19"): "*2/*17"},
        {
            ("S1", "CYP2C19"): {
                "diplotype": "*17/*2",
                "phenotype": "IM",
                "status": "genotyped",
            }
        },
    )

    assert len(rows) == 1
    assert rows[0].match_status == "MATCH"
