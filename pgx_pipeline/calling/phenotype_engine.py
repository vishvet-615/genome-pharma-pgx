from typing import List
import pandas as pd

from pgx_pipeline.models.diplotype import DiplotypeCall


class PhenotypeEngine:
    def __init__(self, rules_star_tsv_path: str):
        df = pd.read_csv(rules_star_tsv_path, sep="\t")
        self.phenotype_map = {}
        for _, row in df.iterrows():
            if "phenotype" in row and pd.notna(row["phenotype"]):
                self.phenotype_map[(str(row["gene"]).strip(), str(row["diplotype"]).strip())] = str(row["phenotype"]).strip()

    @staticmethod
    def _reverse_diplotype(diplotype: str) -> str:
        parts = diplotype.split("/")
        return "/".join(reversed(parts)) if len(parts) == 2 else diplotype

    def assign_phenotypes(self, diplotype_calls: List[DiplotypeCall]) -> List[DiplotypeCall]:
        for call in diplotype_calls:
            key = (call.gene, call.diplotype)
            rev_key = (call.gene, self._reverse_diplotype(call.diplotype))
            call.phenotype = self.phenotype_map.get(key) or self.phenotype_map.get(rev_key) or "Unknown"
            call.activity_score = -1.0
        return diplotype_calls
