import os
from typing import List, Dict, Any, Tuple, Optional
import pandas as pd

from pgx_pipeline.models.diplotype import DiplotypeCall
from pgx_pipeline.models.variant import VariantCall
from pgx_pipeline.models.recommendation import Recommendation


class RecommendationEngine:
    def __init__(self, rules_dir: str):
        self.rules_dir = rules_dir
        self.rules_star = self._read("rulesstar_alleles.tsv")
        self.rules_snp = self._read("rulessnp_rules.tsv")
        self.rules_comb_star_star = self._read("rules_comb_star_alleles.tsv", required=False)
        self.rules_comb_star_snp = self._read("rules_comb_star_alleles_snp.tsv", required=False)

    def _read(self, filename: str, required: bool = True) -> pd.DataFrame:
        path = os.path.join(self.rules_dir, filename)
        if not os.path.exists(path):
            if required:
                raise FileNotFoundError(path)
            return pd.DataFrame()
        df = pd.read_csv(path, sep="\t")
        for c in df.columns:
            if df[c].dtype == object:
                df[c] = df[c].astype(str).str.strip()
        return df

    @staticmethod
    def _gt_status(call: VariantCall) -> str:
        if len(call.gt) == 0:
            return "NO_CALL"
        if len(call.gt) == 2 and call.gt[0] == 0 and call.gt[1] == 0:
            return "HOM_REF"
        if len(call.gt) == 2 and call.gt[0] == call.gt[1] and call.gt[0] != 0:
            return "HOM_ALT"
        if any(x != 0 for x in call.gt):
            return "HET"
        return "AMBIGUOUS"

    @staticmethod
    def _reverse_diplotype(diplotype: str) -> str:
        parts = diplotype.split("/")
        return "/".join(reversed(parts)) if len(parts) == 2 else diplotype

    @staticmethod
    def _rec(sample: str, drug: str, gene: str, phenotype: str, effect: str, recommendation: str, evidence_level: str = "A") -> Recommendation:
        return Recommendation(sample=sample, drug=drug, gene=gene, phenotype=phenotype, effect=effect, recommendation=recommendation, evidence_level=evidence_level)

    @staticmethod
    def _evidence_level(row: Any) -> str:
        for column in ("evidence_level", "cpic_level"):
            if column in row:
                value = str(row.get(column, "")).strip().upper()
                if value and value != "NAN":
                    return value
        return "A"

    def generate_recommendations(self, diplotype_calls: List[DiplotypeCall], variant_calls: Optional[List[VariantCall]] = None) -> List[Recommendation]:
        clinical_report: List[Recommendation] = []
        by_sample_gene = {(d.sample, d.gene): d for d in diplotype_calls}
        by_sample_marker = {}
        if variant_calls:
            by_sample_marker = {(v.sample, v.rsid): v for v in variant_calls}

        samples = sorted({d.sample for d in diplotype_calls})
        processed = set()

        # 1. Combined star+star rules, e.g. sertraline CYP2C19+CYP2B6
        if not self.rules_comb_star_star.empty:
            for _, row in self.rules_comb_star_star.iterrows():
                for sample in samples:
                    d1 = by_sample_gene.get((sample, row["gene1"]))
                    d2 = by_sample_gene.get((sample, row["gene2"]))
                    if d1 and d2 and d1.phenotype == row["phenotype1"] and d2.phenotype == row["phenotype2"]:
                        key = (sample, row["drug"])
                        if key not in processed:
                            clinical_report.append(self._rec(sample, row["drug"], f'{row["gene1"]}+{row["gene2"]}', f'{d1.phenotype}+{d2.phenotype}', "Комбинированное фармакогенетическое правило", row["recommendation"], self._evidence_level(row)))
                            processed.add(key)

        # 2. Combined star+SNP rules, e.g. warfarin CYP2C9+VKORC1
        if variant_calls and not self.rules_comb_star_snp.empty:
            for _, row in self.rules_comb_star_snp.iterrows():
                for sample in samples:
                    d = by_sample_gene.get((sample, row["star_gene"]))
                    v = by_sample_marker.get((sample, row["marker_id"]))
                    if not d or not v:
                        continue
                    dip_ok = d.diplotype == row["diplotype"] or self._reverse_diplotype(d.diplotype) == row["diplotype"]
                    gt_ok = self._gt_status(v) == row["genotype"]
                    key = (sample, row["drug"])
                    if dip_ok and gt_ok and key not in processed:
                        clinical_report.append(self._rec(sample, row["drug"], f'{row["star_gene"]}+{row["marker_id"]}', d.phenotype, row.get("effect", ""), row["recommendation"], self._evidence_level(row)))
                        processed.add(key)

        # 3. Single star rules
        for d in diplotype_calls:
            for _, row in self.rules_star[self.rules_star["gene"] == d.gene].iterrows():
                dip_ok = d.diplotype == row["diplotype"] or self._reverse_diplotype(d.diplotype) == row["diplotype"]
                key = (d.sample, row["drug"])
                if dip_ok and key not in processed:
                    clinical_report.append(self._rec(d.sample, row["drug"], d.gene, d.phenotype, row.get("effect", ""), row.get("recommendation", ""), self._evidence_level(row)))
                    processed.add(key)

        # 4. Single SNP rules
        if variant_calls:
            for v in variant_calls:
                status = self._gt_status(v)
                rows = self.rules_snp[(self.rules_snp["marker_id"] == v.rsid) & (self.rules_snp["genotype_rule"] == status)]
                for _, row in rows.iterrows():
                    key = (v.sample, row["drug"])
                    if key not in processed:
                        clinical_report.append(self._rec(v.sample, row["drug"], row["gene"], status, row.get("effect", ""), row.get("recommendation", ""), self._evidence_level(row)))
                        processed.add(key)

        return clinical_report
