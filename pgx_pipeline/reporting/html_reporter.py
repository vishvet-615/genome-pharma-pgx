import os
from datetime import date
from typing import Dict, List, Optional
from collections import defaultdict
from jinja2 import Environment, FileSystemLoader

from pgx_pipeline.models.diplotype import DiplotypeCall
from pgx_pipeline.models.recommendation import Recommendation
from pgx_pipeline.hla.hibag_runner import HLAResult
from pgx_pipeline.external.stargazer_runner import StargazerComparison
from pgx_pipeline.reporting.llm_summary import LLMSummaryGenerator


class HTMLReporter:
    def __init__(self, templates_dir: str, llm_summary_generator: Optional[LLMSummaryGenerator] = None):
        self.env = Environment(loader=FileSystemLoader(templates_dir))
        self.template = self.env.get_template("report_template.html")
        self.llm_summary_generator = llm_summary_generator

    def generate_reports(
        self,
        diplotype_calls: List[DiplotypeCall],
        recommendations: List[Recommendation],
        out_dir: str,
        hla_results: Optional[List[HLAResult]] = None,
        stargazer_results: Optional[List[StargazerComparison]] = None,
    ):
        os.makedirs(out_dir, exist_ok=True)
        sample_diplotypes = defaultdict(list)
        for call in diplotype_calls:
            sample_diplotypes[call.sample].append(call)
        sample_recs = defaultdict(list)
        for rec in recommendations:
            sample_recs[rec.sample].append(rec)
        sample_hla = defaultdict(list)
        for result in hla_results or []:
            if result.sample == "ALL":
                continue
            sample_hla[result.sample].append(result)
        global_hla = [result for result in hla_results or [] if result.sample == "ALL"]
        sample_stargazer = defaultdict(list)
        global_stargazer = []
        for result in stargazer_results or []:
            if result.sample == "ALL":
                global_stargazer.append(result)
            else:
                sample_stargazer[result.sample].append(result)

        for sample_id in sample_diplotypes:
            diplotypes = sample_diplotypes[sample_id]
            recs = sample_recs.get(sample_id, [])
            confidences = [d.confidence for d in diplotypes]
            summary_confidence = "LOW" if "LOW" in confidences else "MODERATE" if "MODERATE" in confidences else "HIGH"
            all_warnings = []
            for d in diplotypes:
                all_warnings.extend(self._reportable_warnings(d.warnings))
            hla_for_sample = sample_hla.get(sample_id, [])
            hla_display = hla_for_sample or global_hla
            stargazer_for_sample = sample_stargazer.get(sample_id, [])
            patient_summary = self._build_patient_summary(
                diplotypes=diplotypes,
                recommendations=recs,
                hla_results=hla_for_sample,
                has_hla_dataset=bool(hla_results),
                warnings=all_warnings,
            )
            if self.llm_summary_generator:
                patient_summary = self.llm_summary_generator.generate(
                    sample_id=sample_id,
                    diplotypes=diplotypes,
                    recommendations=recs,
                    hla_results=hla_for_sample,
                    warnings=all_warnings,
                    fallback_summary=patient_summary,
                )
            html_content = self.template.render(
                sample_id=sample_id,
                diplotypes=diplotypes,
                recommendations=recs,
                hla_results=hla_display,
                hla_profile=self._build_hla_profile(hla_for_sample),
                hla_available=bool(hla_for_sample),
                hla_dataset_available=bool(hla_results),
                stargazer_results=stargazer_for_sample,
                stargazer_global_results=global_stargazer,
                patient_summary=patient_summary,
                summary_confidence=summary_confidence,
                warnings=all_warnings,
                analysis_date=date.today().strftime("%d.%m.%Y"),
                summary_generated_by_ai=bool(self.llm_summary_generator),
            )
            report_path = os.path.join(out_dir, f"{sample_id}_pgx_report.html")
            with open(report_path, "w", encoding="utf-8") as f:
                f.write(html_content)
            print(f"[Успех] Клинический отчет для пациента {sample_id} сохранен в: {report_path}")

    @staticmethod
    def _reportable_warnings(warnings: List[str]) -> List[str]:
        reportable = []
        hidden_fragments = [
            "No non-reference STAR allele matched",
            "defaulted to *1/*1",
        ]

        for warning in warnings:
            text = str(warning).strip()
            if not text:
                continue
            if any(fragment in text for fragment in hidden_fragments):
                continue
            reportable.append(text)

        return reportable

    @staticmethod
    def _build_hla_profile(hla_results: List[HLAResult]) -> str:
        if not hla_results:
            return ""

        preferred_order = [
            "HLA-A",
            "HLA-B",
            "HLA-C",
            "HLA-DRB1",
            "HLA-DQB1",
            "HLA-DPB1",
            "HLA-DQA1",
        ]
        by_locus: Dict[str, HLAResult] = {hla.locus: hla for hla in hla_results}

        parts = []
        for locus in preferred_order:
            hla = by_locus.get(locus)
            if not hla:
                continue
            allele1 = hla.allele1 or "N/A"
            allele2 = hla.allele2 or "N/A"
            parts.append(f"{locus} {allele1}/{allele2}")

        return "; ".join(parts)

    @classmethod
    def _build_patient_summary(
        cls,
        diplotypes: List[DiplotypeCall],
        recommendations: List[Recommendation],
        hla_results: List[HLAResult],
        has_hla_dataset: bool,
        warnings: List[str],
    ) -> List[str]:
        summary = []

        altered = [
            d for d in diplotypes
            if d.phenotype and d.phenotype not in {"NM", "Unknown", "N/A"}
        ]
        if altered:
            altered_text = ", ".join(
                f"{d.gene}: {d.phenotype} ({d.diplotype})"
                for d in altered[:4]
            )
            if len(altered) > 4:
                altered_text += f" и еще {len(altered) - 4}"
            summary.append(f"Ключевые отличия метаболизма: {altered_text}.")
        else:
            summary.append("По основным PGx-генам выраженных отклонений метаболического статуса не выявлено.")

        priority_recs = [
            r for r in recommendations
            if r.evidence_level in {"A", "B"} and r.drug != "All Linked Drugs"
        ]
        if priority_recs:
            drugs = []
            seen = set()
            for rec in priority_recs:
                key = str(rec.drug).strip()
                if key and key not in seen:
                    seen.add(key)
                    drugs.append(key)
                if len(drugs) == 4:
                    break
            summary.append(
                "Наиболее важные лекарственные рекомендации затрагивают: "
                f"{', '.join(drugs)}."
            )
        else:
            summary.append("Критичных лекарственных рекомендаций уровня A/B для этого профиля не найдено.")

        moderate_or_low = [d for d in diplotypes if d.confidence in {"MODERATE", "LOW"}]
        if moderate_or_low:
            genes = []
            seen = set()
            for call in moderate_or_low:
                if call.gene not in seen:
                    seen.add(call.gene)
                    genes.append(call.gene)
            summary.append(
                "Интерпретировать осторожно: часть вызовов имеет неполное покрытие маркеров "
                f"({', '.join(genes[:5])})."
            )

        if hla_results:
            ok = sum(1 for hla in hla_results if hla.status == "OK")
            low = sum(1 for hla in hla_results if hla.status == "LOW_CONFIDENCE")
            summary.append(
                f"HLA-профиль рассчитан методом HIBAG: {ok} локус(ов) OK"
                + (f", {low} LOW_CONFIDENCE." if low else ".")
            )
        elif has_hla_dataset:
            summary.append("HLA-профиль для этого образца недоступен: sample не найден в подготовленной chr6/MHC панели.")
        else:
            summary.append("HLA-профиль не рассчитывался для этого запуска.")

        if warnings:
            summary.append("Подробные ограничения интерпретации перечислены ниже перед таблицами.")

        return summary
