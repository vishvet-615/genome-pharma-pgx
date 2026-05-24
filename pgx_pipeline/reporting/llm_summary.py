import json
import os
import re
import urllib.request
from typing import List, Optional

from pgx_pipeline.hla.hibag_runner import HLAResult
from pgx_pipeline.models.diplotype import DiplotypeCall
from pgx_pipeline.models.recommendation import Recommendation


class LLMSummaryGenerator:
    def __init__(
        self,
        model: str = "qwen2.5:3b",
        provider: str = "ollama",
        endpoint: str = "http://localhost:11434/api/chat",
        cache_dir: Optional[str] = None,
        timeout: int = 60,
    ):
        self.model = model
        self.provider = provider
        self.endpoint = endpoint
        self.cache_dir = cache_dir
        self.timeout = timeout

        if self.cache_dir:
            os.makedirs(self.cache_dir, exist_ok=True)

    @property
    def enabled(self) -> bool:
        return self.provider == "ollama"

    def generate(
        self,
        sample_id: str,
        diplotypes: List[DiplotypeCall],
        recommendations: List[Recommendation],
        hla_results: List[HLAResult],
        warnings: List[str],
        fallback_summary: List[str],
    ) -> List[str]:
        if not self.enabled:
            return fallback_summary

        cache_path = self._cache_path(sample_id)
        if cache_path and os.path.exists(cache_path):
            cached = self._read_cached(cache_path)
            if cached:
                return cached

        payload = self._build_patient_payload(
            sample_id=sample_id,
            diplotypes=diplotypes,
            recommendations=recommendations,
            hla_results=hla_results,
            warnings=warnings,
        )

        try:
            summary = self._call_ollama(payload)
        except Exception as exc:
            return fallback_summary + [f"LLM-резюме недоступно: {exc}"]

        paragraphs = self._parse_paragraphs(summary)
        if not paragraphs:
            return fallback_summary
        paragraphs = self._ensure_disclaimer(paragraphs)

        if cache_path:
            with open(cache_path, "w", encoding="utf-8") as f:
                f.write("\n\n".join(paragraphs))

        return paragraphs

    def _call_ollama(self, patient_payload: dict) -> str:
        system_prompt = (
            "Ты пишешь связное русскоязычное вступление к фармакогенетическому отчету.\n"
            "Используй только переданные структурированные данные.\n"
            "Можно пересказывать рекомендации из данных, но нельзя добавлять новые лекарства, диагнозы, дозировки или выводы, которых нет во входных данных.\n"
            "Пиши как клиническое пояснение для врача/студента: связно, ясно, без списков, без Markdown.\n"
            "Пиши кратко: 2 абзаца по 2-3 предложения.\n"
            "Первый абзац: главная интерпретация генов, фенотипов и наиболее важных лекарственных рекомендаций.\n"
            "Второй абзац: HLA-результат и ограничения интерпретации, если они есть.\n"
            "В конце второго абзаца обязательно добавь фразу: "
            "\"Данное резюме носит рекомендательный характер и не заменяет решение лечащего врача.\""
        )
        request_body = {
            "model": self.model,
            "messages": [
                {"role": "system", "content": system_prompt},
                {
                    "role": "user",
                    "content": "Данные пациента JSON:\n" + json.dumps(patient_payload, ensure_ascii=False),
                },
            ],
            "stream": False,
            "options": {
                "temperature": 0.2,
                "num_predict": 350,
            },
        }

        data = json.dumps(request_body, ensure_ascii=False).encode("utf-8")
        req = urllib.request.Request(
            self.endpoint,
            data=data,
            headers={
                "Content-Type": "application/json",
            },
            method="POST",
        )

        with urllib.request.urlopen(req, timeout=self.timeout) as response:
            response_data = json.loads(response.read().decode("utf-8"))

        message = response_data.get("message") or {}
        return str(message.get("content") or response_data.get("response", ""))

    @staticmethod
    def _build_patient_payload(
        sample_id: str,
        diplotypes: List[DiplotypeCall],
        recommendations: List[Recommendation],
        hla_results: List[HLAResult],
        warnings: List[str],
    ) -> dict:
        priority_diplotypes = [
            d for d in diplotypes
            if d.phenotype and d.phenotype not in {"NM", "Unknown", "N/A"}
        ]
        if not priority_diplotypes:
            priority_diplotypes = diplotypes[:4]

        priority_recommendations = [
            r for r in recommendations
            if r.evidence_level in {"A", "B"} and r.drug != "All Linked Drugs"
        ]
        if not priority_recommendations:
            priority_recommendations = recommendations[:6]

        priority_hla_loci = {"HLA-A", "HLA-B", "HLA-C", "HLA-DRB1", "HLA-DQB1"}

        return {
            "sample_id": sample_id,
            "diplotypes": [
                {
                    "gene": d.gene,
                    "diplotype": d.diplotype,
                    "phenotype": d.phenotype,
                    "activity_score": d.activity_score,
                    "confidence": d.confidence,
                    "warnings": d.warnings,
                }
                for d in priority_diplotypes[:6]
            ],
            "recommendations": [
                {
                    "drug": r.drug,
                    "gene": r.gene,
                    "phenotype": r.phenotype,
                    "effect": r.effect,
                    "recommendation": r.recommendation,
                    "evidence_level": r.evidence_level,
                }
                for r in priority_recommendations[:8]
            ],
            "hla": [
                {
                    "locus": h.locus,
                    "allele1": h.allele1,
                    "allele2": h.allele2,
                    "posterior_probability": h.posterior_probability,
                    "status": h.status,
                }
                for h in hla_results
                if h.locus in priority_hla_loci
            ],
            "warnings": warnings[:5],
        }

    @staticmethod
    def _parse_paragraphs(text: str) -> List[str]:
        normalized = str(text).replace("\r\n", "\n").strip()
        if not normalized:
            return []

        paragraphs = [
            re.sub(r"^\s*[-*•\d.)]+\s*", "", part).strip()
            for part in re.split(r"\n\s*\n|\n(?=[А-ЯA-Z])", normalized)
        ]
        paragraphs = [p for p in paragraphs if p]

        if len(paragraphs) == 1:
            return paragraphs

        return paragraphs[:2]

    @staticmethod
    def _ensure_disclaimer(paragraphs: List[str]) -> List[str]:
        disclaimer = "Данное резюме носит рекомендательный характер и не заменяет решение лечащего врача."
        if any("рекомендательный характер" in paragraph for paragraph in paragraphs):
            return paragraphs

        if not paragraphs:
            return [disclaimer]

        paragraphs[-1] = paragraphs[-1].rstrip() + " " + disclaimer
        return paragraphs

    def _cache_path(self, sample_id: str) -> Optional[str]:
        if not self.cache_dir:
            return None
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample_id)
        return os.path.join(self.cache_dir, f"{safe_name}.txt")

    @staticmethod
    def _read_cached(path: str) -> List[str]:
        with open(path, "r", encoding="utf-8") as f:
            return [line.strip() for line in f if line.strip()]
