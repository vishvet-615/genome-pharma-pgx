import json
import os
import re
import urllib.request
from typing import List, Optional

from pgx_pipeline.hla.hibag_runner import HLAResult
from pgx_pipeline.models.diplotype import DiplotypeCall
from pgx_pipeline.models.recommendation import Recommendation


class LLMSummaryGenerator:
    PROMPT_VERSION = "v6_fact_sheet_required"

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
            print(f"[LLM WARNING] Local summary generation failed for {sample_id}: {exc}")
            return self._ensure_disclaimer(fallback_summary)

        paragraphs = self._parse_paragraphs(summary)
        if not paragraphs or not self._is_summary_acceptable(paragraphs, recommendations):
            return self._ensure_disclaimer(fallback_summary)
        paragraphs = self._ensure_disclaimer(paragraphs)

        if cache_path:
            with open(cache_path, "w", encoding="utf-8") as f:
                f.write("\n\n".join(paragraphs))

        return paragraphs

    def _call_ollama(self, patient_payload: dict) -> str:
        system_prompt = (
            "Ты редактор фармакогенетического отчета. Твоя задача - написать короткое связное резюме на русском языке.\n"
            "СТРОГИЕ ПРАВИЛА:\n"
            "1. Используй только факты из раздела 'Факты для пересказа'. Не добавляй новые препараты, диагнозы, риски, дозировки, механизмы, противопоказания или выводы.\n"
            "2. Названия препаратов, генов, фенотипов и чисел переписывай точно как в фактах.\n"
            "3. Не связывай препарат с другими генами, если такая связь не написана в фактах.\n"
            "4. Не пиши, что пациенту 'показано', 'назначить', 'противопоказано', 'рекомендовано лечение'. Используй осторожные формулировки: "
            "'в таблице правил указана рекомендация', 'следует учитывать', 'может потребоваться клиническая оценка'.\n"
            "5. Не интерпретируй HLA как отсутствие или наличие противопоказаний. Для HLA можно сказать только ровно то, что написано в фактах.\n"
            "6. Если есть warnings, напиши, что часть вызовов имеет ограничения покрытия маркеров. Не пересказывай длинный список warnings.\n"
            "7. Нельзя использовать Markdown, списки, заголовки, нумерацию и таблицы.\n"
            "8. Не пиши служебные подписи. Сразу пиши готовый текст для отчета.\n"
            "9. Названия препаратов переписывай только точно как в фактах, без перевода, склонения и исправления.\n"
            "10. Ответ должен состоять ровно из двух абзацев, разделенных пустой строкой. В каждом абзаце 2-3 предложения.\n"
            "11. В конце второго абзаца дословно добавь: "
            "\"Данное ИИ-резюме носит рекомендательный характер, создано на базе искусственного интеллекта и не заменяет решение лечащего врача.\"\n"
            "Обязательно упомяни в тексте: ключевые измененные фенотипы, 2-4 препарата из фактов и HLA-сводку."
        )
        fact_sheet = self._build_fact_sheet(patient_payload)
        request_body = {
            "model": self.model,
            "messages": [
                {"role": "system", "content": system_prompt},
                {
                    "role": "user",
                    "content": "Факты для пересказа:\n" + fact_sheet,
                },
            ],
            "stream": False,
            "options": {
                "temperature": 0,
                "num_predict": 260,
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
        hla_ok = sum(1 for h in hla_results if h.status == "OK")
        hla_low = sum(1 for h in hla_results if h.status == "LOW_CONFIDENCE")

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
            "hla_summary": {
                "ok": hla_ok,
                "low_confidence": hla_low,
                "available": bool(hla_results),
            },
            "warnings": warnings[:5],
        }

    @staticmethod
    def _build_fact_sheet(patient_payload: dict) -> str:
        diplotypes = patient_payload.get("diplotypes", [])
        altered = [
            f'{item["gene"]}: {item["phenotype"]} ({item["diplotype"]})'
            for item in diplotypes
            if item.get("phenotype") and item.get("phenotype") not in {"NM", "Unknown", "N/A"}
        ]
        if not altered:
            altered_text = "выраженных отклонений метаболического статуса по приоритетным PGx-генам не выделено"
        else:
            altered_text = "; ".join(altered[:4])

        rec_lines = []
        for rec in patient_payload.get("recommendations", [])[:4]:
            rec_lines.append(
                f'- {rec["drug"]}: связь {rec["gene"]}, фенотип {rec["phenotype"]}; '
                f'в таблице правил указана рекомендация: {rec["recommendation"]}'
            )
        rec_text = "\n".join(rec_lines) if rec_lines else "- значимых лекарственных рекомендаций в переданных данных нет"

        hla_summary = patient_payload.get("hla_summary", {})
        if hla_summary.get("available"):
            ok = hla_summary.get("ok", 0)
            low = hla_summary.get("low_confidence", 0)
            hla_text = f"HLA-профиль рассчитан методом HIBAG: {ok} локус(ов) OK"
            if low:
                hla_text += f", {low} LOW_CONFIDENCE"
            hla_text += "."
        else:
            hla_text = "HLA-профиль не рассчитывался или недоступен для этого образца."

        warning_text = (
            "Часть вызовов имеет ограничения покрытия маркеров."
            if patient_payload.get("warnings")
            else "Дополнительные ограничения интерпретации в переданных данных не указаны."
        )

        return "\n".join(
            [
                f"Ключевые измененные фенотипы: {altered_text}.",
                "Наиболее важные лекарственные рекомендации:",
                rec_text,
                hla_text,
                warning_text,
            ]
        )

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
        disclaimer = "Данное ИИ-резюме носит рекомендательный характер, создано на базе искусственного интеллекта и не заменяет решение лечащего врача."
        if any("искусственного интеллекта" in paragraph for paragraph in paragraphs):
            return paragraphs

        if not paragraphs:
            return [disclaimer]

        paragraphs[-1] = paragraphs[-1].rstrip() + " " + disclaimer
        return paragraphs

    @staticmethod
    def _is_summary_acceptable(paragraphs: List[str], recommendations: List[Recommendation]) -> bool:
        text = "\n".join(paragraphs).strip()
        lowered = text.lower()

        forbidden_fragments = [
            "абзац 1",
            "абзац 2",
            "первый абзац",
            "второй абзац",
            "противопоказан",
            "противопоказано",
            "противопоказания",
            "диагноз",
            "диагностирован",
            "пациенту рекомендуется",
            "пациенту рекомендовано",
            "назначить",
        ]
        if any(fragment in lowered for fragment in forbidden_fragments):
            return False

        if "hla" not in lowered:
            return False

        allowed_drugs = {
            str(rec.drug).strip().lower()
            for rec in recommendations
            if rec.drug and rec.drug != "All Linked Drugs"
        }
        allowed_drugs.update({"препарат", "препарата", "препаратов"})

        suspicious_drug_fragments = [
            "сертра",
            "сертаз",
            "сертралин",
            "сертралин",
            "сертазин",
            "сертазол",
            "такролимус",
            "клопидогрел",
            "вориконазол",
            "эфавиренз",
        ]
        for fragment in suspicious_drug_fragments:
            if fragment in lowered and not any(fragment in drug for drug in allowed_drugs):
                return False

        mentioned_drugs = sum(1 for drug in allowed_drugs if drug and drug in lowered)
        if allowed_drugs and mentioned_drugs == 0:
            return False

        return True

    def _cache_path(self, sample_id: str) -> Optional[str]:
        if not self.cache_dir:
            return None
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample_id)
        return os.path.join(self.cache_dir, f"{safe_name}.{self.PROMPT_VERSION}.txt")

    @staticmethod
    def _read_cached(path: str) -> List[str]:
        with open(path, "r", encoding="utf-8") as f:
            return [line.strip() for line in f if line.strip()]
