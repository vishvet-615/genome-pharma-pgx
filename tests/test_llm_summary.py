from pgx_pipeline.models.recommendation import Recommendation
from pgx_pipeline.reporting.llm_summary import LLMSummaryGenerator


def _recommendation(drug: str = "clopidogrel") -> Recommendation:
    return Recommendation(
        sample="S1",
        drug=drug,
        gene="CYP2C19",
        phenotype="IM",
        effect="example effect",
        recommendation="example recommendation",
        evidence_level="A",
    )


def test_rejects_unsafe_clinical_language():
    paragraphs = [
        "Пациенту рекомендуется назначить clopidogrel.",
        "HLA-профиль рассчитан.",
    ]

    assert not LLMSummaryGenerator._is_summary_acceptable(
        paragraphs,
        [_recommendation()],
    )


def test_accepts_constrained_summary():
    paragraphs = [
        "Для CYP2C19 рассчитан фенотип IM; в таблице правил присутствует запись для clopidogrel.",
        "HLA-профиль рассчитан, а результат следует оценивать вместе с таблицами отчета.",
    ]

    assert LLMSummaryGenerator._is_summary_acceptable(
        paragraphs,
        [_recommendation()],
    )


def test_disclaimer_explicitly_mentions_ai():
    result = LLMSummaryGenerator._ensure_disclaimer(["Краткое резюме."])

    assert "создано на базе искусственного интеллекта" in result[-1]


def test_failed_local_model_uses_clean_fallback():
    class FailingGenerator(LLMSummaryGenerator):
        def _call_ollama(self, patient_payload):
            raise TimeoutError("test timeout")

    generator = FailingGenerator()
    fallback = ["Детерминированное резюме."]

    result = generator.generate(
        sample_id="S1",
        diplotypes=[],
        recommendations=[],
        hla_results=[],
        warnings=[],
        fallback_summary=fallback,
    )

    assert "test timeout" not in " ".join(result)
    assert "искусственного интеллекта" in result[-1]
