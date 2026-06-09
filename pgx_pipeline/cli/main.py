import os
import argparse
import pandas as pd

from pgx_pipeline import __version__
from pgx_pipeline.io.variant_resolver import build_variant_reference_from_api
from pgx_pipeline.io.vcf_reader import VCFReader, build_pgx_variants_from_vcf
from pgx_pipeline.calling.allele_caller import AlleleCaller
from pgx_pipeline.calling.phenotype_engine import PhenotypeEngine
from pgx_pipeline.rules.recommendation_engine import RecommendationEngine
from pgx_pipeline.reporting.html_reporter import HTMLReporter
from pgx_pipeline.reporting.llm_summary import LLMSummaryGenerator
from pgx_pipeline.hla.hibag_runner import run_hibag
from pgx_pipeline.external.stargazer_runner import run_stargazer_crosscheck


def load_target_variants(variants_tsv_path: str) -> dict:
    if not os.path.exists(variants_tsv_path):
        raise FileNotFoundError(f"Файл целевых координат не найден: {variants_tsv_path}")

    df = pd.read_csv(variants_tsv_path, sep="\t")

    required = {"chrom", "pos", "gene", "marker_id", "ref", "alt"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"В pgx_variants.tsv отсутствуют колонки: {sorted(missing)}")

    target_coords = {}

    for _, row in df.iterrows():
        chrom = str(row["chrom"]).strip()
        pos = str(row["pos"]).strip()

        info = {
            "gene": str(row["gene"]).strip(),
            "marker_id": str(row["marker_id"]).strip(),
            "ref": str(row["ref"]).strip(),
            "alt": str(row["alt"]).strip(),
            "marker_type": str(row.get("marker_type", "SNP")).strip(),
        }

        # Храним оба варианта написания хромосомы: chr10 и 10
        chrom_no_chr = chrom.replace("chr", "")
        target_coords[(chrom, pos)] = info
        target_coords[(chrom_no_chr, pos)] = info
        target_coords[(f"chr{chrom_no_chr}", pos)] = info

    return target_coords


def write_tsv(path: str, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pd.DataFrame([getattr(x, "__dict__", x) for x in rows]).to_csv(path, sep="\t", index=False)


def is_nonempty_file(path: str) -> bool:
    return os.path.exists(path) and os.path.getsize(path) > 0


def main():
    parser = argparse.ArgumentParser(description="TSV-driven PGx Pipeline")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

    parser.add_argument("--vcf", required=True, help="Путь к VCF / VCF.GZ")
    parser.add_argument("--config_dir", required=True, help="Папка со всеми TSV файлами")
    parser.add_argument("--out_dir", default="./output", help="Выходная папка")

    parser.add_argument(
        "--resolve_variants_api",
        action="store_true",
        help="Создать/обновить variant_reference.tsv через NCBI API"
    )

    parser.add_argument(
        "--rebuild_pgx_variants",
        action="store_true",
        help="Автоматически пересобрать pgx_variants.generated.tsv"
    )

    parser.add_argument(
        "--run_hla_hibag",
        action="store_true",
        help="Запустить optional HLA-imputation step через HIBAG"
    )

    parser.add_argument(
        "--hla_plink_prefix",
        default=None,
        help="PLINK binary prefix для HIBAG (.bed/.bim/.fam без расширения)"
    )

    parser.add_argument(
        "--hibag_model",
        default=None,
        help="Путь к HIBAG RData model/model list"
    )

    parser.add_argument(
        "--rscript",
        default="Rscript",
        help="Путь к Rscript для запуска HIBAG"
    )

    parser.add_argument(
        "--hla_min_mhc_variants",
        type=int,
        default=100,
        help="Минимум вариантов в MHC-регионе для попытки HIBAG"
    )

    parser.add_argument(
        "--llm_summary",
        action="store_true",
        help="Сгенерировать краткое LLM-резюме в начале HTML-отчета через локальную Ollama"
    )

    parser.add_argument(
        "--llm_model",
        default="qwen2.5:3b",
        help="Ollama model для LLM-резюме"
    )

    parser.add_argument(
        "--llm_endpoint",
        default="http://localhost:11434/api/chat",
        help="Ollama chat endpoint"
    )

    parser.add_argument(
        "--llm_timeout",
        type=int,
        default=240,
        help="Таймаут ожидания ответа Ollama в секундах"
    )

    parser.add_argument(
        "--run_stargazer",
        action="store_true",
        help="Запустить optional Stargazer cross-check для сверки звездных аллелей"
    )

    parser.add_argument(
        "--stargazer_bin",
        default="stargazer",
        help="Путь к Stargazer executable или имя команды в PATH"
    )

    parser.add_argument(
        "--stargazer_genes",
        default=None,
        help="Список генов для Stargazer через запятую; по умолчанию гены из diplotype_calls"
    )

    parser.add_argument(
        "--stargazer_genome_build",
        default="hg19",
        help="Genome build для Stargazer: обычно hg19 или hg38"
    )

    parser.add_argument(
        "--stargazer_data_type",
        default="wgs",
        choices=["wgs", "ts", "chip"],
        help="Тип входных данных Stargazer: wgs, ts или chip"
    )

    parser.add_argument(
        "--stargazer_use_wsl",
        action="store_true",
        help="Запустить Stargazer через WSL: wsl python3 <stargazer_bin>"
    )

    args = parser.parse_args()

    config_dir = os.path.abspath(os.path.normpath(args.config_dir))
    out_dir = os.path.abspath(os.path.normpath(args.out_dir))
    reports_out_dir = os.path.join(out_dir, "reports")

    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(reports_out_dir, exist_ok=True)

    variant_reference_tsv = os.path.join(config_dir, "variant_reference.tsv")
    default_variants_tsv = os.path.join(config_dir, "pgx_variants.tsv")
    generated_variants_tsv = os.path.join(config_dir, "pgx_variants.generated.tsv")

    # 0A. Optional API step:
    # Создаём локальный справочник rsID -> hg38 координаты.
    # Важно: сам анализ должен уметь использовать этот файл в vcf_reader.py.
    if args.resolve_variants_api:
        print("[0A] Building variant_reference.tsv from NCBI API...")
        build_variant_reference_from_api(
            config_dir=config_dir,
            output_path=variant_reference_tsv
        )

    # По умолчанию используем обычный pgx_variants.tsv.
    # Если пересборка прошла успешно и generated-файл не пустой, используем его.
    variants_tsv = default_variants_tsv

    if args.rebuild_pgx_variants:
        print("[0B] Rebuilding pgx_variants.generated.tsv from VCF...")

        build_pgx_variants_from_vcf(
            vcf_path=args.vcf,
            rules_dir=config_dir,
            output_path=generated_variants_tsv
        )

        if is_nonempty_file(generated_variants_tsv):
            variants_tsv = generated_variants_tsv
            print(f"[0B] Using generated target variants: {generated_variants_tsv}")
        else:
            print(
                "[0B WARNING] pgx_variants.generated.tsv пустой. "
                "Использую существующий config/pgx_variants.tsv."
            )

    if not os.path.exists(variants_tsv):
        raise FileNotFoundError(
            f"Не найден файл целевых вариантов: {variants_tsv}\n"
            "Создайте config/pgx_variants.tsv или доработайте генератор "
            "pgx_variants.generated.tsv через variant_reference.tsv."
        )

    star_alleles_tsv = os.path.join(config_dir, "star_alleles.tsv")
    rules_star_tsv = os.path.join(config_dir, "rulesstar_alleles.tsv")
    templates_dir = os.path.join(config_dir, "templates")

    print("[1/5] Экстракция маркеров...")
    target_coords = load_target_variants(variants_tsv)

    vcf_reader = VCFReader(args.vcf)
    variant_calls = vcf_reader.fetch_targeted_variants(target_coords)

    print(f"      Найдено variant calls: {len(variant_calls)}")
    write_tsv(os.path.join(out_dir, "variant_calls.tsv"), variant_calls)

    print("[2/5] Вызов звездных аллелей из star_alleles.tsv...")
    allele_caller = AlleleCaller(star_alleles_tsv)
    diplotype_calls = allele_caller.call_diplotypes(variant_calls)

    print("[3/5] Определение фенотипов из rulesstar_alleles.tsv...")
    phenotype_engine = PhenotypeEngine(rules_star_tsv)
    diplotype_calls = phenotype_engine.assign_phenotypes(diplotype_calls)

    write_tsv(os.path.join(out_dir, "diplotype_calls.tsv"), diplotype_calls)

    print("[4/5] Подбор рекомендаций из таблиц правил...")
    recommendation_engine = RecommendationEngine(config_dir)
    recommendations = recommendation_engine.generate_recommendations(
        diplotype_calls,
        variant_calls=variant_calls
    )

    write_tsv(os.path.join(out_dir, "recommendations.tsv"), recommendations)

    stargazer_results = []
    if args.run_stargazer:
        print("[Stargazer] Optional star allele cross-check...")
        stargazer_genes = (
            [gene.strip() for gene in args.stargazer_genes.split(",") if gene.strip()]
            if args.stargazer_genes
            else None
        )
        stargazer_results = run_stargazer_crosscheck(
            vcf_path=args.vcf,
            out_dir=out_dir,
            diplotype_calls=diplotype_calls,
            stargazer_bin=args.stargazer_bin,
            genes=stargazer_genes,
            genome_build=args.stargazer_genome_build,
            data_type=args.stargazer_data_type,
            use_wsl=args.stargazer_use_wsl,
        )

    print("[5/5] Генерация HTML через Jinja2...")
    hla_results = []
    if args.run_hla_hibag:
        print("[HLA] Optional HIBAG step...")
        hla_results = run_hibag(
            vcf_path=args.vcf,
            out_dir=out_dir,
            plink_prefix=args.hla_plink_prefix,
            model_path=args.hibag_model,
            rscript_path=args.rscript,
            min_mhc_variants=args.hla_min_mhc_variants,
        )

    llm_summary_generator = None
    if args.llm_summary:
        llm_summary_generator = LLMSummaryGenerator(
            model=args.llm_model,
            endpoint=args.llm_endpoint,
            cache_dir=os.path.join(out_dir, "llm_summaries_ollama"),
            timeout=args.llm_timeout,
        )

    reporter = HTMLReporter(templates_dir, llm_summary_generator=llm_summary_generator)
    reporter.generate_reports(
        diplotype_calls,
        recommendations,
        reports_out_dir,
        hla_results=hla_results,
        stargazer_results=stargazer_results,
    )

    print("Пайплайн успешно завершил работу!")


if __name__ == "__main__":
    main()
