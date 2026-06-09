# GeNOME Pharma PGx Pipeline

[![Python checks](https://github.com/vishvet-615/genome-pharma-pgx/actions/workflows/python-tests.yml/badge.svg)](https://github.com/vishvet-615/genome-pharma-pgx/actions/workflows/python-tests.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-3776AB)](https://www.python.org/)
[![License: PolyForm Noncommercial](https://img.shields.io/badge/license-PolyForm%20Noncommercial-blue)](LICENSE)

GeNOME Pharma PGx Pipeline - учебно-исследовательский прототип, который преобразует генотипы из VCF-файла в человекочитаемые фармакогенетические HTML-отчеты.

Пайплайн извлекает заданные PGx-варианты, учитывает фазированные гаплотипы, определяет звездные аллели и диплотипы по таблицам правил, назначает расчетные фенотипы, подбирает лекарственные рекомендации и создает отдельный отчет для каждого образца. Дополнительные модули позволяют выполнять HLA-imputation через HIBAG, внешнюю сверку звездных аллелей через Stargazer и локальное ИИ-резюме через Ollama.

Проект не является медицинским изделием. Полученные результаты не являются диагнозом, назначением, противопоказанием или заменой лабораторной валидации и решения врача.

## Текущая версия

Версия: `0.2.0`

В текущую версию входят:

- PGx-правила в редактируемых TSV-файлах;
- phase-aware интерпретация диплотипов;
- техническая оценка уверенности вызова и предупреждения о неполном покрытии;
- расчетные фенотипы и таблицы лекарственных рекомендаций;
- опциональный HLA-анализ через HIBAG;
- опциональная сверка со Stargazer;
- опциональное локальное резюме Ollama/Qwen с программной проверкой;
- явный медицинский и ИИ-дисклеймер;
- установка как Python-пакета и команда `genome-pharma-pgx`;
- тесты и GitHub Actions для Python 3.10-3.12;
- небольшие демонстрационные HTML-отчеты.

История изменений находится в [CHANGELOG.md](CHANGELOG.md).

## Задача проекта

Фармакогенетика изучает, как генетические варианты могут влиять на метаболизм, транспорт, эффективность и безопасность лекарственных препаратов. Обычный VCF содержит генотипы, но не содержит готовых клинических понятий: звездных аллелей, диплотипов, фенотипов метаболизма и рекомендаций.

Проект демонстрирует следующий путь:

```mermaid
flowchart LR
    A["VCF / VCF.GZ"] --> B["Целевые PGx-варианты"]
    B --> C["Фазированные гаплотипы"]
    C --> D["Звездные аллели и диплотипы"]
    D --> E["Расчетные фенотипы"]
    E --> F["Рекомендации по правилам"]
    F --> G["HTML-отчет"]
    H["PLINK-данные MHC"] --> I["HIBAG HLA-imputation"]
    I --> G
    J["Локальный Stargazer"] --> K["Внешняя сверка"]
    K --> G
    L["Локальная Ollama"] --> M["Защищенное ИИ-резюме"]
    M --> G
```

## Важные научные ограничения

### Проект не выполняет фазирование VCF

Пайплайн умеет использовать фазированные генотипы `0|1` и `1|0`, но сам не запускает SHAPEIT, Beagle, Eagle или другой phasing engine.

Если во входном VCF записано `0/1`, программа знает состав генотипа, но не всегда может определить, на какой копии хромосомы находятся разные варианты. Для надежной интерпретации многомаркерных гаплотипов исходные данные следует заранее фазировать специализированной программой с подходящей референсной панелью.

### Проект не исследует все гены человека

Область анализа определяется содержимым `config/*.tsv`.

Сейчас:

- координаты вариантов заданы для `ABCG2`, `CFTR`, `CYP2B6`, `CYP2C19`, `CYP2C9`, `CYP2D6`, `CYP3A5`, `CYP4F2`, `NAT2`, `SLCO1B1`, `VKORC1`;
- определения звездных аллелей присутствуют для `CYP2B6`, `CYP2C19`, `CYP2C9`, `CYP2D6`, `CYP3A5`, `CYP4F2`, `NAT2`, `SLCO1B1`;
- наиболее полно продемонстрирован текущий путь «диплотип → фенотип → отчет» для `CYP2B6`, `CYP2C19`, `CYP2C9`, `CYP3A5`, `SLCO1B1`.

Наличие гена в конфиге не означает полное клиническое покрытие. Редкие аллели, CNV, структурные варианты и гибридные гены могут требовать отдельных callers и исходных данных секвенирования.

### CYP2D6 остается сложным локусом

Внутренний TSV-caller нельзя считать полноценным CYP2D6-решением. Для надежной интерпретации могут потребоваться read depth, CNV, определение структурных вариантов, гибридных генов и специализированные инструменты.

### Уровни доказательности задаются конфигами

Отчет поддерживает уровни `A`, `B`, `C`, `D` из столбца `evidence_level` или `cpic_level`.

Для обратной совместимости старые строки без такого столбца получают `A` по умолчанию. Это техническое поведение программы, а не доказательство того, что каждая встроенная рекомендация независимо проверена как CPIC level A.

Перед исследовательским или практическим применением правила необходимо сверить с актуальными CPIC, PharmGKB, DPWG, PharmVar и первичной литературой.

## Этапы работы

1. `VCFReader` читает VCF или gzip-сжатый VCF.
2. `pgx_variants.tsv` задает целевые координаты.
3. `AlleleCaller` сопоставляет фазированные маркеры с `star_alleles.tsv`.
4. `PhenotypeEngine` переводит диплотипы в расчетные фенотипы.
5. `RecommendationEngine` применяет single-gene, SNP и комбинированные правила.
6. Опционально Stargazer выполняет внешнюю сверку.
7. Опционально HIBAG выполняет HLA-imputation по подготовленным PLINK-данным.
8. Опционально локальная Ollama формирует ограниченное ИИ-резюме.
9. `HTMLReporter` создает отдельный HTML для каждого sample.

Подробная документация:

- [docs/PROJECT_IDEA.md](docs/PROJECT_IDEA.md) - теория и идея проекта;
- [docs/METHODS_AND_TOOLS.md](docs/METHODS_AND_TOOLS.md) - методы, библиотеки и внешние утилиты;
- [docs/STARGAZER_SETUP.md](docs/STARGAZER_SETUP.md) - подключение Stargazer;
- [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) - сторонние программы, модели и данные.

## Структура репозитория

```text
genome-pharma-pgx/
|-- .github/workflows/          # Проверки GitHub Actions
|-- config/
|   |-- hibag_models/           # Только памятка; модели не включены
|   |-- templates/              # HTML-шаблон Jinja2
|   |-- pgx_variants.tsv
|   |-- star_alleles.tsv
|   |-- rulesstar_alleles.tsv
|   |-- rulessnp_rules.tsv
|   |-- rules_comb_star_alleles.tsv
|   `-- rules_comb_star_alleles_snp.tsv
|-- docs/                       # Теория и техническая документация
|-- examples/                   # Маленькие демонстрационные отчеты
|-- pgx_pipeline/
|   |-- calling/                # Звездные аллели и фенотипы
|   |-- cli/                    # Командная строка
|   |-- external/               # Wrapper Stargazer
|   |-- hla/                    # Интеграция HIBAG
|   |-- io/                     # Чтение VCF и справочники
|   |-- models/                 # Модели данных
|   |-- reporting/              # HTML и LLM-резюме
|   `-- rules/                  # Подбор рекомендаций
|-- tests/
|-- pyproject.toml
|-- requirements.txt
|-- LICENSE
`-- README.md
```

## Что намеренно не включено

В репозиторий не входят:

- приватные или пациентские геномные данные;
- крупные VCF, BCF, BAM, CRAM, BED, BIM, FAM;
- индексы tabix и другие геномные индексы;
- HIBAG-модели `.RData`;
- веса моделей Ollama;
- дистрибутив Stargazer;
- виртуальное окружение и папки результатов.

Их следует хранить в отдельной runtime-папке:

```text
workspace/
|-- genome-pharma-pgx/          # Git-репозиторий
`-- genome-pharma-runtime/
    |-- data/
    |-- models/
    |-- tools/
    `-- results/
```

## Требования

### Основной PGx-анализ

- Python 3.10 или новее;
- `pandas`;
- `jinja2`;
- VCF или VCF.GZ;
- конфиги из `config/`.

### HLA/HIBAG

- R;
- Bioconductor-пакет `HIBAG`;
- совместимая модель `.RData`;
- подготовленные `.bed`, `.bim`, `.fam`;
- PLINK 2 и tabix полезны при подготовке данных.

### Локальное ИИ-резюме

- Ollama;
- локально загруженная модель, протестировано с `qwen2.5:3b`;
- достаточный объем диска и оперативной памяти.

### Stargazer

- отдельно полученная копия Stargazer;
- на Windows рекомендуется WSL/Linux;
- зависимости Stargazer, включая `pysam`, NumPy, pandas, SciPy, Matplotlib;
- для сложных локусов могут потребоваться BAM/CRAM и GDF/read-depth.

## Установка

Клонирование:

```powershell
git clone https://github.com/vishvet-615/genome-pharma-pgx.git
cd genome-pharma-pgx
```

Создание виртуального окружения:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
```

Установка проекта:

```powershell
.\.venv\Scripts\python.exe -m pip install -e .
```

Проверка:

```powershell
.\.venv\Scripts\genome-pharma-pgx.exe --version
.\.venv\Scripts\genome-pharma-pgx.exe --help
```

Альтернативный запуск:

```powershell
.\.venv\Scripts\python.exe -m pgx_pipeline.cli.main --help
```

## Минимальный запуск

```powershell
$runtime = Resolve-Path ..\genome-pharma-runtime

.\.venv\Scripts\genome-pharma-pgx.exe `
  --vcf "$runtime\data\input.vcf.gz" `
  --config_dir .\config `
  --out_dir "$runtime\results\pgx_basic"
```

HTML-отчеты появятся в:

```text
genome-pharma-runtime\results\pgx_basic\reports
```

## Локальное ИИ-резюме через Ollama

Установите Ollama отдельно и загрузите модель:

```powershell
ollama pull qwen2.5:3b
ollama list
```

Запуск:

```powershell
$runtime = Resolve-Path ..\genome-pharma-runtime

.\.venv\Scripts\genome-pharma-pgx.exe `
  --vcf "$runtime\data\input.vcf.gz" `
  --config_dir .\config `
  --out_dir "$runtime\results\pgx_ollama" `
  --llm_summary `
  --llm_model qwen2.5:3b `
  --llm_timeout 240
```

Модель получает не произвольный медицинский контекст, а ограниченный список фактов. Ответ проверяется на запрещенные формулировки и неожиданные названия препаратов. При таймауте или нарушении правил программа использует детерминированное rule-based резюме.

В каждом отчете с включенным ИИ-блоком присутствует фраза:

> Данное ИИ-резюме носит рекомендательный характер, создано на базе искусственного интеллекта и не заменяет решение лечащего врача.

По умолчанию Ollama работает локально через `http://localhost:11434/api/chat`; платный внешний API не нужен.

## HLA-imputation через HIBAG

В этой интеграции HIBAG получает подготовленный PLINK-набор. Передайте префикс без расширений `.bed`, `.bim`, `.fam`.

Используемый широкий MHC-интервал:

```text
chr6:25,000,000-35,000,000
```

Пример:

```powershell
$runtime = Resolve-Path ..\genome-pharma-runtime

.\.venv\Scripts\genome-pharma-pgx.exe `
  --vcf "$runtime\data\input.vcf.gz" `
  --config_dir .\config `
  --out_dir "$runtime\results\pgx_hla" `
  --run_hla_hibag `
  --hla_plink_prefix "$runtime\data\hla_input\project_mhc" `
  --hibag_model "$runtime\models\multiethnic_model.RData" `
  --rscript "C:\Program Files\R\R-4.5.3\bin\Rscript.exe"
```

Статусы HLA:

- `OK` - posterior probability не ниже внутреннего порога;
- `LOW_CONFIDENCE` - вероятность ниже порога;
- `SKIPPED` - необходимые условия отсутствуют;
- `ERROR` - HIBAG завершился с ошибкой.

Результат HIBAG является imputation, а не лабораторным HLA-typing.

## Подготовка MHC-региона

Пример tabix:

```bash
tabix -h chromosome6.vcf.gz 6:25000000-35000000 > project_mhc.vcf
```

Конвертация PLINK 2:

```powershell
plink2.exe `
  --vcf project_mhc.vcf `
  --make-bed `
  --out hla_input\project_mhc
```

Для реальных данных могут понадобиться нормализация, фильтрация samples, удаление дубликатов, обработка multiallelic-вариантов, проверка genome build и harmonization ID.

## Сверка со Stargazer

Stargazer используется как внешний cross-check, а не как замена внутреннего caller и не как абсолютная истина.

Дистрибутив Stargazer не включен: официальная лицензия University of Washington разрешает некоммерческое академическое использование, но прямо запрещает распространение программы. Каждый пользователь должен получить Stargazer из первоисточника:

https://stargazer.gs.washington.edu/stargazerweb/res/form.html

Пример WSL:

```powershell
$runtime = Resolve-Path ..\genome-pharma-runtime
$stargazer = "$runtime\tools\stargazer\stargazer"

.\.venv\Scripts\genome-pharma-pgx.exe `
  --vcf "$runtime\data\input.vcf.gz" `
  --config_dir .\config `
  --out_dir "$runtime\results\pgx_stargazer" `
  --run_stargazer `
  --stargazer_use_wsl `
  --stargazer_bin $stargazer `
  --stargazer_genome_build grc38 `
  --stargazer_data_type wgs `
  --stargazer_genes CYP3A5,CYP2C19,CYP2C9,CYP2B6,SLCO1B1
```

Статусы:

- `MATCH`;
- `MISMATCH`;
- `OUR_ONLY`;
- `STARGAZER_ONLY`;
- `STARGAZER_NO_CALL`;
- `NOT_RUN`;
- `NO_CALL`.

VCF-only режим может не разрешить CNV и структурные варианты. Подробности: [docs/STARGAZER_SETUP.md](docs/STARGAZER_SETUP.md).

## Полный опциональный запуск

```powershell
$runtime = Resolve-Path ..\genome-pharma-runtime
$stargazer = "$runtime\tools\stargazer\stargazer"

.\.venv\Scripts\genome-pharma-pgx.exe `
  --vcf "$runtime\data\input.vcf.gz" `
  --config_dir .\config `
  --out_dir "$runtime\results\full_run" `
  --run_hla_hibag `
  --hla_plink_prefix "$runtime\data\hla_input\project_mhc" `
  --hibag_model "$runtime\models\multiethnic_model.RData" `
  --rscript "C:\Program Files\R\R-4.5.3\bin\Rscript.exe" `
  --run_stargazer `
  --stargazer_use_wsl `
  --stargazer_bin $stargazer `
  --stargazer_genome_build grc38 `
  --stargazer_data_type wgs `
  --stargazer_genes CYP3A5,CYP2C19,CYP2C9,CYP2B6,SLCO1B1 `
  --llm_summary `
  --llm_model qwen2.5:3b `
  --llm_timeout 240
```

## Выходные файлы

| Файл | Назначение |
| --- | --- |
| `variant_calls.tsv` | Извлеченные целевые генотипы |
| `diplotype_calls.tsv` | Диплотипы, фенотипы, уверенность, warnings |
| `recommendations.tsv` | Рекомендации из таблиц правил |
| `stargazer_comparison.tsv` | Опциональная сверка callers |
| `hla_calls.tsv` | HLA-аллели, вероятность и статус |
| `run_hibag.R` | Сгенерированный R-скрипт |
| `llm_summaries_ollama/` | Кэш локальных резюме |
| `reports/*.html` | Отдельный отчет каждого sample |

## Секции отчета

Полный отчет может содержать:

1. защищенное ИИ-резюме или rule-based fallback;
2. PGx-диплотипы, фенотипы и уверенность;
3. сверку Stargazer;
4. профиль HLA/HIBAG;
5. лекарственные рекомендации;
6. ограничения интерпретации.

Демонстрационные файлы: [examples/reports](examples/reports).

## Конфигурация

| Файл | Назначение |
| --- | --- |
| `config/pgx_variants.tsv` | Координаты целевых вариантов |
| `config/star_alleles.tsv` | Маркерные определения звездных аллелей |
| `config/rulesstar_alleles.tsv` | Правила диплотипов, фенотипов и рекомендаций |
| `config/rulessnp_rules.tsv` | Single-SNP правила |
| `config/rules_comb_star_alleles.tsv` | Комбинированные star/star правила |
| `config/rules_comb_star_alleles_snp.tsv` | Комбинированные star/SNP правила |
| `config/templates/report_template.html` | Шаблон отчета |
| `config/hibag_models/README.md` | Памятка о HIBAG-моделях |

## Тестирование

```powershell
.\.venv\Scripts\python.exe -m pip install -e . pytest
.\.venv\Scripts\python.exe -m compileall pgx_pipeline
.\.venv\Scripts\python.exe -m pytest
.\.venv\Scripts\genome-pharma-pgx.exe --version
```

GitHub Actions выполняет проверки на Python 3.10, 3.11 и 3.12.

## Известные ограничения

- Это учебный прототип, а не валидированное клиническое ПО.
- Покрытие ограничено локальными TSV.
- Genome build и ориентация REF/ALT должны соответствовать VCF.
- Нефазированный VCF снижает надежность гаплотипной интерпретации.
- Отсутствующие маркеры приводят к неполному вызову.
- Внутренняя confidence - техническая оценка, а не клиническая вероятность.
- HLA является imputation.
- VCF-only Stargazer не заменяет анализ структурных вариантов.
- Маленькая LLM может пропускать факты, поэтому используется валидатор и fallback.
- Клинические рекомендации и определения аллелей меняются со временем.

## Защита данных

Не загружайте в публичный GitHub идентифицируемые VCF, приватные отчеты, таблицы соответствия sample/patient, API-ключи и другие чувствительные данные. Для демонстраций используйте обезличенные публичные или тестовые данные.

## Лицензия

Оригинальный код репозитория опубликован по [PolyForm Noncommercial License 1.0.0](LICENSE). Лицензия разрешает некоммерческие цели, включая личные исследования и использование образовательными и публичными исследовательскими организациями, при соблюдении полного текста условий.

Это source-available noncommercial license, а не OSI-approved open-source license.

Сторонние программы, модели и наборы данных сохраняют собственные лицензии: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Цитирование

Метаданные проекта находятся в [CITATION.cff](CITATION.cff). При публикации результатов также необходимо цитировать Stargazer, HIBAG, 1000 Genomes/IGSR и другие использованные внешние компоненты согласно их требованиям.

## Медицинский дисклеймер

Программа и создаваемые отчеты предназначены только для обучения и исследований. Они не являются медицинской рекомендацией и не должны самостоятельно использоваться для начала, отмены, выбора или дозирования терапии. Любая практическая интерпретация требует проверки специалистами по генетике, биоинформатике, лабораторной диагностике, фармакологии и медицине.
