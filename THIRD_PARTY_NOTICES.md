# Third-party components and data

GeNOME Pharma PGx Pipeline contains integration code for several external tools and datasets. Unless explicitly stated otherwise, those tools, models, and datasets are not included in this repository and remain subject to their own licenses and terms.

## Stargazer

The repository contains only the optional Python wrapper in `pgx_pipeline/external/stargazer_runner.py` and setup instructions.

The Stargazer distribution itself is not included. Its University of Washington license permits non-profit academic research use but states that distribution of the software is not permitted. Each user must obtain Stargazer directly from the official project website and accept its license:

- https://stargazer.gs.washington.edu/stargazerweb/res/form.html

## HIBAG

HIBAG is an external R/Bioconductor package used for optional HLA imputation:

- https://bioconductor.org/packages/HIBAG/

HIBAG model files (`.RData`) are not bundled. Download models from their original source and verify the applicable terms before use or redistribution.

## Ollama and Qwen

Ollama is used as an optional local inference runtime. The language model is downloaded separately by the user.

- https://ollama.com/
- https://ollama.com/library/qwen2.5

Model licenses and acceptable-use terms remain applicable independently of this repository.

## PLINK 2 and HTSlib/tabix

PLINK 2 and tabix may be used to prepare optional HLA input files. They are not bundled:

- https://www.cog-genomics.org/plink/2.0/
- https://www.htslib.org/

## 1000 Genomes / IGSR

Public 1000 Genomes or IGSR data may be used for educational tests and reference panels. Large VCF files are not bundled. Users are responsible for following the relevant data-use and citation requirements:

- https://www.internationalgenome.org/

## Clinical knowledge sources

The TSV rule tables are educational configuration data. Before clinical or research use, verify every rule against current authoritative sources such as CPIC, PharmGKB, DPWG, PharmVar, and primary literature.
