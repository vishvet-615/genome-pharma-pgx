import csv
import gzip
import os
import shutil
import subprocess
from dataclasses import dataclass
from typing import List, Optional


MHC_CHROM = "6"
MHC_START = 25_000_000
MHC_END = 35_000_000


@dataclass
class HLAResult:
    sample: str
    locus: str
    allele1: str
    allele2: str
    posterior_probability: str
    status: str
    note: str


def count_mhc_variants(vcf_path: str, start: int = MHC_START, end: int = MHC_END) -> int:
    opener = gzip.open if _is_gzip_file(vcf_path) else open
    count = 0

    with opener(vcf_path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue

            parts = line.split("\t", 3)
            if len(parts) < 2:
                continue

            chrom = parts[0].replace("chr", "")
            if chrom != MHC_CHROM:
                continue

            try:
                pos = int(parts[1])
            except ValueError:
                continue

            if start <= pos <= end:
                count += 1

    return count


def run_hibag(
    vcf_path: str,
    out_dir: str,
    plink_prefix: Optional[str] = None,
    model_path: Optional[str] = None,
    rscript_path: str = "Rscript",
    assembly: str = "hg19",
    min_mhc_variants: int = 100,
) -> List[HLAResult]:
    os.makedirs(out_dir, exist_ok=True)
    output_path = os.path.join(out_dir, "hla_calls.tsv")

    if not plink_prefix:
        mhc_count = count_mhc_variants(vcf_path)
        if mhc_count < min_mhc_variants:
            result = HLAResult(
                sample="ALL",
                locus="HLA",
                allele1="",
                allele2="",
                posterior_probability="",
                status="SKIPPED",
                note=(
                    f"Недостаточно вариантов в MHC-регионе chr6:{MHC_START}-{MHC_END}: "
                    f"{mhc_count}; минимум для HIBAG-step: {min_mhc_variants}."
                ),
            )
            write_hla_results(output_path, [result])
            return [result]

        result = HLAResult(
            sample="ALL",
            locus="HLA",
            allele1="",
            allele2="",
            posterior_probability="",
            status="SKIPPED",
            note="Для HIBAG нужен PLINK binary prefix (.bed/.bim/.fam): укажите --hla_plink_prefix.",
        )
        write_hla_results(output_path, [result])
        return [result]

    missing_plink = [
        f"{plink_prefix}.{ext}"
        for ext in ("bed", "bim", "fam")
        if not os.path.exists(f"{plink_prefix}.{ext}")
    ]
    if missing_plink:
        result = HLAResult(
            sample="ALL",
            locus="HLA",
            allele1="",
            allele2="",
            posterior_probability="",
            status="ERROR",
            note=f"Не найдены PLINK-файлы для HIBAG: {', '.join(missing_plink)}.",
        )
        write_hla_results(output_path, [result])
        return [result]

    if not model_path or not os.path.exists(model_path):
        result = HLAResult(
            sample="ALL",
            locus="HLA",
            allele1="",
            allele2="",
            posterior_probability="",
            status="SKIPPED",
            note="Для HIBAG нужна RData-модель/ModelList: укажите --hibag_model.",
        )
        write_hla_results(output_path, [result])
        return [result]

    resolved_rscript = shutil.which(rscript_path) or (rscript_path if os.path.exists(rscript_path) else None)
    if not resolved_rscript:
        result = HLAResult(
            sample="ALL",
            locus="HLA",
            allele1="",
            allele2="",
            posterior_probability="",
            status="SKIPPED",
            note="Rscript не найден. Установите R + Bioconductor HIBAG или укажите --rscript.",
        )
        write_hla_results(output_path, [result])
        return [result]

    script_path = os.path.join(out_dir, "run_hibag.R")
    _write_hibag_r_script(script_path)

    cmd = [
        resolved_rscript,
        script_path,
        f"{plink_prefix}.bed",
        f"{plink_prefix}.bim",
        f"{plink_prefix}.fam",
        model_path,
        output_path,
        assembly,
    ]

    completed = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if completed.returncode != 0:
        result = HLAResult(
            sample="ALL",
            locus="HLA",
            allele1="",
            allele2="",
            posterior_probability="",
            status="ERROR",
            note=f"HIBAG завершился с ошибкой: {completed.stderr.strip() or completed.stdout.strip()}",
        )
        write_hla_results(output_path, [result])
        return [result]

    results = read_hla_results(output_path)
    write_hla_results(output_path, results)
    return results


def write_hla_results(path: str, rows: List[HLAResult]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            delimiter="\t",
            fieldnames=[
                "sample",
                "locus",
                "allele1",
                "allele2",
                "posterior_probability",
                "status",
                "note",
            ],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row.__dict__)


def read_hla_results(path: str) -> List[HLAResult]:
    with open(path, "r", encoding="utf-8", newline="") as f:
        rows = []
        for row in csv.DictReader(f, delimiter="\t"):
            result = HLAResult(**row)
            try:
                probability = float(result.posterior_probability)
            except (TypeError, ValueError):
                probability = None

            if result.status == "OK" and probability is not None and probability < 0.5:
                result.status = "LOW_CONFIDENCE"
                result.note = (
                    f"{result.note}; posterior probability ниже 0.5, "
                    "интерпретировать осторожно"
                )

            rows.append(result)
        return rows


def _is_gzip_file(path: str) -> bool:
    with open(path, "rb") as f:
        return f.read(2) == b"\x1f\x8b"


def _write_hibag_r_script(path: str) -> None:
    script = r'''
args <- commandArgs(trailingOnly=TRUE)
bed.fn <- args[[1]]
bim.fn <- args[[2]]
fam.fn <- args[[3]]
model.fn <- args[[4]]
out.fn <- args[[5]]
assembly <- args[[6]]

suppressPackageStartupMessages(library(HIBAG))

loaded.name <- load(model.fn)
model.obj <- get(loaded.name[[1]])
if (inherits(model.obj, "hlaAttrBagClass")) {
    model.list <- list(model.obj)
    names(model.list) <- model.obj$hla.id
} else {
    model.list <- model.obj
}

geno <- hlaBED2Geno(bed.fn=bed.fn, fam.fn=fam.fn, bim.fn=bim.fn, assembly=assembly)

rows <- list()
for (locus in names(model.list)) {
    model <- hlaModelFromObj(model.list[[locus]])
    pred <- hlaPredict(model, geno, type="response+prob")
    value <- pred$value

    sample.col <- grep("sample", names(value), ignore.case=TRUE, value=TRUE)[1]
    allele.cols <- grep("allele|hla", names(value), ignore.case=TRUE, value=TRUE)
    allele.cols <- allele.cols[allele.cols != sample.col]
    prob.col <- grep("^prob$", names(value), ignore.case=TRUE, value=TRUE)[1]

    for (i in seq_len(nrow(value))) {
        sample.id <- as.character(value[i, sample.col])
        allele1 <- if (length(allele.cols) >= 1) as.character(value[i, allele.cols[1]]) else ""
        allele2 <- if (length(allele.cols) >= 2) as.character(value[i, allele.cols[2]]) else ""
        prob <- if (!is.na(prob.col)) as.character(value[i, prob.col]) else ""
        rows[[length(rows)+1]] <- data.frame(
            sample=sample.id,
            locus=paste0("HLA-", locus),
            allele1=allele1,
            allele2=allele2,
            posterior_probability=prob,
            status="OK",
            note="HIBAG imputation",
            stringsAsFactors=FALSE
        )
    }
}

out <- do.call(rbind, rows)
write.table(out, file=out.fn, sep="\t", quote=FALSE, row.names=FALSE)
'''
    with open(path, "w", encoding="utf-8") as f:
        f.write(script.lstrip())
