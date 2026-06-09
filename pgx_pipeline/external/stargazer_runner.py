import csv
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from pgx_pipeline.models.diplotype import DiplotypeCall


@dataclass
class StargazerComparison:
    sample: str
    gene: str
    our_diplotype: str
    stargazer_diplotype: str
    stargazer_phenotype: str
    stargazer_status: str
    match_status: str
    note: str


def run_stargazer_crosscheck(
    vcf_path: str,
    out_dir: str,
    diplotype_calls: Sequence[DiplotypeCall],
    stargazer_bin: str = "stargazer",
    genes: Optional[Sequence[str]] = None,
    genome_build: str = "hg19",
    data_type: str = "wgs",
    use_wsl: bool = False,
    extra_args: Optional[Sequence[str]] = None,
) -> List[StargazerComparison]:
    os.makedirs(out_dir, exist_ok=True)
    output_path = os.path.join(out_dir, "stargazer_comparison.tsv")

    selected_genes = _select_genes(diplotype_calls, genes)
    stargazer_cmd = _resolve_stargazer_command(stargazer_bin, use_wsl=use_wsl)

    if not stargazer_cmd:
        rows = [
            StargazerComparison(
                sample="ALL",
                gene=",".join(selected_genes) or "ALL",
                our_diplotype="",
                stargazer_diplotype="",
                stargazer_phenotype="",
                stargazer_status="ERROR",
                match_status="NOT_RUN",
                note=(
                    "Stargazer executable not found. Install Stargazer locally and pass "
                    "--stargazer_bin if it is not available in PATH."
                ),
            )
        ]
        write_stargazer_comparison(output_path, rows)
        return rows

    our_calls = {
        (call.sample, call.gene): call.diplotype
        for call in diplotype_calls
        if not genes or call.gene in selected_genes
    }

    stargazer_calls = {}
    errors: List[StargazerComparison] = []
    failed_genes = set()
    for gene in selected_genes:
        gene_out_dir = os.path.join(out_dir, "stargazer", gene)
        os.makedirs(gene_out_dir, exist_ok=True)

        cmd_vcf_path = _to_wsl_path(vcf_path) if use_wsl else vcf_path
        cmd_gene_out_dir = _to_wsl_path(gene_out_dir) if use_wsl else gene_out_dir

        cmd = [
            *stargazer_cmd,
            "-a",
            genome_build,
            "-o",
            cmd_gene_out_dir,
            "-d",
            data_type,
            "-t",
            gene.lower(),
            "-i",
            cmd_vcf_path,
        ]
        if extra_args:
            cmd.extend(extra_args)

        completed = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if completed.returncode != 0:
            failed_genes.add(gene)
            errors.append(
                StargazerComparison(
                    sample="ALL",
                    gene=gene,
                    our_diplotype="",
                    stargazer_diplotype="",
                    stargazer_phenotype="",
                    stargazer_status="ERROR",
                    match_status="NOT_RUN",
                    note=completed.stderr.strip() or completed.stdout.strip(),
                )
            )
            continue

        stargazer_calls.update(_read_stargazer_calls(gene_out_dir, gene))

    comparable_our_calls = {
        key: value
        for key, value in our_calls.items()
        if key[1] not in failed_genes
    }
    rows = compare_stargazer_calls(comparable_our_calls, stargazer_calls)
    rows.extend(errors)
    write_stargazer_comparison(output_path, rows)
    return rows


def compare_stargazer_calls(
    our_calls: Dict[Tuple[str, str], str],
    stargazer_calls: Dict[Tuple[str, str], Dict[str, str]],
) -> List[StargazerComparison]:
    rows: List[StargazerComparison] = []
    keys = sorted(set(our_calls) | set(stargazer_calls))

    for sample, gene in keys:
        our_diplotype = our_calls.get((sample, gene), "")
        sg = stargazer_calls.get((sample, gene), {})
        sg_diplotype = sg.get("diplotype", "")
        sg_status = sg.get("status", "")
        sg_phenotype = sg.get("phenotype", "")

        if our_diplotype and sg_diplotype:
            match_status = (
                "MATCH"
                if _same_diplotype(our_diplotype, sg_diplotype, gene)
                else "MISMATCH"
            )
            note = ""
        elif our_diplotype:
            match_status = "OUR_ONLY"
            note = "No Stargazer call parsed for this sample/gene."
        elif sg_diplotype:
            match_status = "STARGAZER_ONLY"
            note = "No internal pipeline call for this sample/gene."
        else:
            match_status = "NO_CALL"
            note = "No diplotype from either caller."

        if str(sg_status).lower() in {"ng", "not genotyped", "no_call"}:
            match_status = "STARGAZER_NO_CALL"
            note = "Stargazer marked this gene/sample as not genotyped."

        rows.append(
            StargazerComparison(
                sample=sample,
                gene=gene,
                our_diplotype=our_diplotype,
                stargazer_diplotype=sg_diplotype,
                stargazer_phenotype=sg_phenotype,
                stargazer_status=sg_status,
                match_status=match_status,
                note=note,
            )
        )

    return rows


def write_stargazer_comparison(path: str, rows: Iterable[StargazerComparison]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            delimiter="\t",
            fieldnames=[
                "sample",
                "gene",
                "our_diplotype",
                "stargazer_diplotype",
                "stargazer_phenotype",
                "stargazer_status",
                "match_status",
                "note",
            ],
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row.__dict__)


def _select_genes(
    diplotype_calls: Sequence[DiplotypeCall],
    genes: Optional[Sequence[str]],
) -> List[str]:
    if genes:
        return sorted({gene.strip() for gene in genes if gene and gene.strip()})
    return sorted({call.gene for call in diplotype_calls if call.gene})


def _resolve_stargazer_command(stargazer_bin: str, use_wsl: bool = False) -> Optional[List[str]]:
    if use_wsl:
        if not stargazer_bin:
            return None
        return ["wsl", "python3", _to_wsl_path(stargazer_bin)]

    resolved = shutil.which(stargazer_bin)
    if resolved:
        return [resolved]

    if not stargazer_bin or not os.path.exists(stargazer_bin):
        return None

    # The official downloaded package is commonly run as:
    # python path/to/stargazer -h
    if os.path.isdir(stargazer_bin):
        if os.path.exists(os.path.join(stargazer_bin, "__main__.py")):
            return [sys.executable, stargazer_bin]

        nested = os.path.join(stargazer_bin, "stargazer")
        if os.path.exists(os.path.join(nested, "__main__.py")):
            return [sys.executable, nested]

    return [stargazer_bin]


def _to_wsl_path(path: str) -> str:
    normalized = os.path.abspath(os.path.normpath(path))
    drive, rest = os.path.splitdrive(normalized)
    if drive:
        drive_letter = drive.rstrip(":").lower()
        rest = rest.replace("\\", "/")
        return f"/mnt/{drive_letter}{rest}"
    return normalized.replace("\\", "/")


def _read_stargazer_calls(output_dir: str, fallback_gene: str) -> Dict[Tuple[str, str], Dict[str, str]]:
    report_path = _find_first(output_dir, ["report.tsv", "report.txt"])
    if report_path:
        rows = _read_tabular_file(report_path)
        parsed = {}
        for row in rows:
            sample = _pick(row, "sample", "name")
            gene = (_pick(row, "gene") or fallback_gene).upper()
            diplotype = _pick(row, "diplotype")
            phenotype = _pick(row, "phenotype")
            status = _pick(row, "status")
            if sample and gene:
                parsed[(sample, gene)] = {
                    "diplotype": _normalize_diplotype(diplotype, gene),
                    "phenotype": phenotype,
                    "status": status,
                }
        if parsed:
            return parsed

    genotype_path = _find_first(output_dir, ["genotype-calls.tsv"]) or _find_suffix(output_dir, ".stargazer-genotype.txt")
    if genotype_path:
        rows = _read_tabular_file(genotype_path)
        parsed = {}
        for row in rows:
            sample = _pick(row, "name", "sample")
            gene = (_pick(row, "gene") or fallback_gene).upper()
            hap1 = _pick(row, "hap1_main")
            hap2 = _pick(row, "hap2_main")
            diplotype = f"{hap1}/{hap2}" if hap1 or hap2 else ""
            phenotype = _pick(row, "phenotype")
            status = _pick(row, "status")
            if sample and gene:
                parsed[(sample, gene)] = {
                    "diplotype": _normalize_diplotype(diplotype, gene),
                    "phenotype": phenotype,
                    "status": status,
                }
        return parsed

    return {}


def _read_tabular_file(path: str) -> List[Dict[str, str]]:
    with open(path, "r", encoding="utf-8", newline="") as f:
        sample = f.read(4096)
        f.seek(0)
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,")
        reader = csv.DictReader(f, dialect=dialect)
        return [
            {str(k).strip().lower(): str(v).strip() for k, v in row.items()}
            for row in reader
        ]


def _find_first(root: str, filenames: Sequence[str]) -> Optional[str]:
    wanted = {name.lower() for name in filenames}
    for dirpath, _, files in os.walk(root):
        for filename in files:
            if filename.lower() in wanted:
                return os.path.join(dirpath, filename)
    return None


def _find_suffix(root: str, suffix: str) -> Optional[str]:
    suffix = suffix.lower()
    for dirpath, _, files in os.walk(root):
        for filename in files:
            if filename.lower().endswith(suffix):
                return os.path.join(dirpath, filename)
    return None


def _pick(row: Dict[str, str], *names: str) -> str:
    for name in names:
        value = row.get(name.lower())
        if value:
            return value
    return ""


def _same_diplotype(a: str, b: str, gene: str) -> bool:
    return sorted(_split_diplotype(a, gene)) == sorted(_split_diplotype(b, gene))


def _split_diplotype(value: str, gene: str) -> List[str]:
    normalized = _normalize_diplotype(value, gene)
    return [part for part in normalized.split("/") if part]


def _normalize_diplotype(value: str, gene: str) -> str:
    text = str(value or "").strip()
    if not text:
        return ""

    parts = []
    for part in text.replace("|", "/").split("/"):
        allele = part.strip()
        if not allele:
            continue
        allele = allele.replace(gene, "").replace(gene.lower(), "")
        allele = allele.replace(" ", "")
        if allele and not allele.startswith("*"):
            allele = f"*{allele}"
        parts.append(allele)
    return "/".join(parts)
