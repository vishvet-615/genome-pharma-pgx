import os
import gzip
import pandas as pd
from typing import Tuple, List, Dict, Any

from pgx_pipeline.models.variant import VariantCall



def collect_required_markers(rules_dir):
    markers = {}

    for filename in os.listdir(rules_dir):
        if not filename.endswith(".tsv"):
            continue

        path = os.path.join(rules_dir, filename)

        try:
            df = pd.read_csv(path, sep="\t")
        except Exception:
            continue

        if "marker_id" not in df.columns:
            continue

        for _, row in df.iterrows():
            marker_id = str(row.get("marker_id", "")).strip()

            if not marker_id or marker_id == "nan":
                continue

            gene = (
                row.get("gene")
                or row.get("star_gene")
                or row.get("gene1")
                or row.get("gene2")
                or "UNKNOWN"
            )

            marker_type = row.get("marker_type", "SNP")

            markers[marker_id] = {
                "marker_id": marker_id,
                "gene": str(gene),
                "marker_type": str(marker_type),
            }

    return markers



def build_pgx_variants_from_vcf(vcf_path, rules_dir, output_path):
    import os
    import gzip
    import pandas as pd

    reference_path = os.path.join(rules_dir, "variant_reference.tsv")
    fallback_path = os.path.join(rules_dir, "pgx_variants.tsv")

    if os.path.exists(reference_path) and os.path.getsize(reference_path) > 0:
        reference_df = pd.read_csv(reference_path, sep="\t")
        print(f"[pgx_variants] Using variant_reference.tsv")
    elif os.path.exists(fallback_path) and os.path.getsize(fallback_path) > 0:
        reference_df = pd.read_csv(fallback_path, sep="\t")
        print(f"[pgx_variants] API reference is empty. Using fallback pgx_variants.tsv")
    else:
        raise FileNotFoundError(
            "Не найден ни variant_reference.tsv, ни pgx_variants.tsv"
        )

    required_cols = {"chrom", "pos", "gene", "marker_id", "ref", "alt"}
    missing = required_cols - set(reference_df.columns)

    if missing:
        raise ValueError(f"В reference-файле отсутствуют колонки: {missing}")

    reference_by_coord = {}

    for _, row in reference_df.iterrows():
        chrom = str(row["chrom"]).strip()
        pos = str(row["pos"]).strip()

        chrom_no_chr = chrom.replace("chr", "")

        info = row.to_dict()

        reference_by_coord[(chrom, pos)] = info
        reference_by_coord[(chrom_no_chr, pos)] = info
        reference_by_coord[(f"chr{chrom_no_chr}", pos)] = info

    def is_gzip_file(path):
        with open(path, "rb") as f:
            return f.read(2) == b"\x1f\x8b"

    opener = gzip.open if is_gzip_file(vcf_path) else open

    found = []

    with opener(vcf_path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"):
                continue

            parts = line.rstrip("\n").split("\t")

            if len(parts) < 5:
                continue

            chrom = parts[0]
            pos = parts[1]
            vcf_ref = parts[3]
            vcf_alt = parts[4]

            key = (chrom, pos)

            if key not in reference_by_coord:
                continue

            info = reference_by_coord[key]

            ref = str(info["ref"]).strip()
            alt = str(info["alt"]).strip()

            # мягкая проверка REF/ALT
            # если REF/ALT не совпали, всё равно координату можно сохранить,
            # но лучше вывести предупреждение
            if ref != vcf_ref:
                print(
                    f"[WARNING] REF mismatch for {info['marker_id']}: "
                    f"reference={ref}, vcf={vcf_ref}"
                )

            if alt not in str(vcf_alt).split(","):
                print(
                    f"[WARNING] ALT mismatch for {info['marker_id']}: "
                    f"reference={alt}, vcf={vcf_alt}"
                )

            found.append({
                "chrom": chrom,
                "pos": pos,
                "gene": info["gene"],
                "marker_id": info["marker_id"],
                "marker_type": info.get("marker_type", "SNP"),
                "ref": vcf_ref,
                "alt": vcf_alt,
            })

    result_df = pd.DataFrame(found)

    if result_df.empty:
        raise ValueError(
            "pgx_variants.generated.tsv получился пустым. "
            "Координаты из reference-файла не совпали с VCF."
        )

    result_df = result_df.drop_duplicates(
        subset=["chrom", "pos", "marker_id"]
    )

    result_df.to_csv(output_path, sep="\t", index=False)

    print(f"[pgx_variants] Generated: {output_path}")
    print(f"[pgx_variants] Found markers: {len(result_df)}")

    return output_path




class VCFReader:
    def __init__(self, vcf_path: str):
        if not os.path.exists(vcf_path):
            raise FileNotFoundError(f"VCF файл не найден: {vcf_path}")
        self.vcf_path = vcf_path
        self.samples = self._extract_samples()

    def _smart_open(self):
        with open(self.vcf_path, "rb") as test_f:
            magic_number = test_f.read(2)
        if magic_number == b"\x1f\x8b":
            return gzip.open(self.vcf_path, "rt", encoding="utf-8")
        return open(self.vcf_path, "r", encoding="utf-8")

    def _extract_samples(self) -> List[str]:
        with self._smart_open() as f:
            for line in f:
                if line.startswith("#CHROM"):
                    return line.rstrip("\n").split("\t")[9:]
        return []

    @staticmethod
    def _parse_gt(gt_str: str) -> Tuple[int, ...]:
        if not gt_str or gt_str in {".", "./.", ".|."}:
            return tuple()
        sep = "|" if "|" in gt_str else "/"
        out = []
        for x in gt_str.split(sep):
            if x == ".":
                continue
            try:
                out.append(int(x))
            except ValueError:
                continue
        return tuple(out)

    @staticmethod
    def _safe_int(value: str, default: int = 0) -> int:
        try:
            if value == ".":
                return default
            return int(value)
        except (TypeError, ValueError):
            return default

    def fetch_targeted_variants(self, target_coords: Dict[Tuple[str, str], Dict[str, Any]]) -> List[VariantCall]:
        variant_calls: List[VariantCall] = []

        with self._smart_open() as f:
            for line in f:
                if line.startswith("#"):
                    continue

                parts = line.rstrip("\n").split("\t")
                if len(parts) < 10:
                    continue

                chrom, pos, vcf_id, ref, alt_field = parts[0], parts[1], parts[2], parts[3], parts[4]
                var_info = target_coords.get((chrom, pos)) or target_coords.get((chrom.replace("chr", ""), pos))
                if var_info is None:
                    continue

                # ВАЖНО: в Pharma_subset.vcf ID часто имеет вид chr:pos:ref:alt, а правила используют rsID.
                # Поэтому marker_id всегда берём из pgx_variants.tsv, а не из ID-колонки VCF.
                marker_id = str(var_info.get("marker_id", vcf_id))

                format_fields = parts[8].split(":")
                gt_idx = format_fields.index("GT") if "GT" in format_fields else -1
                dp_idx = format_fields.index("DP") if "DP" in format_fields else -1
                gq_idx = format_fields.index("GQ") if "GQ" in format_fields else -1
                ad_idx = format_fields.index("AD") if "AD" in format_fields else -1

                for idx, sample_name in enumerate(self.samples):
                    sample_raw = parts[9 + idx] if 9 + idx < len(parts) else "./."
                    sample_data = sample_raw.split(":")

                    gt_str = sample_data[gt_idx] if gt_idx != -1 and gt_idx < len(sample_data) else "./."
                    gt = self._parse_gt(gt_str)
                    is_phased = "|" in gt_str

                    dp = self._safe_int(sample_data[dp_idx], 0) if dp_idx != -1 and dp_idx < len(sample_data) else 0
                    gq = self._safe_int(sample_data[gq_idx], 0) if gq_idx != -1 and gq_idx < len(sample_data) else 0

                    ad = []
                    if ad_idx != -1 and ad_idx < len(sample_data) and sample_data[ad_idx] != ".":
                        ad = [self._safe_int(x, 0) for x in sample_data[ad_idx].split(",")]

                    variant_calls.append(VariantCall(
                        sample=sample_name,
                        gene=str(var_info["gene"]),
                        chrom=chrom,
                        pos=int(pos),
                        rsid=marker_id,
                        ref=ref,
                        alt=alt_field,
                        gt=gt,
                        phased=is_phased,
                        dp=dp,
                        gq=gq,
                        ad=ad,
                    ))

        return variant_calls
