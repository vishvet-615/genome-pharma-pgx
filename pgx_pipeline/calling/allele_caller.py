from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple
from collections import defaultdict
import math
import os
import re

import pandas as pd

from pgx_pipeline.models.variant import VariantCall
from pgx_pipeline.models.diplotype import DiplotypeCall


class AlleleCaller:
    """
    STAR-allele caller для учебного PGx pipeline.

    Что исправлено по сравнению с исходной версией:
    1. Маркеры ищутся устойчиво: call.rsid / call.marker_id / call.vcf_id.
    2. GT обрабатывается устойчиво: tuple/list, строка "0/1", строка "(0, 1)".
    3. required_allele сравнивается с фактическими аллелями пациента, а не только с HET/HOM_ALT.
    4. Добавлена поддержка strand flip через reverse-complement для SNP.
    5. Убраны лишние вложенные STAR-аллели, если более специфичный аллель уже покрывает их маркеры.
    6. Добавлены более информативные warnings.
    """

    REQUIRED_COLUMNS = {"gene", "star", "marker_id", "required_allele"}

    def __init__(self, star_alleles_tsv_path: str):
        self.df = pd.read_csv(star_alleles_tsv_path, sep="\t")

        missing = self.REQUIRED_COLUMNS - set(self.df.columns)
        if missing:
            raise ValueError(
                f"В star_alleles.tsv отсутствуют обязательные колонки: {sorted(missing)}"
            )

        for col in ["gene", "star", "marker_id", "required_allele"]:
            self.df[col] = self.df[col].astype(str).str.strip()

        # Убираем пустые/служебные строки, если они есть.
        self.df = self.df[
            (self.df["gene"] != "")
            & (self.df["star"] != "")
            & (self.df["marker_id"] != "")
            & (self.df["required_allele"] != "")
            & (self.df["marker_id"].str.lower() != "nan")
            & (self.df["required_allele"].str.lower() != "nan")
        ].copy()

        self._apply_clinical_rule_scope(star_alleles_tsv_path)

    def _apply_clinical_rule_scope(self, star_alleles_tsv_path: str) -> None:
        """
        Если рядом с star_alleles.tsv есть rulesstar_alleles.tsv, ограничиваем
        STAR-calling теми аллелями, для которых в проекте есть клинические правила.

        Широкие PharmVar-like таблицы могут содержать редкие/сложные аллели
        CYP2D6, NAT2 и других генов. Без специализированных callers и полных
        conflict definitions такие аллели лучше не интерпретировать как
        клинический результат MVP.
        """
        rules_path = os.path.join(os.path.dirname(star_alleles_tsv_path), "rulesstar_alleles.tsv")
        if not os.path.exists(rules_path):
            return

        rules_df = pd.read_csv(rules_path, sep="\t")
        if not {"gene", "diplotype"}.issubset(rules_df.columns):
            return

        allowed: Dict[str, set] = defaultdict(set)
        for _, row in rules_df.iterrows():
            gene = str(row["gene"]).strip()
            diplotype = str(row["diplotype"]).strip()
            if not gene or not diplotype or diplotype.lower() == "nan":
                continue

            for star in diplotype.split("/"):
                star = star.strip()
                if star and star != "*1":
                    allowed[gene].add(star)

        if not allowed:
            return

        self.df = self.df[
            self.df.apply(lambda row: row["gene"] in allowed and row["star"] in allowed[row["gene"]], axis=1)
        ].copy()

    # ------------------------------------------------------------------
    # Нормализация VariantCall
    # ------------------------------------------------------------------
    @staticmethod
    def _get_call_marker_id(call: VariantCall) -> str:
        """
        В разных версиях проекта поле может называться rsid, marker_id или vcf_id.
        Берём первое доступное непустое значение.
        """
        for attr in ("rsid", "marker_id", "vcf_id"):
            value = getattr(call, attr, None)
            if value is not None and str(value).strip() not in {"", ".", "nan", "None"}:
                return str(value).strip()
        return ""

    @staticmethod
    def _parse_gt(gt: Any) -> List[Optional[int]]:
        """
        Приводит GT к списку индексов аллелей.

        Поддерживает:
        - (0, 1)
        - [0, 1]
        - "0/1"
        - "0|1"
        - "(0, 1)"
        - "./."
        """
        if gt is None:
            return [None, None]

        if isinstance(gt, (tuple, list)):
            out = []
            for x in gt[:2]:
                try:
                    if x is None or str(x) == ".":
                        out.append(None)
                    else:
                        out.append(int(x))
                except Exception:
                    out.append(None)
            return out if out else [None, None]

        s = str(gt).strip()

        if not s or "." in s:
            return [None, None]

        # Если GT лежит строкой вида "(0, 1)".
        nums = re.findall(r"-?\d+", s)
        if nums:
            return [int(x) for x in nums[:2]]

        return [None, None]

    @staticmethod
    def _split_alt(alt: Any) -> List[str]:
        if alt is None:
            return []
        alt_str = str(alt).strip()
        if alt_str in {"", ".", "nan", "None"}:
            return []
        return [x.strip() for x in alt_str.split(",") if x.strip()]

    @classmethod
    def _observed_alleles(cls, call: VariantCall) -> List[str]:
        """
        Возвращает реальные нуклеотиды пациента по GT с учётом REF/ALT.
        Например:
        REF=G, ALT=A, GT=(0,1) -> ["G", "A"]
        """
        ref = str(getattr(call, "ref", "")).strip()
        alts = cls._split_alt(getattr(call, "alt", ""))

        allele_map: Dict[int, str] = {0: ref}
        for i, alt in enumerate(alts, start=1):
            allele_map[i] = alt

        gt_indices = cls._parse_gt(getattr(call, "gt", None))
        return [allele_map.get(i, ".") if i is not None else "." for i in gt_indices]

    @classmethod
    def _observed_allele_on_haplotype(cls, call: VariantCall, haplotype_index: int) -> str:
        alleles = cls._observed_alleles(call)
        if haplotype_index >= len(alleles):
            return "."
        return alleles[haplotype_index]

    # ------------------------------------------------------------------
    # Сопоставление аллелей
    # ------------------------------------------------------------------
    @staticmethod
    def _revcomp(seq: str) -> str:
        table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
        return str(seq).translate(table)[::-1].upper()

    @classmethod
    def _allele_matches(cls, observed: str, required: str) -> bool:
        """
        Сравнение с учётом возможного reverse-complement.

        Для SNP это закрывает частую ситуацию, когда reference-таблица
        и VCF записаны на разных цепях.
        """
        observed = str(observed).strip().upper()
        required = str(required).strip().upper()

        if not observed or not required or observed == ".":
            return False

        if observed == required:
            return True

        # Для однонуклеотидных вариантов допускаем strand flip.
        if len(observed) == 1 and len(required) == 1:
            return observed == cls._revcomp(required)

        return False

    @classmethod
    def _contains_required_allele(cls, call: VariantCall, required: str) -> bool:
        return any(cls._allele_matches(obs, required) for obs in cls._observed_alleles(call))

    @classmethod
    def _count_required_alleles(cls, call: VariantCall, required: str) -> int:
        return sum(1 for obs in cls._observed_alleles(call) if cls._allele_matches(obs, required))

    @classmethod
    def _is_homozygous_required(cls, call: VariantCall, required: str) -> bool:
        alleles = cls._observed_alleles(call)
        return len(alleles) == 2 and all(cls._allele_matches(obs, required) for obs in alleles)

    @staticmethod
    def _normalize_diplotype(a: str, b: str) -> str:
        def key(x: str) -> Tuple[int, int, str]:
            x = str(x).strip()
            if x == "*1":
                return (0, 1, "")

            cleaned = x.replace("*", "")
            match = re.match(r"^(\d+)(.*)$", cleaned)
            if match:
                return (1, int(match.group(1)), match.group(2))
            return (1, math.inf, cleaned)

        x, y = sorted([str(a).strip(), str(b).strip()], key=key)
        return f"{x}/{y}"

    # ------------------------------------------------------------------
    # Main API
    # ------------------------------------------------------------------
    def call_diplotypes(self, variant_calls: List[VariantCall]) -> List[DiplotypeCall]:
        grouped_data = defaultdict(lambda: defaultdict(list))

        for call in variant_calls:
            sample = getattr(call, "sample", None)
            gene = getattr(call, "gene", None)

            if sample is None or gene is None:
                continue

            grouped_data[str(sample)][str(gene)].append(call)

        diplotype_results: List[DiplotypeCall] = []

        for sample_name, genes in grouped_data.items():
            for gene_name, calls in genes.items():
                gene_df = self.df[self.df["gene"] == gene_name]

                if gene_df.empty:
                    continue

                diplotype_results.append(
                    self._determine_gene_diplotype(
                        sample=sample_name,
                        gene=gene_name,
                        calls=calls,
                        gene_df=gene_df,
                    )
                )

        return diplotype_results

    def _determine_gene_diplotype(
        self,
        sample: str,
        gene: str,
        calls: List[VariantCall],
        gene_df: pd.DataFrame,
    ) -> DiplotypeCall:
        warnings: List[str] = []

        calls_by_marker = {
            self._get_call_marker_id(c): c
            for c in calls
            if self._get_call_marker_id(c)
        }

        if self._can_use_phasing(calls):
            return self._determine_phased_gene_diplotype(
                sample=sample,
                gene=gene,
                calls_by_marker=calls_by_marker,
                gene_df=gene_df,
            )

        matched = []

        # Более специфичные аллели сначала: больше маркеров = выше приоритет.
        grouped = sorted(
            gene_df.groupby("star"),
            key=lambda kv: len(kv[1][["marker_id", "required_allele"]].drop_duplicates()),
            reverse=True,
        )

        for star_name, star_data in grouped:
            required_rows = star_data[["marker_id", "required_allele"]].drop_duplicates()

            ok = True
            homozygous_for_all_markers = True
            missing_markers = []
            marker_set = set()

            required_counts = []

            for _, row in required_rows.iterrows():
                marker = str(row["marker_id"]).strip()
                required_allele = str(row["required_allele"]).strip()
                marker_set.add(marker)

                call = calls_by_marker.get(marker)

                if call is None:
                    ok = False
                    missing_markers.append(marker)
                    break

                if not self._contains_required_allele(call, required_allele):
                    ok = False
                    break

                count_required = self._count_required_alleles(call, required_allele)
                required_counts.append(count_required)

                if not self._is_homozygous_required(call, required_allele):
                    homozygous_for_all_markers = False

            if ok:
                matched.append(
                    {
                        "star": str(star_name).strip(),
                        "n_markers": len(required_rows),
                        "markers": marker_set,
                        "homo": homozygous_for_all_markers,
                        "required_counts": required_counts,
                    }
                )

        matched = self._remove_nested_matches(matched)

        if len(matched) == 0:
            diplotype = "*1/*1"
            confidence = "MODERATE"
            warnings.append(
                f"No non-reference STAR allele matched for {gene}; defaulted to *1/*1."
            )

        elif len(matched) == 1:
            item = matched[0]
            star = item["star"]

            if item["homo"]:
                diplotype = self._normalize_diplotype(star, star)
                confidence = "MODERATE"
                warnings.append(
                    f"{gene} {star}/{star} inferred from homozygous required marker(s); phasing not required but assay scope should be checked."
                )
            else:
                diplotype = self._normalize_diplotype("*1", star)
                confidence = "HIGH"

        else:
            # Без фазирования нельзя надёжно разделить несколько разных STAR alleles.
            # Берём две наиболее специфичные, но явно понижаем confidence.
            matched_sorted = sorted(
                matched,
                key=lambda x: (x["n_markers"], x["star"]),
                reverse=True,
            )

            s1 = matched_sorted[0]["star"]
            s2 = matched_sorted[1]["star"]

            diplotype = self._normalize_diplotype(s1, s2)
            confidence = "LOW"
            warnings.append(
                f"Multiple matching star alleles for {gene}: "
                f"{', '.join(m['star'] for m in matched_sorted[:8])}; "
                "phasing is required for reliable call."
            )

        return DiplotypeCall(
            sample=sample,
            gene=gene,
            diplotype=diplotype,
            confidence=confidence,
            warnings=warnings,
        )

    @classmethod
    def _can_use_phasing(cls, calls: Sequence[VariantCall]) -> bool:
        informative_calls = [c for c in calls if len(cls._parse_gt(getattr(c, "gt", None))) >= 2]
        return bool(informative_calls) and all(bool(getattr(c, "phased", False)) for c in informative_calls)

    def _determine_phased_gene_diplotype(
        self,
        sample: str,
        gene: str,
        calls_by_marker: Dict[str, VariantCall],
        gene_df: pd.DataFrame,
    ) -> DiplotypeCall:
        warnings: List[str] = []

        haplotype_stars = []
        for haplotype_index in (0, 1):
            star, star_warnings = self._best_star_for_haplotype(
                haplotype_index=haplotype_index,
                calls_by_marker=calls_by_marker,
                gene_df=gene_df,
                gene=gene,
            )
            haplotype_stars.append(star)
            warnings.extend(star_warnings)

        diplotype = self._normalize_diplotype(haplotype_stars[0], haplotype_stars[1])
        confidence = "HIGH"

        if diplotype == "*1/*1":
            confidence = "MODERATE"

        if warnings and any(
            ("definition marker(s)" in w) or ("маркерах определения" in w)
            for w in warnings
        ):
            confidence = "MODERATE"

        if warnings and any(
            ("conflicting definition marker(s)" in w) or ("противоречат вызову" in w)
            for w in warnings
        ):
            confidence = "LOW"

        if warnings and any("Multiple STAR alleles matched on haplotype" in w for w in warnings):
            confidence = "LOW"

        return DiplotypeCall(
            sample=sample,
            gene=gene,
            diplotype=diplotype,
            confidence=confidence,
            warnings=warnings,
        )

    def _best_star_for_haplotype(
        self,
        haplotype_index: int,
        calls_by_marker: Dict[str, VariantCall],
        gene_df: pd.DataFrame,
        gene: str,
    ) -> Tuple[str, List[str]]:
        matches: List[Dict[str, Any]] = []
        warnings: List[str] = []

        grouped = sorted(
            gene_df.groupby("star"),
            key=lambda kv: len(kv[1][["marker_id", "required_allele"]].drop_duplicates()),
            reverse=True,
        )

        for star_name, star_data in grouped:
            required_rows = star_data[["marker_id", "required_allele"]].drop_duplicates()
            matched_markers = set()
            missing_markers = []
            mismatched_markers = []

            for _, row in required_rows.iterrows():
                marker = str(row["marker_id"]).strip()
                required_allele = str(row["required_allele"]).strip()
                call = calls_by_marker.get(marker)

                if call is None:
                    missing_markers.append(marker)
                    continue

                observed = self._observed_allele_on_haplotype(call, haplotype_index)
                if not self._allele_matches(observed, required_allele):
                    mismatched_markers.append(marker)
                    continue

                matched_markers.add(marker)

            if matched_markers and len(matched_markers) > len(mismatched_markers):
                matches.append(
                    {
                        "star": str(star_name).strip(),
                        "n_markers": len(required_rows),
                        "n_matched": len(matched_markers),
                        "markers": matched_markers,
                        "missing_markers": missing_markers,
                        "mismatched_markers": mismatched_markers,
                    }
                )

        matches = self._remove_nested_matches(matches)

        if not matches:
            return "*1", warnings

        matches_sorted = sorted(matches, key=lambda x: (x["n_matched"], x["n_markers"], x["star"]), reverse=True)
        best = matches_sorted[0]

        tied = [
            m for m in matches_sorted
            if m["n_matched"] == best["n_matched"] and m["n_markers"] == best["n_markers"]
        ]
        if len(tied) > 1:
            warnings.append(
                f"Multiple STAR alleles matched on haplotype {haplotype_index + 1} for {gene}: "
                f"{', '.join(m['star'] for m in tied)}; using {best['star']}."
            )

        if best["missing_markers"]:
            warnings.append(
                f"{gene} {best['star']} на гаплотипе {haplotype_index + 1}: вызов основан на "
                f"{best['n_matched']}/{best['n_markers']} маркерах определения; отсутствующие маркеры: "
                f"{', '.join(best['missing_markers'][:8])}."
            )

        if best["mismatched_markers"]:
            warnings.append(
                f"{gene} {best['star']} на гаплотипе {haplotype_index + 1}: "
                f"{len(best['mismatched_markers'])} маркер(ов) определения противоречат вызову: "
                f"{', '.join(best['mismatched_markers'][:8])}."
            )

        return best["star"], warnings

    @staticmethod
    def _remove_nested_matches(matched: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """
        Если один STAR allele полностью вложен в другой по набору маркеров,
        оставляем более специфичный аллель.

        Пример:
        *2 = rs1
        *35 = rs1 + rs2
        Если оба совпали, *2 удаляется как менее специфичный.
        """
        if len(matched) <= 1:
            return matched

        keep = []

        for i, item in enumerate(matched):
            item_markers = item["markers"]
            item_star = item["star"]

            nested = False

            for j, other in enumerate(matched):
                if i == j:
                    continue

                other_markers = other["markers"]

                if item_markers < other_markers:
                    nested = True
                    break

            if not nested:
                keep.append(item)

        return keep
