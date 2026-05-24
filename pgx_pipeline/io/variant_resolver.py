import os
import time
import json
import urllib.request
import urllib.error
import pandas as pd


NCBI_REFSNP_API = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"

NC_CHR_MAP = {
    "NC_000001.11": "1",
    "NC_000002.12": "2",
    "NC_000003.12": "3",
    "NC_000004.12": "4",
    "NC_000005.10": "5",
    "NC_000006.12": "6",
    "NC_000007.14": "7",
    "NC_000008.11": "8",
    "NC_000009.12": "9",
    "NC_000010.11": "10",
    "NC_000011.10": "11",
    "NC_000012.12": "12",
    "NC_000013.11": "13",
    "NC_000014.9": "14",
    "NC_000015.10": "15",
    "NC_000016.10": "16",
    "NC_000017.11": "17",
    "NC_000018.10": "18",
    "NC_000019.10": "19",
    "NC_000020.11": "20",
    "NC_000021.9": "21",
    "NC_000022.11": "22",
    "NC_000023.11": "X",
    "NC_000024.10": "Y",
}


def collect_required_markers(config_dir):
    markers = {}

    for filename in os.listdir(config_dir):
        if not filename.endswith(".tsv"):
            continue

        path = os.path.join(config_dir, filename)

        try:
            df = pd.read_csv(path, sep="\t")
        except Exception:
            continue

        if "marker_id" not in df.columns:
            continue

        for _, row in df.iterrows():
            marker_id = str(row.get("marker_id", "")).strip()

            if not marker_id.startswith("rs"):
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


def fetch_refsnp(rsid):
    rs_number = rsid.replace("rs", "")
    url = NCBI_REFSNP_API + rs_number

    with urllib.request.urlopen(url, timeout=20) as response:
        return json.loads(response.read().decode("utf-8"))


def extract_grch38_variant(rsid, data):
    placements = data.get("primary_snapshot_data", {}).get("placements_with_allele", [])

    for placement in placements:
        placement_annot = placement.get("placement_annot", {})
        seq_id_traits = placement_annot.get("seq_id_traits_by_assembly", [])

        is_grch38 = any(
            item.get("assembly_name") == "GRCh38"
            for item in seq_id_traits
        )

        if not is_grch38:
            continue

        alleles = placement.get("alleles", [])

        for allele in alleles:
            spdi = allele.get("allele", {}).get("spdi", {})

            seq_id = spdi.get("seq_id")
            position = spdi.get("position")
            deleted = spdi.get("deleted_sequence")
            inserted = spdi.get("inserted_sequence")

            if seq_id not in NC_CHR_MAP:
                continue

            if position is None:
                continue

            if not deleted or not inserted:
                continue

            if deleted == inserted:
                continue

            return {
                "marker_id": rsid,
                "chrom": NC_CHR_MAP[seq_id],
                "pos": int(position) + 1,
                "ref": deleted,
                "alt": inserted,
            }

    return None


def build_variant_reference_from_api(config_dir, output_path, sleep_seconds=1.0):
    required_markers = collect_required_markers(config_dir)
    rows = []
    failed = []

    for rsid, info in required_markers.items():
        print(f"[API] Resolving {rsid}...")

        try:
            data = fetch_refsnp(rsid)
            variant = extract_grch38_variant(rsid, data)

            if variant is None:
                failed.append(rsid)
                continue

            rows.append({
                "marker_id": rsid,
                "gene": info["gene"],
                "marker_type": info["marker_type"],
                "chrom": variant["chrom"],
                "pos": variant["pos"],
                "ref": variant["ref"],
                "alt": variant["alt"],
            })

            time.sleep(sleep_seconds)

        except Exception as e:
            print(f"[API WARNING] Failed to resolve {rsid}: {e}")
            failed.append(rsid)

    df = pd.DataFrame(rows)

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    df.to_csv(output_path, sep="\t", index=False)

    if failed:
        failed_path = output_path.replace(".tsv", ".failed.txt")
        with open(failed_path, "w", encoding="utf-8") as f:
            for rsid in failed:
                f.write(rsid + "\n")

        print(f"[API] Failed markers saved to: {failed_path}")

    print(f"[API] Variant reference saved to: {output_path}")
    return output_path