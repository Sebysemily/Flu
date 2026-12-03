"""Build GISAID context panel rows from the raw context FASTA."""

from __future__ import annotations

import csv
from functools import lru_cache
import re

from build_inputs.process_raw_to_segments import (
    dedupe_metadata_rows,
    filter_complete_context_isolates,
    parse_context_isolates,
    ecuador_expected_role,
)

PANEL_COLUMNS = [
    "file_name", "host", "host_type", "collection_date",
    "country", "province", "expected_role",
]

DEFAULT_ECOLOGICAL_GROUPS_CSV = "config/host_ecological_groups.csv"

# ---------------------------------------------------------------------------
# Host-type classification (literal species lookup from curated CSV)
# ---------------------------------------------------------------------------


@lru_cache(maxsize=8)
def _load_ecological_groups_cached(csv_path: str) -> tuple[tuple[str, str], ...]:
    mapping: dict[str, str] = {}
    with open(csv_path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            group = (row.get("Ecological_Group") or "").strip()
            raw_species = row.get("Original_Species_from_GISAID") or ""
            if not group:
                continue
            for item in raw_species.split(","):
                species = item.strip().lower()
                if not species:
                    continue
                if species in mapping and mapping[species] != group:
                    raise ValueError(
                        f"Conflicting ecological groups for species '{species}' in {csv_path}: "
                        f"'{mapping[species]}' vs '{group}'"
                    )
                mapping[species] = group
    return tuple(sorted(mapping.items()))


def load_ecological_groups_map(csv_path: str = DEFAULT_ECOLOGICAL_GROUPS_CSV) -> dict[str, str]:
    """Load exact lowercase species -> Ecological_Group lookup table from CSV."""
    return dict(_load_ecological_groups_cached(csv_path))


def classify_host_type(
    host: str,
    eco_map: dict[str, str] | None = None,
    unmapped: set[str] | None = None,
) -> str:
    """Classify a host string by exact literal match against the curated ecological-groups table."""
    key = str(host or "").strip().lower()
    if key in {"", "na", "nan", "none"}:
        return "?"

    lookup = eco_map if eco_map is not None else load_ecological_groups_map()
    if key in lookup:
        return lookup[key]

    if unmapped is not None:
        unmapped.add(key)
    return "?"


def read_epi_isls_from_fasta(path: str) -> frozenset[str]:
    """Return all EPI_ISL identifiers found in FASTA headers at *path*."""
    if not path:
        return frozenset()
    try:
        with open(path, encoding="utf-8") as fh:
            return frozenset(
                m.group()
                for line in fh
                if line.startswith(">")
                for m in [re.search(r"EPI_ISL_\d+", line)]
                if m
            )
    except FileNotFoundError:
        return frozenset()


# ---------------------------------------------------------------------------
# Ecuador / GISAID role helpers
# ---------------------------------------------------------------------------

def is_ecuador_country(country: str) -> bool:
    key = str(country or "").strip().lower().replace("_", "").replace(" ", "")
    return key == "ecuador"


def context_expected_role(country: str, default_role: str) -> str:
    """Ecuadorian GISAID context isolates are coastal Ecuador panel samples."""
    if is_ecuador_country(country):
        return "flu_costa"
    return default_role


# ---------------------------------------------------------------------------
# Main builder
# ---------------------------------------------------------------------------

def build_gisaid_context_rows(
    context_fasta: str,
    local_epi_isls: set[str],
    human_epi_isls: frozenset[str] = frozenset(),
    avian_epi_isls: frozenset[str] = frozenset(),
    eco_map: dict[str, str] | None = None,
    unmapped_hosts: set[str] | None = None,
) -> list[dict[str, str]]:
    """One metadata row per GISAID EPI_ISL in the context FASTA (non-local isolates).

    host_type priority for each EPI_ISL:
        1. In human_epi_isls  → 'Human'
        2. In avian_epi_isls  → exact lookup in curated ecological groups table
        3. classify_host_type(host, eco_map) exact lookup
    """
    isolates_data = parse_context_isolates(context_fasta)
    complete_context, context_dates, context_places, context_types, context_provinces = (
        filter_complete_context_isolates(isolates_data, local_epi_isls)
    )

    rows: list[dict[str, str]] = []
    for isolate, segs in sorted(complete_context.items()):
        country = context_places[isolate]
        province = context_provinces[isolate]
        date_value = context_dates[isolate]
        role = context_expected_role(country, context_types[isolate])
        parts = isolate.split("/")
        last_part = parts[-1].strip() if parts else ""
        has_year_at_end = bool(re.match(r"^\d{4}$", last_part) or re.match(r"^\d{2}$", last_part))
        lookup_map = eco_map if eco_map is not None else load_ecological_groups_map()
        if (
            len(parts) == 4
            and parts[0] == "A"
            and has_year_at_end
            and parts[1].strip().lower() not in lookup_map
        ):
            # Standard WHO/GISAID nomenclature omits the host field for human isolates:
            # A/Location/Strain/Year (4 fields), whereas non-human isolates have 5 fields
            # (A/Host/Location/Strain/Year).
            host = "human"
        elif len(parts) > 1 and parts[0] == "A":
            host = parts[1]
        else:
            host = "unknown"

        for _seg, (epi_isl, _seq, _hdr) in segs.items():
            if epi_isl in human_epi_isls:
                host_type = "Human"
            elif epi_isl in avian_epi_isls:
                host_type = classify_host_type(host, eco_map=eco_map, unmapped=unmapped_hosts)
            else:
                host_type = classify_host_type(host, eco_map=eco_map, unmapped=unmapped_hosts)

            final_province = province
            final_role = role

            # Hardcoded exceptions for specific Ecuador sequences
            hardcoded_provinces = {
                "EPI_ISL_18137671": "Playas",
                "EPI_ISL_18137626": "Playas",
                "EPI_ISL_17973458": "Manabi",
                "EPI_ISL_17973443": "Manabi",
                "EPI_ISL_16161675": "Cotopaxi",
                "EPI_ISL_16157545": "Cotopaxi",
            }
            if epi_isl in hardcoded_provinces:
                final_province = hardcoded_provinces[epi_isl]
                final_role = ecuador_expected_role("", epi_isl, final_province)

            rows.append(
                {
                    "file_name": epi_isl,
                    "host": host,
                    "host_type": host_type,
                    "collection_date": date_value,
                    "country": country,
                    "province": final_province,
                    "expected_role": final_role,
                }
            )

    return dedupe_metadata_rows(rows)
