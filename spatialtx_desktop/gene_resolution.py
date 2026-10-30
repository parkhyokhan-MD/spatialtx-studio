"""Shared, explicit gene identity rules; legacy scoring remains the default."""
from collections import defaultdict
from collections.abc import Mapping
import re

ENSEMBL_VERSION_PATTERN = re.compile(r"^(ENS[A-Z]*G\d+)\.\d+$", re.IGNORECASE)


def _base_canonical(value: str) -> str:
    normalized = str(value).strip().upper()
    match = ENSEMBL_VERSION_PATTERN.match(normalized)
    return match.group(1).upper() if match else normalized


def canonical_alias_map(aliases: Mapping[str, str] | None) -> dict[str, str]:
    return {_base_canonical(k): _base_canonical(v) for k, v in dict(aliases or {}).items()
            if _base_canonical(k) and _base_canonical(v)}


def canonicalize_gene(value: str, aliases: Mapping[str, str] | None = None) -> str:
    gene = _base_canonical(value)
    lookup = canonical_alias_map(aliases)
    visited = set()
    while gene in lookup and gene not in visited:
        visited.add(gene)
        gene = lookup[gene]
    return gene


def resolve_genes(available, requested, *, mode="legacy_uppercase", aliases=None):
    """Return every match plus the selected index; never silently sum features.

    Legacy mode preserves first-occurrence selection, request order and duplicates.
    Canonical mode is audit-only until score-domain migration is explicitly enabled.
    """
    if mode not in {"legacy_uppercase", "canonical_audit"}:
        raise ValueError(f"Unsupported gene matching mode: {mode}")
    normalize = (lambda x: str(x).upper()) if mode == "legacy_uppercase" else (
        lambda x: canonicalize_gene(x, aliases))
    names = [str(g) for g in available]
    lookup = defaultdict(list)
    for index, gene in enumerate(names):
        lookup[normalize(gene)].append(index)
    rows = []
    for gene in requested:
        key = normalize(gene)
        matches = lookup.get(key, [])
        rows.append({"requested_gene": str(gene), "match_key": key,
                     "mode": mode, "selected_index": matches[0] if matches else None,
                     "selected_feature": names[matches[0]] if matches else None,
                     "matching_indices": list(matches),
                     "status": "missing" if not matches else "ambiguous_first_used" if len(matches) > 1 else "matched"})
    return rows
