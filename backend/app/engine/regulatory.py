"""Materials that must not be proposed for a perfume.

They stay in the database so old formulas and ratings keep working; they are
only left out of suggestions. Keep in step with `euProhibited` in
lib/ifra_safety.dart (the app's safety check, which has the full table).
"""

from __future__ import annotations

# CAS → catalogue name. Regulation (EU) 2021/1902, Annex II no. 1666:
# prohibited in cosmetics from 1 March 2022.
PROHIBITED = {"80-54-6": "Lily Aldehyde"}


def is_prohibited(cas: str | None, name: str) -> bool:
    """CAS decides; the name only counts when there is no CAS."""
    cas = (cas or "").strip()
    if cas:
        return cas in PROHIBITED
    return name.strip().lower() in {n.lower() for n in PROHIBITED.values()}
