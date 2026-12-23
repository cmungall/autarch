"""Focused tests for broad xylosyltransferase parent coverage."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Participant, Reaction
from autarch.ontology.xylosyltransferase_activity import (
    CHEBI_DOLICHYL_PHOSPHATE,
    XylosyltransferaseActivity,
)

CHEBI_AMINOARABINOSYL_UNDECAPRENYL_PHOSPHATE = "CHEBI:60463"
CHEBI_UNDECAPRENYL_PHOSPHATE = "CHEBI:60392"


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate(
            {
                **term["reaction"],
                "label": term.get("label", ""),
            }
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def test_xylosyltransferase_accepts_lipid_linked_xylose_transfer() -> None:
    """Accept dolichyl xylosyl phosphate transfer to a protein serine acceptor."""
    reaction = _load_rhea_reaction("RHEA:18361")
    result = XylosyltransferaseActivity().check_membership(reaction)
    assert result.is_member is True


def test_xylosyltransferase_rejects_lipid_linked_arabinose_transfer() -> None:
    """Do not admit non-xylosyl lipid-linked pentose donors."""
    reaction = Reaction(
        left_participants=[
            Participant(
                chebi_id=CHEBI_AMINOARABINOSYL_UNDECAPRENYL_PHOSPHATE,
                name="aminoarabinopyranosyl undecaprenyl phosphate",
            ),
            Participant(name="L-seryl-[protein]"),
        ],
        right_participants=[
            Participant(name="3-O-(alpha-L-arabinosyl)-L-seryl-[protein]"),
            Participant(
                chebi_id=CHEBI_UNDECAPRENYL_PHOSPHATE,
                name="undecaprenyl phosphate",
            ),
        ],
    )
    result = XylosyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_xylosyltransferase_requires_xylosyl_product_marker() -> None:
    """Require a xylosyl product, not only dolichyl phosphate release."""
    reaction = Reaction(
        left_participants=[
            Participant(
                chebi_id="CHEBI:58096",
                name="a di-trans,poly-cis-dolichyl D-xylosyl phosphate",
            ),
            Participant(name="L-seryl-[protein]"),
        ],
        right_participants=[
            Participant(name="modified L-seryl-[protein]"),
            Participant(
                chebi_id=CHEBI_DOLICHYL_PHOSPHATE,
                name="a di-trans,poly-cis-dolichyl phosphate",
            ),
        ],
    )
    result = XylosyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False
