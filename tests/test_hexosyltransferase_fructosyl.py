"""Focused tests for hexosyltransferase fructosyl and oligosaccharyl cases."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.glycosyltransferase import Glycosyltransferase
from autarch.ontology.hexosyltransferase import Hexosyltransferase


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


@pytest.mark.parametrize("rhea_id", ["RHEA:23312", "RHEA:13653"])
def test_hexosyltransferase_accepts_fructosyl_transglycosylations(
    rhea_id: str,
) -> None:
    """Accept fructofuranosyl transfer from sucrose to carbohydrate acceptors."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Hexosyltransferase().check_membership(reaction).is_member is True
    assert Glycosyltransferase().check_membership(reaction).is_member is True


def test_hexosyltransferase_accepts_lipid_linked_oligosaccharyl_transfer() -> None:
    """Accept dolichyl-linked hexosyl oligosaccharide transfer to protein."""
    reaction = _load_rhea_reaction("RHEA:22980")

    assert Hexosyltransferase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:33795", "RHEA:56712"])
def test_hexosyltransferase_rejects_neighboring_non_transfer_rows(
    rhea_id: str,
) -> None:
    """Keep sucrose hydrolysis and lipid transfer out of hexosyltransferase."""
    reaction = _load_rhea_reaction(rhea_id)

    assert Hexosyltransferase().check_membership(reaction).is_member is False
