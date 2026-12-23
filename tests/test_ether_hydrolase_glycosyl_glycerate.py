"""Focused tests for glycosyl-glycerate ether hydrolase support."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.ether_hydrolase import EtherHydrolase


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


def test_ether_hydrolase_accepts_glucosyl_glycerate_hydrolysis() -> None:
    """Accept glucosyl-glycerate hydrolysis to glycerate plus glucose."""
    reaction = _load_rhea_reaction("RHEA:32059")

    result = EtherHydrolase().check_membership(reaction)

    assert result.is_member is True


def test_ether_hydrolase_accepts_isochorismate_hydrolysis() -> None:
    """Do not reject non-sugar ether hydrolysis that has glycoside-like SMARTS."""
    reaction = _load_rhea_reaction("RHEA:11112")

    result = EtherHydrolase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:15073", "RHEA:30927", "RHEA:31647"],
)
def test_ether_hydrolase_rejects_sugar_glycosidic_hydrolysis(
    rhea_id: str,
) -> None:
    """Reject sugar glycosidic hydrolysis as glycosyl-bond, not ether-bond."""
    reaction = _load_rhea_reaction(rhea_id)

    result = EtherHydrolase().check_membership(reaction)

    assert result.is_member is False
    assert "glycosidic" in result.explanation.lower()
