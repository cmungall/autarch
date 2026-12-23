"""Focused tests for the CH-NH oxidoreductase parent boundary."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh_group_of_donors import (
    OxidoreductaseActingOnTheCHNHGroupOfDonors,
)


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


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13409",
        "RHEA:14061",
        "RHEA:14229",
        "RHEA:10720",
        "RHEA:16289",
        "RHEA:16621",
        "RHEA:17589",
        "RHEA:19637",
        "RHEA:21268",
        "RHEA:23200",
        "RHEA:33907",
    ],
)
def test_chnh_parent_accepts_secondary_amine_redox_families(rhea_id: str) -> None:
    """Accept visible CH-NH redox and secondary-amine cleavage families."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheCHNHGroupOfDonors().check_membership(reaction)
    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10692",
        "RHEA:13489",
        "RHEA:14357",
        "RHEA:15305",
        "RHEA:17713",
        "RHEA:18273",
        "RHEA:19885",
        "RHEA:20265",
        "RHEA:21360",
        "RHEA:27758",
        "RHEA:29043",
        "RHEA:31979",
        "RHEA:32627",
    ],
)
def test_chnh_parent_rejects_adjacent_redox_or_transfer_contexts(rhea_id: str) -> None:
    """Reject neighboring redox, oxygenation, and one-carbon transfer chemistry."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheCHNHGroupOfDonors().check_membership(reaction)
    assert result.is_member is False
