"""Focused boundaries for CH-NH oxygen-acceptor oxidoreductases."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh_group_of_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnTheCHNHGroupOfDonorsOxygenAsAcceptor,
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


def test_chnh_oxygen_acceptor_rejects_two_equivalent_alkaloid_oxidation() -> None:
    """Reject EC 1.3 canadine oxidation with two O2/H2O2 equivalents."""
    reaction = _load_rhea_reaction("RHEA:13489")

    result = (
        OxidoreductaseActingOnTheCHNHGroupOfDonorsOxygenAsAcceptor().check_membership(
            reaction,
        )
    )

    assert result.is_member is False
