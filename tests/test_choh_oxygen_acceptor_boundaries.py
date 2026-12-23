"""Focused boundaries for CH-OH oxygen-acceptor oxidoreductases."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_oh_group_of_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnTheCHOHGroupOfDonorsOxygenAsAcceptor,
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


def test_choh_oxygen_acceptor_rejects_rifamycin_diphenol_oxidase() -> None:
    """Rifamycin B oxidase is diphenol/quinone chemistry, not EC 1.1.3."""
    reaction = _load_rhea_reaction("RHEA:11292")
    result = (
        OxidoreductaseActingOnTheCHOHGroupOfDonorsOxygenAsAcceptor().check_membership(
            reaction
        )
    )

    assert result.is_member is False


def test_choh_oxygen_acceptor_keeps_sugar_alcohol_to_acid_oxidation() -> None:
    """N-acetyl-D-glucosamine oxidase keeps the acid-forming oxygen-gain branch."""
    reaction = _load_rhea_reaction("RHEA:13029")
    result = (
        OxidoreductaseActingOnTheCHOHGroupOfDonorsOxygenAsAcceptor().check_membership(
            reaction
        )
    )

    assert result.is_member is True
