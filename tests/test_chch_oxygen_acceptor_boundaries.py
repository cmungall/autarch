"""Boundary tests for CH-CH oxidoreductases with oxygen as acceptor."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_ch_group_of_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnTheCHCHGroupOfDonorsOxygenAsAcceptor,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master ID."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate(
            {**term["reaction"], "label": term.get("label", "")}
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def test_chch_oxygen_acceptor_accepts_repeated_bilirubin_oxidation() -> None:
    reaction = _load_rhea_reaction("RHEA:20980")

    result = (
        OxidoreductaseActingOnTheCHCHGroupOfDonorsOxygenAsAcceptor().check_membership(
            reaction
        )
    )

    assert result.is_member is True
    assert "oxygen as acceptor" in result.explanation.lower()
