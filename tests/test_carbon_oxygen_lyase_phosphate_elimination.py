"""Focused tests for non-terpene phosphate lyase contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.carbon_oxygen_lyase_acting_on_phosphates import (
    CarbonOxygenLyaseActingOnPhosphates,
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


@pytest.mark.parametrize("rhea_id", ["RHEA:21020", "RHEA:21968", "RHEA:22048"])
def test_carbon_oxygen_lyase_accepts_intramolecular_phosphate_eliminations(
    rhea_id: str,
) -> None:
    """Accept one-substrate phosphate elimination without water hydrolysis."""
    reaction = _load_rhea_reaction(rhea_id)

    result = CarbonOxygenLyaseActingOnPhosphates().check_membership(reaction)

    assert result.is_member is True


def test_carbon_oxygen_lyase_accepts_threonine_synthase_rearrangement() -> None:
    """Accept O-phospho-homoserine rearrangement to threonine."""
    reaction = _load_rhea_reaction("RHEA:10840")

    result = CarbonOxygenLyaseActingOnPhosphates().check_membership(reaction)

    assert CarbonOxygenLyaseActingOnPhosphates.supports_evaluation(reaction) is True
    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:18997", "RHEA:19997"])
def test_carbon_oxygen_lyase_rejects_transferase_and_phosphatase_neighbors(
    rhea_id: str,
) -> None:
    """Keep multi-substrate transfer and water hydrolysis out of this branch."""
    reaction = _load_rhea_reaction(rhea_id)

    result = CarbonOxygenLyaseActingOnPhosphates().check_membership(reaction)

    assert result.is_member is False
