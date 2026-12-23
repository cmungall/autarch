"""Focused tests for non-hydrolytic C-O ether fragmentation lyases."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.carbon_oxygen_lyase import CarbonOxygenLyase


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
    ["RHEA:12336", "RHEA:20269", "RHEA:25597", "RHEA:27874"],
)
def test_carbon_oxygen_lyase_accepts_conserved_ether_fragmentations(
    rhea_id: str,
) -> None:
    """Accept C/O-only ether fragmentation without hydrolysis."""
    reaction = _load_rhea_reaction(rhea_id)

    result = CarbonOxygenLyase().check_membership(reaction)

    assert CarbonOxygenLyase.supports_evaluation(reaction) is True
    assert result.is_member is True


def test_carbon_oxygen_lyase_rejects_chorismate_carbon_carbon_lyase() -> None:
    """Reject the para-hydroxybenzoate pyruvate lyase neighbor."""
    reaction = _load_rhea_reaction("RHEA:16505")

    result = CarbonOxygenLyase().check_membership(reaction)

    assert result.is_member is False


def test_carbon_oxygen_lyase_accepts_homoserine_sulfide_substitution() -> None:
    """Accept O-acetyl-homoserine sulfide substitution."""
    reaction = _load_rhea_reaction("RHEA:27822")

    result = CarbonOxygenLyase().check_membership(reaction)

    assert CarbonOxygenLyase.supports_evaluation(reaction) is True
    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:10048", "RHEA:14829"])
def test_carbon_oxygen_lyase_rejects_neighboring_sulfur_transferases(
    rhea_id: str,
) -> None:
    """Reject adjacent activated amino-acid sulfur transferases."""
    reaction = _load_rhea_reaction(rhea_id)

    result = CarbonOxygenLyase().check_membership(reaction)

    assert result.is_member is False
