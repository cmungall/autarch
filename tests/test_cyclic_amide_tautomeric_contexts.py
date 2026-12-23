"""Focused tests for tautomeric EC 3.5.2 cyclic-amide ring openings."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_cyclic_amides import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmides,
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


@pytest.mark.parametrize("rhea_id", ["RHEA:18653", "RHEA:23660"])
def test_cyclic_amide_accepts_tautomeric_small_ring_opening(
    rhea_id: str,
) -> None:
    """Accept supported tautomeric cyclic-amide rows missed by the core SMARTS."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmides().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "ring-opening" in result.explanation.lower()


@pytest.mark.parametrize("rhea_id", ["RHEA:14533", "RHEA:23736"])
def test_cyclic_amide_keeps_cyclic_amidine_boundaries_negative(
    rhea_id: str,
) -> None:
    """Creatinine and hydroxyisourate remain outside the cyclic-amide branch."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmides().check_membership(
        reaction
    )

    assert result.is_member is False
