"""Focused tests for EC 3.5.4 cyclic-amidine hydrolase contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.deaminase import Deaminase
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_cyclic_amidines import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmidines,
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
        "RHEA:10148",
        "RHEA:17473",
        "RHEA:18445",
        "RHEA:19053",
        "RHEA:19205",
        "RHEA:20049",
        "RHEA:22468",
        "RHEA:23700",
        "RHEA:23704",
        "RHEA:25860",
    ],
)
def test_cyclic_amidine_hydrolase_accepts_supported_residuals(
    rhea_id: str,
) -> None:
    """Accept deaminating and ring-opening EC 3.5.4 residuals."""
    reaction = _load_rhea_reaction(rhea_id)
    result = (
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmidines()
        .check_membership(reaction)
    )
    assert result.is_member is True
    assert "cyclic amidine" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:14301",
        "RHEA:16957",
        "RHEA:18965",
        "RHEA:23736",
        "RHEA:24902",
        "RHEA:25277",
        "RHEA:26562",
    ],
)
def test_cyclic_amidine_hydrolase_rejects_nearby_ring_hydrolyses(
    rhea_id: str,
) -> None:
    """Reject ring hydrolyses where the nitrogen heterocycle is a spectator."""
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInCyclicAmidines()
        .check_membership(reaction)
        .is_member
        is False
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:18445", "RHEA:23700"])
def test_deaminase_rejects_non_deaminating_cyclic_amidine_hydrolyses(
    rhea_id: str,
) -> None:
    """Keep non-ammonia EC 3.5.4 ring opening out of deaminase activity."""
    reaction = _load_rhea_reaction(rhea_id)
    assert Deaminase().check_membership(reaction).is_member is False
