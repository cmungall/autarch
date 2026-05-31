"""Focused tests for EC 3.5 parent reuse of deaminase contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBonds,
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
        "RHEA:12172",
        "RHEA:16001",
        "RHEA:16933",
        "RHEA:20996",
    ],
)
def test_cn_hydrolase_parent_accepts_deaminase_child_context(rhea_id: str) -> None:
    """Supported deaminations belong under the broad EC 3.5 C-N hydrolase parent."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBonds().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "deaminase" in result.explanation.lower()


@pytest.mark.parametrize("rhea_id", ["RHEA:23092", "RHEA:23608"])
def test_cn_hydrolase_parent_accepts_triazine_dealkylation(
    rhea_id: str,
) -> None:
    """Atrazine-family dealkylations are hydrolytic C-N bond cleavages."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBonds().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "triazine" in result.explanation.lower()


@pytest.mark.parametrize("rhea_id", ["RHEA:11408", "RHEA:17509"])
def test_cn_hydrolase_parent_accepts_vitamin_heterocycle_cleavage(
    rhea_id: str,
) -> None:
    """Riboflavin and thiamine side-chain cleavages are C-N hydrolyses."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBonds().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "hydrolysis" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:12296", "RHEA:15013", "RHEA:16173", "RHEA:21756"],
)
def test_cn_hydrolase_parent_accepts_alkaloid_iminium_hydrolysis(
    rhea_id: str,
) -> None:
    """Alkaloid iminium cleavage gives aldehyde and arylamine products."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBonds().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "iminium" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12917",
        "RHEA:14533",
        "RHEA:23736",
    ],
)
def test_cn_hydrolase_parent_rejects_nearby_boundary_rows(rhea_id: str) -> None:
    """Nearby glycosidic and tautomeric rows stay outside the new fallbacks."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBonds().check_membership(
        reaction
    )

    assert result.is_member is False
