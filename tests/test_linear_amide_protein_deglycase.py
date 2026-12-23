"""Focused tests for EC 3.5.1 parent coverage of protein deglycase rows."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_linear_amides import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides,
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
        "RHEA:49548",
        "RHEA:49552",
        "RHEA:49556",
        "RHEA:57188",
        "RHEA:57192",
        "RHEA:57196",
    ],
)
def test_linear_amide_parent_accepts_protein_deglycase_child_context(
    rhea_id: str,
) -> None:
    """Protein deglycase is an EC 3.5.1 linear-amide hydrolase context."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "protein deglycase" in result.explanation.lower()


def test_linear_amide_parent_accepts_chitin_deacetylation_context() -> None:
    """Chitin N-deacetylation is an EC 3.5.1 linear-amide hydrolase context."""
    reaction = _load_rhea_reaction("RHEA:10464")

    result = HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "chitin" in result.explanation.lower()
