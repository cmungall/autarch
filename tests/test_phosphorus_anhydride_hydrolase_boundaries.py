"""Boundary tests for phosphorus-containing acid anhydride hydrolases."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.hydrolase_acting_on_acid_anhydrides import (
    HydrolaseActingOnAcidAnhydrides,
)
from autarch.ontology.hydrolase_acting_on_acid_anhydrides_in_phosphorus_containing_anhydrides import (
    HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides,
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
    ["RHEA:10248", "RHEA:11800", "RHEA:13065", "RHEA:13073", "RHEA:13889"],
)
def test_phosphorus_anhydride_hydrolase_accepts_ordinary_anhydride_hydrolysis(
    rhea_id: str,
) -> None:
    """Accept direct hydrolysis of nucleotide and cofactor phosphoanhydrides."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides().check_membership(
        reaction
    )

    assert result.is_member is True


def test_phosphorus_anhydride_hydrolase_accepts_polyphosphate_chain_hydrolysis() -> (
    None
):
    """Accept generic polymeric polyphosphate hydrolysis when only the label is usable."""
    reaction = _load_rhea_reaction("RHEA:22452")

    result = HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides().check_membership(
        reaction
    )

    assert result.is_member is True
    assert "polyphosphate" in result.explanation.lower()


def test_phosphorus_anhydride_hydrolase_rejects_reverse_phosphate_addition() -> None:
    """Reject phosphate-addition rows represented with water on the product side."""
    reaction = _load_rhea_reaction("RHEA:25306")

    result = HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides().check_membership(
        reaction
    )

    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:19205", "RHEA:22468", "RHEA:23704", "RHEA:25860"],
)
def test_phosphorus_anhydride_hydrolase_rejects_nucleotide_base_hydrolysis(
    rhea_id: str,
) -> None:
    """Reject NTP hydrolysis coupled to nucleobase deamination or ring opening."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides().check_membership(
        reaction
    )

    assert result.is_member is False
    assert "nucleotide base" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:19205", "RHEA:22468", "RHEA:23704", "RHEA:25860"],
)
def test_acid_anhydride_parent_rejects_nucleotide_base_hydrolysis(
    rhea_id: str,
) -> None:
    """Keep the parent direct fallback aligned with the phosphorus child."""
    reaction = _load_rhea_reaction(rhea_id)

    result = HydrolaseActingOnAcidAnhydrides().check_membership(reaction)

    assert result.is_member is False
    assert "nucleotide base" in result.explanation.lower()
