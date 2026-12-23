"""Focused tests for EC 4.1.99 carbon-carbon lyase residual contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.carbon_carbon_lyase import CarbonCarbonLyase
from autarch.ontology.other_carbon_carbon_lyases import OtherCarbonCarbonLyases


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


def test_other_carbon_carbon_lyase_accepts_hydrocarbon_fumarate_addition() -> None:
    """Accept hydrocarbon addition across fumarate to an alkylsuccinate."""
    reaction = _load_rhea_reaction("RHEA:10416")

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:30059"])
def test_other_carbon_carbon_lyase_rejects_fumarate_redox_boundaries(
    rhea_id: str,
) -> None:
    """Fumarate as redox acceptor is not hydrocarbon addition chemistry."""
    reaction = _load_rhea_reaction(rhea_id)

    result = OtherCarbonCarbonLyases().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:19553", "RHEA:21704"])
def test_other_carbon_carbon_lyase_accepts_aromatic_amino_acid_eliminations(
    rhea_id: str,
) -> None:
    """Accept tryptophanase/tyrosine phenol-lyase aromatic C-C cleavage."""
    reaction = _load_rhea_reaction(rhea_id)

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11268"])
def test_other_carbon_carbon_lyase_rejects_non_aromatic_amino_acid_boundaries(
    rhea_id: str,
) -> None:
    """Reject non-aromatic sulfur elimination chemistry."""
    reaction = _load_rhea_reaction(rhea_id)

    result = OtherCarbonCarbonLyases().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:21440", "RHEA:30415"])
def test_other_carbon_carbon_lyase_accepts_aldehyde_deformylating_oxygenase(
    rhea_id: str,
) -> None:
    """Accept aldehyde deformylation to alkane plus formate."""
    reaction = _load_rhea_reaction(rhea_id)

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


def test_other_carbon_carbon_lyase_accepts_ketose_phosphate_formate_cleavage() -> None:
    """Accept ketose phosphate C-C cleavage to a smaller phosphate plus formate."""
    reaction = _load_rhea_reaction("RHEA:18457")

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


def test_other_carbon_carbon_lyase_accepts_dna_photolyase_repair() -> None:
    """Accept DNA photolyase cyclobutane dimer cleavage."""
    reaction = _load_rhea_reaction("RHEA:10672")

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


def test_other_carbon_carbon_lyase_accepts_radical_sam_tyrosine_lyase() -> None:
    """Accept radical-SAM tyrosine C-C cleavage to p-cresol."""
    reaction = _load_rhea_reaction("RHEA:26361")

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


def test_other_carbon_carbon_lyase_accepts_radical_sam_air_lyase() -> None:
    """Accept radical-SAM AIR lyase formate/CO cleavage."""
    reaction = _load_rhea_reaction("RHEA:24840")

    other = OtherCarbonCarbonLyases().check_membership(reaction)
    parent = CarbonCarbonLyase().check_membership(reaction)

    assert OtherCarbonCarbonLyases.supports_evaluation(reaction) is True
    assert other.is_member is True
    assert parent.is_member is True


def test_other_carbon_carbon_lyase_rejects_oxygenase_decarboxylation() -> None:
    """O2-coupled CO2 release is not aldehyde deformylation."""
    reaction = _load_rhea_reaction("RHEA:34807")

    result = OtherCarbonCarbonLyases().check_membership(reaction)

    assert result.is_member is False
