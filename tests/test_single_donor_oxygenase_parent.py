"""Focused tests for the single-donor molecular oxygenase parent."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.dioxygenase import Dioxygenase
from autarch.ontology.oxidoreductase_acting_on_single_donors_with_incorporation_of_molecular_oxygen import (
    OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygen as SingleDonorOxygenase,
)
from autarch.ontology.oxidoreductase_acting_on_single_donors_with_incorporation_of_molecular_oxygen_incorporation_of_two_atoms_of_oxygen import (
    OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfTwoAtomsOfOxygen as TwoAtomOxygenase,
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
        "RHEA:10548",
        "RHEA:10712",
        "RHEA:12877",
        "RHEA:14413",
        "RHEA:26023",
        "RHEA:27345",
        "RHEA:31523",
    ],
)
def test_single_donor_oxygenase_parent_accepts_child_contexts(
    rhea_id: str,
) -> None:
    """Accept parent positives already recognized by curated child branches."""
    reaction = _load_rhea_reaction(rhea_id)
    assert SingleDonorOxygenase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:30331",
        "RHEA:32443",
        "RHEA:34631",
        "RHEA:35739",
    ],
)
def test_two_atom_oxygenase_rejects_iron_sulfur_carrier_pairs(
    rhea_id: str,
) -> None:
    """Reject oxygenases that use ferredoxin or adrenodoxin as a paired donor."""
    reaction = _load_rhea_reaction(rhea_id)
    assert TwoAtomOxygenase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:16189",
        "RHEA:19445",
        "RHEA:21376",
    ],
)
def test_two_atom_oxygenase_accepts_decarboxylating_dioxygenases(
    rhea_id: str,
) -> None:
    """Count oxygen incorporated into CO2 for oxidative decarboxylations."""
    reaction = _load_rhea_reaction(rhea_id)

    result = TwoAtomOxygenase().check_membership(reaction)

    assert result.is_member is True
    assert "decarboxylating" in result.explanation.lower()


@pytest.mark.parametrize("rhea_id", ["RHEA:17961", "RHEA:32307"])
def test_oxygenase_parents_accept_arachidonate_leukotriene_contexts(
    rhea_id: str,
) -> None:
    """Promote curated arachidonate 5-lipoxygenase rows into oxygenase parents."""
    reaction = _load_rhea_reaction(rhea_id)

    for cls in (SingleDonorOxygenase, TwoAtomOxygenase, Dioxygenase):
        result = cls().check_membership(reaction)
        assert result.is_member is True
        assert "arachidonate" in result.explanation.lower()


def test_arachidonate_parent_delegation_rejects_c18_allene_oxide_boundary() -> None:
    """Do not generalize leukotriene delegation to adjacent C18 hydroperoxides."""
    reaction = _load_rhea_reaction("RHEA:25074")

    for cls in (SingleDonorOxygenase, TwoAtomOxygenase, Dioxygenase):
        assert cls().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:12981", "RHEA:13957", "RHEA:21404"])
def test_oxygenase_parents_accept_inorganic_sulfur_oxygenations(
    rhea_id: str,
) -> None:
    """Accept sulfite/chlorite-forming single-donor oxygenations."""
    reaction = _load_rhea_reaction(rhea_id)

    for cls in (SingleDonorOxygenase, TwoAtomOxygenase, Dioxygenase):
        result = cls().check_membership(reaction)
        assert result.is_member is True
        assert (
            "sulfite" in result.explanation.lower()
            or "chlorite" in result.explanation.lower()
        )


@pytest.mark.parametrize("rhea_id", ["RHEA:15909", "RHEA:23064"])
def test_inorganic_sulfur_branch_rejects_coupled_oxygenase_contexts(
    rhea_id: str,
) -> None:
    """Keep 2-oxoglutarate and reduced-flavin sulfonate oxygenases separate."""
    reaction = _load_rhea_reaction(rhea_id)

    for cls in (SingleDonorOxygenase, TwoAtomOxygenase):
        assert cls().check_membership(reaction).is_member is False


def test_inorganic_sulfur_branch_leaves_two_o2_carotenoid_boundary_out() -> None:
    """Do not fold multi-O2 carotenoid cleavage into the inorganic branch."""
    reaction = _load_rhea_reaction("RHEA:34403")

    for cls in (SingleDonorOxygenase, TwoAtomOxygenase, Dioxygenase):
        assert cls().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:14765",
        "RHEA:22620",
    ],
)
def test_two_atom_oxygenase_rejects_adjacent_co2_forming_oxidations(
    rhea_id: str,
) -> None:
    """Do not treat luminescence or oxidative deamination as 1.13.11 chemistry."""
    reaction = _load_rhea_reaction(rhea_id)

    assert TwoAtomOxygenase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:30331",
        "RHEA:32443",
        "RHEA:34631",
        "RHEA:35739",
    ],
)
def test_single_donor_oxygenase_parent_rejects_iron_sulfur_carrier_pairs(
    rhea_id: str,
) -> None:
    """Do not let child delegation admit paired-donor iron-sulfur oxygenases."""
    reaction = _load_rhea_reaction(rhea_id)
    assert SingleDonorOxygenase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:16709",
        "RHEA:33279",
        "RHEA:34331",
    ],
)
def test_single_donor_oxygenase_parent_rejects_external_oxygenase_donors(
    rhea_id: str,
) -> None:
    """Reject paired-donor oxygenases before the legacy text fallback."""
    reaction = _load_rhea_reaction(rhea_id)
    assert SingleDonorOxygenase().check_membership(reaction).is_member is False
