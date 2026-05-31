"""Regression tests for the broad paired-donor oxygenase parent."""

import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_O2
from autarch.ontology.oxidoreductase_acting_on_paired_donors_with_incorporation_or_reduction_of_molecular_oxygen import (
    OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        term = json.loads(line)
        if term["rhea_id"] == rhea_id:
            reaction = term["reaction"]
            return Reaction(
                left_participants=[
                    _participant_with_cached_smiles(participant, chebi_to_smiles)
                    for participant in reaction["left_participants"]
                ],
                right_participants=[
                    _participant_with_cached_smiles(participant, chebi_to_smiles)
                    for participant in reaction["right_participants"]
                ],
                label=term.get("label", ""),
            )
    raise AssertionError(f"RHEA reaction not found: {rhea_id}")


def _participant_with_cached_smiles(
    participant: dict[str, object],
    chebi_to_smiles: dict[str, str],
) -> Participant:
    participant_data = dict(participant)
    chebi_id = participant_data.get("chebi_id")
    if (
        participant_data.get("smiles") is None
        and isinstance(chebi_id, str)
        and chebi_id in chebi_to_smiles
    ):
        participant_data["smiles"] = chebi_to_smiles[chebi_id]
    return Participant.model_validate(participant_data)


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11968",
        "RHEA:11984",
        "RHEA:12677",
        "RHEA:14193",
        "RHEA:23728",
    ],
)
def test_generic_ah2_a_oxygenases_match_paired_donor_parent(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert result.is_member, result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:16709", "RHEA:18201", "RHEA:20273"])
def test_tetrahydrobiopterin_oxygenases_match_paired_donor_parent(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert result.is_member, result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:19117", "RHEA:21452"])
def test_ascorbate_oxygenases_match_paired_donor_parent(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert result.is_member, result.explanation


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11004",
        "RHEA:19457",
        "RHEA:31271",
        "RHEA:31571",
        "RHEA:34307",
        "RHEA:34311",
        "RHEA:34327",
        "RHEA:34331",
    ],
)
def test_nadph_aromatic_leaving_group_oxygenases_match_paired_donor_parent(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert result.is_member, result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:12384", "RHEA:19901", "RHEA:20617"])
def test_hydrogen_peroxide_oxidases_do_not_match_paired_donor_parent(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert not result.is_member


def test_nadph_leaving_group_fallback_requires_aromatic_substrate() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="propanoate", smiles="CCC(=O)[O-]"),
            Participant(chebi_id="CHEBI:57945", name="NADH", smiles="C1=CN=CC=C1"),
            Participant(chebi_id=CHEBI_O2, name="O2", smiles="O=O"),
        ],
        right_participants=[
            Participant(name="ethanol", smiles="CCO"),
            Participant(chebi_id="CHEBI:16526", name="CO2", smiles="O=C=O"),
            Participant(chebi_id="CHEBI:57540", name="NAD(+)", smiles="C1=CC=NC=C1"),
            Participant(chebi_id=CHEBI_H2O, name="H2O", smiles="[H]O[H]"),
        ],
        label="propanoate + NADH + O2 = ethanol + CO2 + NAD(+) + H2O",
    )

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert not result.is_member


def test_generic_ah2_a_fallback_requires_oxygenated_product() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="ethane", smiles="CC"),
            Participant(name="AH2"),
            Participant(chebi_id=CHEBI_O2, name="O2", smiles="O=O"),
        ],
        right_participants=[
            Participant(name="ethane", smiles="CC"),
            Participant(name="A"),
            Participant(chebi_id=CHEBI_H2O, name="H2O", smiles="[H]O[H]"),
        ],
        label="ethane + AH2 + O2 = ethane + A + H2O",
    )

    result = OxidoreductaseActingOnPairedDonorsWithIncorporationOrReductionOfMolecularOxygen().check_membership(
        reaction
    )

    assert not result.is_member
