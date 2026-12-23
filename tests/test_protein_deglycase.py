"""Tests for ProteinDeglycase classifier (EC 3.5.1.124, GO:0036524)."""

from pathlib import Path
import json

import pytest

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.io import load_reaction_from_yaml
from autarch.ontology import ProteinDeglycase

TEST_DATA_DIR = Path(__file__).parent / "input"


def _load_cached_rhea_reaction(rhea_id: str) -> Reaction:
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue

        reaction = term["reaction"]
        left_participants = [
            _participant_from_cache(participant, chebi_to_smiles)
            for participant in reaction["left_participants"]
        ]
        right_participants = [
            _participant_from_cache(participant, chebi_to_smiles)
            for participant in reaction["right_participants"]
        ]
        return Reaction(
            left_participants=left_participants,
            right_participants=right_participants,
            label=term.get("label", ""),
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def _participant_from_cache(
    participant: dict[str, object],
    chebi_to_smiles: dict[str, str],
) -> Participant:
    chebi_id = participant.get("chebi_id")
    chebi_id_str = chebi_id if isinstance(chebi_id, str) else None
    smiles = participant.get("smiles") or (
        chebi_to_smiles.get(chebi_id_str) if chebi_id_str else None
    )
    inchi_value = participant.get("inchi")
    location_value = participant.get("location")
    name_value = participant.get("name")
    polymer_type_value = participant.get("polymer_type")
    return Participant(
        chebi_id=chebi_id_str,
        smiles=smiles if isinstance(smiles, str) else None,
        inchi=inchi_value if isinstance(inchi_value, str) else None,
        location=location_value if isinstance(location_value, str) else None,
        name=name_value if isinstance(name_value, str) else None,
        polymer_type=PolymerType(polymer_type_value)
        if isinstance(polymer_type_value, str)
        else None,
    )


class TestProteinDeglycase:
    """Test protein deglycase classification."""

    @pytest.fixture
    def classifier(self):
        """Create a protein deglycase classifier instance."""
        return ProteinDeglycase()

    def test_methylglyoxal_removal_from_lysine(self, classifier):
        """Test RHEA:49552 - methylglyoxal removal from lysine."""
        reaction = load_reaction_from_yaml(
            TEST_DATA_DIR / "rhea_49552_deglycase_lysine.yaml"
        )
        result = classifier.check_membership_impl(reaction)

        assert result.is_member, (
            f"Should classify methylglyoxal removal as deglycase: {result.explanation}"
        )
        # Check explanation mentions deglycase or glycation
        assert (
            "deglycase" in result.explanation.lower()
            or "glycation" in result.explanation.lower()
        )

    def test_glyoxal_removal_from_lysine(self, classifier):
        """Test RHEA:57192 - glyoxal removal from lysine."""
        reaction = load_reaction_from_yaml(
            TEST_DATA_DIR / "rhea_57192_deglycase_glycolate.yaml"
        )
        result = classifier.check_membership_impl(reaction)

        assert result.is_member, (
            f"Should classify glyoxal removal as deglycase: {result.explanation}"
        )
        assert (
            "glyoxal" in result.explanation.lower()
            or "deglycase" in result.explanation.lower()
        )
        assert "glycolate" in result.explanation.lower()

    def test_regular_hydrolysis_not_deglycase(self, classifier):
        """Test that regular protein hydrolysis is NOT deglycase."""
        reaction = load_reaction_from_yaml(TEST_DATA_DIR / "protease.yaml")
        result = classifier.check_membership_impl(reaction)

        assert not result.is_member, (
            f"Regular proteolysis should NOT be deglycase: {result.explanation}"
        )

    def test_ester_hydrolysis_not_deglycase(self, classifier):
        """Test that ester hydrolysis is NOT deglycase."""
        reaction = load_reaction_from_yaml(TEST_DATA_DIR / "ester_hydrolysis.yaml")
        result = classifier.check_membership_impl(reaction)

        assert not result.is_member, (
            f"Ester hydrolysis should NOT be deglycase: {result.explanation}"
        )

    @pytest.mark.parametrize("rhea_id", ["RHEA:27754", "RHEA:14885", "RHEA:47964"])
    def test_non_glyoxal_protein_or_small_molecule_hydrolysis_not_deglycase(
        self,
        classifier,
        rhea_id,
    ):
        """Lactate/glycolate or modified protein hydrolysis alone is not deglycase."""
        reaction = _load_cached_rhea_reaction(rhea_id)
        result = classifier.check_membership_impl(reaction)

        assert not result.is_member, (
            f"Non-glyoxal deglycase-like hydrolysis should not match: {result.explanation}"
        )
