"""Tests for RNA nuclease classification boundaries."""

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.molecules import CHEBI_H2O
from autarch.ontology.rna_nuclease import RNANuclease


def test_rna_nuclease_accepts_rna_chain_hydrolysis() -> None:
    cls = RNANuclease()
    reaction = Reaction(
        left_participants=[
            Participant(name="RNA", polymer_type=PolymerType.RNA),
            Participant(chebi_id=CHEBI_H2O, name="water"),
        ],
        right_participants=[
            Participant(name="5'-RNA fragment", polymer_type=PolymerType.RNA),
            Participant(name="3'-RNA fragment", polymer_type=PolymerType.RNA),
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "rna chain" in result.explanation.lower()


def test_rna_nuclease_rejects_free_ribonucleoside_hydrolysis() -> None:
    cls = RNANuclease()
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id="CHEBI:16335", name="adenosine"),
            Participant(chebi_id=CHEBI_H2O, name="water"),
        ],
        right_participants=[
            Participant(name="D-ribose"),
            Participant(name="adenine"),
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
    assert "rna chain" in result.explanation.lower()


def test_rna_nuclease_rejects_dna_chain_hydrolysis() -> None:
    cls = RNANuclease()
    reaction = Reaction(
        left_participants=[
            Participant(name="DNA", polymer_type=PolymerType.DNA),
            Participant(chebi_id=CHEBI_H2O, name="water"),
        ],
        right_participants=[
            Participant(name="DNA fragment", polymer_type=PolymerType.DNA),
            Participant(chebi_id="CHEBI:16890", name="dAMP"),
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
