from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.intramolecular_lyase import IntramolecularLyase


def test_intramolecular_lyase_accepts_muconate_cycloisomerase_with_proton() -> None:
    reaction = Reaction(
        left_participants=[Participant(name="(S)-muconolactone")],
        right_participants=[
            Participant(name="cis,cis-muconate"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
    )

    assert IntramolecularLyase().check_membership(reaction).is_member is True


def test_intramolecular_lyase_accepts_geranyl_bornyl_cyclization() -> None:
    reaction = Reaction(
        left_participants=[Participant(name="(2E)-geranyl diphosphate")],
        right_participants=[Participant(name="(2S,4R)-bornyl diphosphate")],
    )

    assert IntramolecularLyase().check_membership(reaction).is_member is True


def test_intramolecular_lyase_rejects_chorismate_mutase() -> None:
    reaction = Reaction(
        left_participants=[Participant(name="chorismate")],
        right_participants=[Participant(name="prephenate")],
    )

    assert IntramolecularLyase().check_membership(reaction).is_member is False


def test_intramolecular_lyase_rejects_isopentenyl_diphosphate_isomerase() -> None:
    reaction = Reaction(
        left_participants=[Participant(name="isopentenyl diphosphate")],
        right_participants=[Participant(name="dimethylallyl diphosphate")],
    )

    assert IntramolecularLyase().check_membership(reaction).is_member is False
