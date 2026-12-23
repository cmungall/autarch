from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_O2
from autarch.ontology.biochemical_context_utils import is_steroid_like
from autarch.ontology.steroid_hydroxylase_activity import SteroidHydroxylaseActivity


PROGESTERONE = (
    "[H][C@@]12CCC3=CC(=O)CC[C@]3(C)[C@@]1([H])CC[C@]1(C)[C@H](CC[C@@]21[H])C(C)=O"
)
TESTOLOLACTONE = (
    "[H][C@@]12CCC3=CC(=O)CC[C@]3(C)[C@@]1([H])CC[C@]1(C)OC(=O)CC[C@@]21[H]"
)
CALCIOL = (
    r"[H][C@@]1(CC[C@]2([H])[C@]1(C)CCC\C2=C/C=C1/C[C@@H](O)"
    r"CCC1=C)[C@H](C)CCCC(C)C"
)
CALCIDIOL = (
    r"[H][C@@]1(CC[C@]2([H])[C@]1(C)CCC\C2=C/C=C1/C[C@@H](O)"
    r"CCC1=C)[C@H](C)CCCC(C)(C)O"
)
DIHYDROCHELIRUBINE = "COc1cc2OCOc2c2CN(C)c3c(ccc4cc5OCOc5cc34)-c12"
HYDROXYDIHYDROCHELIRUBINE = "COc1cc2OCOc2c2CN(C)c3c(cc(O)c4cc5OCOc5cc34)-c12"
ENT_KAURENE = "[H][C@]12CC[C@@]34C[C@@H](CC[C@@]3([H])[C@]1(C)CCCC2(C)C)C(=C)C4"


def _participant(name: str, smiles: str) -> Participant:
    return Participant(name=name, smiles=smiles)


def test_steroid_context_accepts_steroid_and_lactone_nuclei() -> None:
    assert is_steroid_like(_participant("progesterone", PROGESTERONE)) is True
    assert is_steroid_like(_participant("testololactone", TESTOLOLACTONE)) is True


def test_steroid_context_accepts_secosterol_vitamin_d_nucleus() -> None:
    assert is_steroid_like(_participant("calciol", CALCIOL)) is True


def test_steroid_context_rejects_nitrogenous_polycycle() -> None:
    assert (
        is_steroid_like(_participant("dihydrochelirubine", DIHYDROCHELIRUBINE)) is False
    )


def test_steroid_context_rejects_bridged_diterpene_nucleus() -> None:
    assert is_steroid_like(_participant("ent-kaurene", ENT_KAURENE)) is False


def test_steroid_hydroxylase_accepts_secosterol_hydroxylation() -> None:
    reaction = Reaction(
        left_participants=[
            _participant("calciol", CALCIOL),
            Participant(chebi_id=CHEBI_O2, name="O2"),
        ],
        right_participants=[
            _participant("calcidiol", CALCIDIOL),
            Participant(chebi_id=CHEBI_H2O, name="H2O"),
        ],
    )

    assert SteroidHydroxylaseActivity().check_membership(reaction).is_member is True


def test_steroid_hydroxylase_rejects_alkaloid_hydroxylation() -> None:
    reaction = Reaction(
        left_participants=[
            _participant("dihydrochelirubine", DIHYDROCHELIRUBINE),
            Participant(chebi_id=CHEBI_O2, name="O2"),
        ],
        right_participants=[
            _participant("12-hydroxydihydrochelirubine", HYDROXYDIHYDROCHELIRUBINE),
            Participant(chebi_id=CHEBI_H2O, name="H2O"),
        ],
    )

    assert SteroidHydroxylaseActivity().check_membership(reaction).is_member is False
