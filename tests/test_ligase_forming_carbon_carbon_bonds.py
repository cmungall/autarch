"""Focused tests for carbon-carbon bond-forming ligase classification."""

from __future__ import annotations

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.ligase_forming_carbon_carbon_bonds import (
    CHEBI_BICARBONATE,
    LigaseFormingCarbonCarbonBonds,
)

CHEBI_CO2 = "CHEBI:16526"


def _p(
    name: str,
    smiles: str | None = None,
    chebi_id: str | None = None,
    polymer_type: PolymerType | None = None,
) -> Participant:
    return Participant(
        name=name,
        smiles=smiles,
        chebi_id=chebi_id,
        polymer_type=polymer_type,
    )


def test_accepts_atp_dependent_pyruvate_carboxylation() -> None:
    cls = LigaseFormingCarbonCarbonBonds()
    reaction = Reaction(
        left_participants=[
            _p("hydrogencarbonate", chebi_id=CHEBI_BICARBONATE),
            _p("pyruvate", "CC(=O)C(=O)[O-]"),
            _p("ATP", chebi_id=CHEBI_ATP),
        ],
        right_participants=[
            _p("oxaloacetate", "O=C([O-])CC(=O)C(=O)[O-]"),
            _p("ADP", chebi_id=CHEBI_ADP),
            _p("phosphate", chebi_id=CHEBI_PHOSPHATE),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_rejects_carbamoyl_phosphate_synthetase() -> None:
    cls = LigaseFormingCarbonCarbonBonds()
    reaction = Reaction(
        left_participants=[
            _p("hydrogencarbonate", chebi_id=CHEBI_BICARBONATE),
            _p("NH4(+)", chebi_id=CHEBI_NH4),
            _p("ATP", chebi_id=CHEBI_ATP),
        ],
        right_participants=[
            _p("carbamoyl phosphate", "NC(=O)OP(=O)([O-])[O-]"),
            _p("ADP", chebi_id=CHEBI_ADP),
            _p("water", chebi_id=CHEBI_H2O),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_biotin_protein_ligase_label_only_context() -> None:
    cls = LigaseFormingCarbonCarbonBonds()
    reaction = Reaction(
        left_participants=[
            _p("biotin", "O=C1NCC(C2CCCCC2)S1"),
            _p("L-lysyl-[protein]", polymer_type=PolymerType.PROTEIN),
            _p("ATP", chebi_id=CHEBI_ATP),
        ],
        right_participants=[
            _p(
                "N(6)-biotinyl-L-lysyl-[protein]",
                polymer_type=PolymerType.PROTEIN,
            ),
            _p("AMP", chebi_id=CHEBI_AMP),
            _p("diphosphate", chebi_id=CHEBI_DIPHOSPHATE),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_dethiobiotin_synthetase_ring_closure() -> None:
    cls = LigaseFormingCarbonCarbonBonds()
    reaction = Reaction(
        left_participants=[
            _p(
                "(7R,8S)-7,8-diammoniononanoate",
                "[NH3+][C@H](CCCCCC(=O)[O-])[C@H]([NH3+])C",
            ),
            _p("CO2", chebi_id=CHEBI_CO2),
            _p("ATP", chebi_id=CHEBI_ATP),
        ],
        right_participants=[
            _p("dethiobiotin", "O=C1N[C@@H](CCCCC(=O)[O-])C(C)N1"),
            _p("ADP", chebi_id=CHEBI_ADP),
            _p("phosphate", chebi_id=CHEBI_PHOSPHATE),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_biotinyl_protein_carboxylation() -> None:
    cls = LigaseFormingCarbonCarbonBonds()
    reaction = Reaction(
        left_participants=[
            _p("amino acid protein", "*NCCNC(=O)CCCCC1SC2NC(=O)NC12"),
            _p("hydrogencarbonate", chebi_id=CHEBI_BICARBONATE),
            _p("ATP", chebi_id=CHEBI_ATP),
        ],
        right_participants=[
            _p(
                "amino acid protein",
                "*NCCNC(=O)CCCCC1SC2N(C(=O)[O-])C(=O)NC12",
            ),
            _p("ADP", chebi_id=CHEBI_ADP),
            _p("phosphate", chebi_id=CHEBI_PHOSPHATE),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_carboxyamino_phosphoribosylimidazole_ligase() -> None:
    cls = LigaseFormingCarbonCarbonBonds()
    reaction = Reaction(
        left_participants=[
            _p(
                "amino phosphoribosyl imidazole",
                "NC1=C[NH+]=CN1C1OC(COP(=O)([O-])[O-])C(O)C1O",
            ),
            _p("hydrogencarbonate", chebi_id=CHEBI_BICARBONATE),
            _p("ATP", chebi_id=CHEBI_ATP),
        ],
        right_participants=[
            _p(
                "carboxylatoamino phosphoribosyl imidazole",
                "O=C([O-])NC1=CN=CN1C1OC(COP(=O)([O-])[O-])C(O)C1O",
            ),
            _p("ADP", chebi_id=CHEBI_ADP),
            _p("phosphate", chebi_id=CHEBI_PHOSPHATE),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False
