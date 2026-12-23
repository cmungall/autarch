"""Focused tests for hydrogen-donor oxidoreductase classification."""

from __future__ import annotations

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS, CHEBI_NADH
from autarch.ontology.oxidoreductase_acting_on_hydrogen import (
    CHEBI_H2,
    OxidoreductaseActingOnHydrogen,
)

CHEBI_DINITROGEN = "CHEBI:17997"
CHEBI_FMN = "CHEBI:58210"
CHEBI_OXIDIZED_2FE2S = "CHEBI:33737"
CHEBI_REDUCED_2FE2S = "CHEBI:33738"


def _p(
    name: str, chebi_id: str | None = None, smiles: str | None = None
) -> Participant:
    return Participant(name=name, chebi_id=chebi_id, smiles=smiles)


def test_accepts_h2_ferredoxin_hydrogenase_without_generic_parent_cofactor() -> None:
    cls = OxidoreductaseActingOnHydrogen()
    reaction = Reaction(
        left_participants=[
            _p("dihydrogen", CHEBI_H2, "[H][H]"),
            _p("oxidized [2Fe-2S]-[ferredoxin]", CHEBI_OXIDIZED_2FE2S),
        ],
        right_participants=[
            _p("reduced [2Fe-2S]-[ferredoxin]", CHEBI_REDUCED_2FE2S),
            _p("H(+)", CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_rejects_nitrogenase_h2_evolution_product() -> None:
    cls = OxidoreductaseActingOnHydrogen()
    reaction = Reaction(
        left_participants=[
            _p("dinitrogen", CHEBI_DINITROGEN, "N#N"),
            _p("NADH", CHEBI_NADH),
        ],
        right_participants=[
            _p("dihydrogen", CHEBI_H2, "[H][H]"),
            _p("FMN", CHEBI_FMN),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_accepts_label_only_h2_donor_side() -> None:
    cls = OxidoreductaseActingOnHydrogen()
    reaction = Reaction(
        left_participants=[_p("methanophenazine")],
        right_participants=[_p("dihydromethanophenazine")],
        label="methanophenazine + dihydrogen = dihydromethanophenazine",
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_rejects_label_only_h2_product_side() -> None:
    cls = OxidoreductaseActingOnHydrogen()
    reaction = Reaction(
        left_participants=[_p("dinitrogen")],
        right_participants=[_p("dihydrogen")],
        label="dinitrogen = dihydrogen + ammonium",
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_h2_suffix_in_compound_name() -> None:
    cls = OxidoreductaseActingOnHydrogen()
    reaction = Reaction(
        left_participants=[_p("prostaglandin H2")],
        right_participants=[_p("prostaglandin D2")],
        label="prostaglandin H2 = prostaglandin D2",
    )

    assert cls.check_membership_impl(reaction).is_member is False
