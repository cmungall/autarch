"""Tests for carbon-halide lyase family contexts."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_NH4
from autarch.ontology.carbon_halide_lyase import CarbonHalideLyase

CHEBI_CHLORIDE = "CHEBI:17996"
CHEBI_FORMALDEHYDE = "CHEBI:16842"
CHEBI_PYRUVATE = "CHEBI:15361"


def test_carbon_halide_lyase_accepts_chloroalanine_elimination() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="3-chloro-D-alanine zwitterion"),
            Participant(chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_CHLORIDE),
            Participant(chebi_id=CHEBI_PYRUVATE, name="pyruvate"),
            Participant(chebi_id=CHEBI_NH4),
        ],
    )

    assert CarbonHalideLyase().check_membership_impl(reaction).is_member is True


def test_carbon_halide_lyase_accepts_dichloromethane_lyase() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="dichloromethane"),
            Participant(chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_FORMALDEHYDE, name="formaldehyde"),
            Participant(chebi_id=CHEBI_CHLORIDE),
            Participant(chebi_id=CHEBI_CHLORIDE),
        ],
    )

    assert CarbonHalideLyase().check_membership_impl(reaction).is_member is True


def test_carbon_halide_lyase_rejects_hydrolytic_haloalkane_dehalogenase() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="1,2-dichloroethane"),
            Participant(chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            Participant(name="2-chloroethanol"),
            Participant(chebi_id=CHEBI_CHLORIDE),
        ],
    )

    assert CarbonHalideLyase().check_membership_impl(reaction).is_member is False


def test_carbon_halide_lyase_rejects_chloride_transport() -> None:
    reaction = Reaction(
        left_participants=[Participant(chebi_id=CHEBI_CHLORIDE, location="in")],
        right_participants=[Participant(chebi_id=CHEBI_CHLORIDE, location="out")],
    )

    assert CarbonHalideLyase().check_membership_impl(reaction).is_member is False
