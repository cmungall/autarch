"""Focused tests for donor-specific GO classes with support above 10."""

from __future__ import annotations

from pathlib import Path

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction, RheaTerm
from autarch.molecules import CHEBI_GDP, CHEBI_UDP
from autarch.ontology.acetylglucosaminyltransferase_activity import (
    AcetylglucosaminyltransferaseActivity,
)
from autarch.ontology.active_transmembrane_transporter_activity import (
    ActiveTransmembraneTransporterActivity,
)
from autarch.ontology.antiporter_activity import AntiporterActivity
from autarch.ontology.galactosyltransferase_activity import (
    GalactosyltransferaseActivity,
)
from autarch.ontology.glucosyltransferase_activity import (
    GlucosyltransferaseActivity,
)
from autarch.ontology.mannosyltransferase_activity import (
    MannosyltransferaseActivity,
)
from autarch.ontology.secondary_active_transmembrane_transporter_activity import (
    SecondaryActiveTransmembraneTransporterActivity,
)
from autarch.ontology.symporter_activity import SymporterActivity
from autarch.ontology.udp_galactosyltransferase_activity import (
    UDPGalactosyltransferaseActivity,
)
from autarch.ontology.udp_glucosyltransferase_activity import (
    UDPGlucosyltransferaseActivity,
)
from autarch.ontology.udp_glycosyltransferase_activity import (
    UDPGlycosyltransferaseActivity,
)

CHEBI_UDP_GLUCOSE = "CHEBI:18066"
CHEBI_UDP_GALACTOSE = "CHEBI:18307"
CHEBI_UDP_GLCNAC = "CHEBI:57705"
CHEBI_GDP_MANNOSE = "CHEBI:57527"
CHEBI_UDP_MAN_N_ACETYL_URONATE = "CHEBI:70731"
CHEBI_RAFFINOSE = "CHEBI:16634"
CHEBI_SUCROSE = "CHEBI:17992"
CHEBI_GALACTOSYL_RAFFINOSE = "CHEBI:27603"
CHEBI_STACHYOSE = "CHEBI:17164"
CHEBI_GALACTINOL = "CHEBI:17505"
CHEBI_MYO_INOSITOL = "CHEBI:17268"
CHEBI_MONOGALACTOSYL_DIACYLGLYCEROL = "CHEBI:17615"
CHEBI_DIGALACTOSYL_DIACYLGLYCEROL = "CHEBI:87082"
CHEBI_DIACYLGLYCEROL = "CHEBI:17815"
CHEBI_ADP = "CHEBI:456216"
CHEBI_ATP = "CHEBI:30616"
CHEBI_CO2 = "CHEBI:16526"
CHEBI_H2O = "CHEBI:15377"
CHEBI_H_PLUS = "CHEBI:15378"
CHEBI_DIPHOSPHATE = "CHEBI:33019"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_SODIUM = "CHEBI:29101"
CHEBI_GLYCEROL = "CHEBI:17522"


class ParticipantInput(TypedDict, total=False):
    chebi_id: str
    smiles: str
    name: str
    location: str


def _reaction(
    left: list[ParticipantInput],
    right: list[ParticipantInput],
    label: str | None = None,
) -> Reaction:
    kwargs = {}
    if label is not None:
        kwargs["label"] = label
    return Reaction(
        left_participants=[Participant(**participant) for participant in left],
        right_participants=[Participant(**participant) for participant in right],
        **kwargs,
    )


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = RheaTerm.model_validate_json(line)
        if term.rhea_id == rhea_id:
            assert term.reaction is not None
            return term.reaction
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def _glycosyl_transfer(donor_chebi: str, product_chebi: str) -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": donor_chebi, "name": "sugar donor"},
            {"smiles": "Oc1ccccc1", "name": "phenol"},
        ],
        right=[
            {"chebi_id": product_chebi, "name": "released nucleotide"},
            {
                "smiles": "OC[C@H]1O[C@H](Oc2ccccc2)[C@@H](O)[C@H](O)[C@H]1O",
                "name": "aryl glycoside",
            },
        ],
    )


def _symport_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "out",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
        right=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "in",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
    )


def _antiport_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "out",
            },
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
        ],
        right=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "in",
            },
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
        ],
    )


def _primary_active_transport_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "out",
            },
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "in",
            },
            {"chebi_id": CHEBI_ADP, "name": "ADP"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
    )


def _decarboxylation_sodium_translocase() -> Reaction:
    return _reaction(
        left=[
            {"name": "carboxylated acyl-CoA substrate"},
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        right=[
            {"name": "decarboxylated acyl-CoA product"},
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
            {"chebi_id": CHEBI_CO2, "name": "carbon dioxide"},
        ],
    )


def _sucrose_pts_transport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": "CHEBI:64837",
                "name": "N(pros)-phospho-L-histidyl-[protein]",
                "location": "out",
            },
            {"chebi_id": "CHEBI:17992", "name": "sucrose"},
        ],
        right=[
            {
                "chebi_id": "CHEBI:91002",
                "name": "sucrose 6(G)-phosphate",
                "location": "in",
            },
            {"chebi_id": "CHEBI:29979", "name": "L-histidyl-[protein]"},
        ],
        label=(
            "N(pros)-phospho-L-histidyl-[protein](out) + sucrose = "
            "sucrose 6(G)-phosphate(in) + L-histidyl-[protein]"
        ),
    )


def _glycerol_channel() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_GLYCEROL,
                "smiles": "OCC(O)CO",
                "name": "glycerol",
                "location": "in",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_GLYCEROL,
                "smiles": "OCC(O)CO",
                "name": "glycerol",
                "location": "out",
            }
        ],
    )


def test_udp_glycosyltransferase_activity_positive() -> None:
    assert (
        UDPGlycosyltransferaseActivity()
        .check_membership_impl(_glycosyl_transfer(CHEBI_UDP_GLUCOSE, CHEBI_UDP))
        .is_member
        is True
    )


def test_glucosyltransferase_activity_positive() -> None:
    assert (
        GlucosyltransferaseActivity()
        .check_membership_impl(_glycosyl_transfer(CHEBI_UDP_GLUCOSE, CHEBI_UDP))
        .is_member
        is True
    )


def test_glucosyltransferase_accepts_generic_ndp_glucose_transfer() -> None:
    cls = GlucosyltransferaseActivity()
    reaction = _load_rhea_reaction("RHEA:16241")

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_udp_glucosyltransferase_activity_rejects_galactose_donor() -> None:
    cls = UDPGlucosyltransferaseActivity()
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_UDP_GLUCOSE, CHEBI_UDP)
        ).is_member
        is True
    )
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_UDP_GALACTOSE, CHEBI_UDP)
        ).is_member
        is False
    )


def test_galactosyltransferase_activity_positive() -> None:
    assert (
        GalactosyltransferaseActivity()
        .check_membership_impl(_glycosyl_transfer(CHEBI_UDP_GALACTOSE, CHEBI_UDP))
        .is_member
        is True
    )


def test_galactosyltransferase_accepts_raffinose_disproportionation() -> None:
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_RAFFINOSE, "name": "raffinose"},
            {"chebi_id": CHEBI_RAFFINOSE, "name": "raffinose"},
        ],
        right=[
            {
                "chebi_id": CHEBI_GALACTOSYL_RAFFINOSE,
                "name": "galactosylraffinose",
            },
            {"chebi_id": CHEBI_SUCROSE, "name": "sucrose"},
        ],
    )

    result = GalactosyltransferaseActivity().check_membership_impl(reaction)

    assert result.is_member is True
    assert "raffinose" in result.explanation.lower()


def test_galactosyltransferase_accepts_galactinol_oligosaccharide_transfer() -> None:
    cls = GalactosyltransferaseActivity()
    sucrose_reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_GALACTINOL, "name": "galactinol"},
            {"chebi_id": CHEBI_SUCROSE, "name": "sucrose"},
        ],
        right=[
            {"chebi_id": CHEBI_RAFFINOSE, "name": "raffinose"},
            {"chebi_id": CHEBI_MYO_INOSITOL, "name": "myo-inositol"},
        ],
    )
    raffinose_reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_GALACTINOL, "name": "galactinol"},
            {"chebi_id": CHEBI_RAFFINOSE, "name": "raffinose"},
        ],
        right=[
            {"chebi_id": CHEBI_STACHYOSE, "name": "stachyose"},
            {"chebi_id": CHEBI_MYO_INOSITOL, "name": "myo-inositol"},
        ],
    )

    assert cls.check_membership_impl(sucrose_reaction).is_member is True
    assert cls.check_membership_impl(raffinose_reaction).is_member is True


def test_galactosyltransferase_accepts_galactolipid_disproportionation() -> None:
    reaction = _reaction(
        left=[
            {
                "chebi_id": CHEBI_MONOGALACTOSYL_DIACYLGLYCEROL,
                "name": "monogalactosyldiacylglycerol",
            },
            {
                "chebi_id": CHEBI_MONOGALACTOSYL_DIACYLGLYCEROL,
                "name": "monogalactosyldiacylglycerol",
            },
        ],
        right=[
            {
                "chebi_id": CHEBI_DIGALACTOSYL_DIACYLGLYCEROL,
                "name": "digalactosyldiacylglycerol",
            },
            {"chebi_id": CHEBI_DIACYLGLYCEROL, "name": "diacylglycerol"},
        ],
    )

    result = GalactosyltransferaseActivity().check_membership_impl(reaction)

    assert result.is_member is True
    assert "galactolipid" in result.explanation.lower()


def test_galactosyltransferase_rejects_unpaired_galactinol() -> None:
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_GALACTINOL, "name": "galactinol"},
            {"chebi_id": CHEBI_SUCROSE, "name": "sucrose"},
        ],
        right=[
            {"chebi_id": CHEBI_STACHYOSE, "name": "stachyose"},
            {"chebi_id": CHEBI_MYO_INOSITOL, "name": "myo-inositol"},
        ],
    )

    assert (
        GalactosyltransferaseActivity().check_membership_impl(reaction).is_member
        is False
    )


def test_udp_galactosyltransferase_activity_rejects_glucose_donor() -> None:
    cls = UDPGalactosyltransferaseActivity()
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_UDP_GALACTOSE, CHEBI_UDP)
        ).is_member
        is True
    )
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_UDP_GLUCOSE, CHEBI_UDP)
        ).is_member
        is False
    )


def test_acetylglucosaminyltransferase_activity_positive() -> None:
    assert (
        AcetylglucosaminyltransferaseActivity()
        .check_membership_impl(_glycosyl_transfer(CHEBI_UDP_GLCNAC, CHEBI_UDP))
        .is_member
        is True
    )


def test_acetylglucosaminyltransferase_accepts_named_polymer_products() -> None:
    cls = AcetylglucosaminyltransferaseActivity()
    for rhea_id in ["RHEA:21012", "RHEA:16213"]:
        reaction = _load_rhea_reaction(rhea_id)
        assert cls.check_membership_impl(reaction).is_member is True


def test_mannosyltransferase_activity_positive() -> None:
    cls = MannosyltransferaseActivity()
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_GDP_MANNOSE, CHEBI_GDP)
        ).is_member
        is True
    )
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_UDP_MAN_N_ACETYL_URONATE, CHEBI_UDP)
        ).is_member
        is True
    )
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_UDP_GLUCOSE, CHEBI_UDP)
        ).is_member
        is False
    )
    assert (
        cls.check_membership_impl(
            _glycosyl_transfer(CHEBI_GDP_MANNOSE, CHEBI_UDP)
        ).is_member
        is False
    )


def test_symporter_activity_positive() -> None:
    assert (
        SymporterActivity().check_membership_impl(_symport_reaction()).is_member is True
    )


def test_antiporter_activity_positive() -> None:
    assert (
        AntiporterActivity().check_membership_impl(_antiport_reaction()).is_member
        is True
    )


def test_secondary_active_transmembrane_transporter_activity() -> None:
    cls = SecondaryActiveTransmembraneTransporterActivity()
    assert cls.check_membership_impl(_symport_reaction()).is_member is True
    assert cls.check_membership_impl(_antiport_reaction()).is_member is True
    assert (
        cls.check_membership_impl(_primary_active_transport_reaction()).is_member
        is False
    )


def test_active_transmembrane_transporter_activity_accepts_secondary_child() -> None:
    assert (
        ActiveTransmembraneTransporterActivity()
        .check_membership_impl(_symport_reaction())
        .is_member
        is True
    )


def test_active_transmembrane_transporter_activity_accepts_decarboxylation_child() -> (
    None
):
    assert (
        ActiveTransmembraneTransporterActivity()
        .check_membership_impl(_decarboxylation_sodium_translocase())
        .is_member
        is True
    )


def test_active_transmembrane_transporter_activity_accepts_carbohydrate_pts() -> None:
    assert (
        ActiveTransmembraneTransporterActivity()
        .check_membership_impl(_sucrose_pts_transport())
        .is_member
        is True
    )


def test_active_transmembrane_transporter_activity_rejects_passive_carbohydrate_channel() -> (
    None
):
    assert (
        ActiveTransmembraneTransporterActivity()
        .check_membership_impl(_glycerol_channel())
        .is_member
        is False
    )
