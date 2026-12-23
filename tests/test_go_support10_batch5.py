"""Focused tests for additional transport GO classes with support above 10."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.ontology.atpase_coupled_monoatomic_cation_transmembrane_transporter_activity import (
    ATPaseCoupledMonoatomicCationTransmembraneTransporterActivity,
)
from autarch.ontology.metal_cation_monoatomic_cation_antiporter_activity import (
    MetalCationMonoatomicCationAntiporterActivity,
)
from autarch.ontology.monoatomic_cation_transmembrane_transporter_activity import (
    MonoatomicCationTransmembraneTransporterActivity,
)
from autarch.ontology.monoatomic_ion_transmembrane_transporter_activity import (
    MonoatomicIonTransmembraneTransporterActivity,
)
from autarch.ontology.monosaccharide_transmembrane_transporter_activity import (
    MonosaccharideTransmembraneTransporterActivity,
)
from autarch.ontology.solute_proton_symporter_activity import (
    SoluteProtonSymporterActivity,
)
from autarch.ontology.sugar_transmembrane_transporter_activity import (
    SugarTransmembraneTransporterActivity,
)
from autarch.ontology.sulfur_compound_transmembrane_transporter_activity import (
    SulfurCompoundTransmembraneTransporterActivity,
)
from autarch.ontology.transmembrane_transporter_activity import TransmembraneTransporterActivity
from autarch.ontology.transporter_activity import TransporterActivity

CHEBI_ADP = "CHEBI:456216"
CHEBI_ATP = "CHEBI:30616"
CHEBI_GLUCOSE = "CHEBI:4167"
CHEBI_H2O = "CHEBI:15377"
CHEBI_H_PLUS = "CHEBI:15378"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_PHOSPHATE = "CHEBI:43474"
CHEBI_SODIUM = "CHEBI:29101"
CHEBI_FERROUS = "CHEBI:29033"
CHEBI_POTASSIUM = "CHEBI:29103"
CHEBI_CALCIUM = "CHEBI:29108"
CHEBI_CHLORIDE = "CHEBI:17996"
CHEBI_SULFATE = "CHEBI:16189"
CHEBI_ALLOSE = "CHEBI:40822"
CHEBI_DEHYDROGLUCONATE = "CHEBI:57990"
CHEBI_FUCOSE = "CHEBI:2181"
CHEBI_MALTOSE = "CHEBI:140774"
CHEBI_MALATE = "CHEBI:15589"


class ParticipantInput(TypedDict, total=False):
    chebi_id: str
    smiles: str
    name: str
    location: str


def _reaction(
    left: list[ParticipantInput], right: list[ParticipantInput], label: str | None = None
) -> Reaction:
    kwargs = {}
    if label is not None:
        kwargs["label"] = label
    return Reaction(
        left_participants=[Participant(**participant) for participant in left],
        right_participants=[Participant(**participant) for participant in right],
        **kwargs,
    )


def _atpase_cation_transport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
            {"chebi_id": CHEBI_ADP, "name": "ADP"},
            {"chebi_id": CHEBI_PHOSPHATE, "name": "phosphate"},
        ],
    )


def _proton_symport() -> Reaction:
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


def _glucose_transport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_GLUCOSE,
                "smiles": "OC[C@H]1O[C@H](O)[C@@H](O)[C@H](O)C1",
                "name": "D-glucose",
                "location": "out",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_GLUCOSE,
                "smiles": "OC[C@H]1O[C@H](O)[C@@H](O)[C@H](O)C1",
                "name": "D-glucose",
                "location": "in",
            }
        ],
    )


def _fucose_proton_symport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_FUCOSE,
                "smiles": "C[C@@H]1OC(O)[C@@H](O)[C@H](O)[C@@H]1O",
                "name": "L-fucopyranose",
                "location": "in",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
        right=[
            {
                "chebi_id": CHEBI_FUCOSE,
                "smiles": "C[C@@H]1OC(O)[C@@H](O)[C@H](O)[C@@H]1O",
                "name": "L-fucopyranose",
                "location": "out",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
    )


def _allose_transport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_ALLOSE,
                "smiles": "[H]C(=O)[C@H](O)[C@H](O)[C@H](O)[C@H](O)CO",
                "name": "aldehydo-D-allose",
                "location": "out",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_ALLOSE,
                "smiles": "[H]C(=O)[C@H](O)[C@H](O)[C@H](O)[C@H](O)CO",
                "name": "aldehydo-D-allose",
                "location": "in",
            }
        ],
    )


def _dehydrogluconate_proton_symport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_DEHYDROGLUCONATE,
                "smiles": "O=C([O-])C(=O)C[C@H](O)[C@H](O)CO",
                "name": "2-dehydro-3-deoxy-D-gluconate",
                "location": "in",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
        right=[
            {
                "chebi_id": CHEBI_DEHYDROGLUCONATE,
                "smiles": "O=C([O-])C(=O)C[C@H](O)[C@H](O)CO",
                "name": "2-dehydro-3-deoxy-D-gluconate",
                "location": "out",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
    )


def _maltose_transport() -> Reaction:
    maltose_smiles = (
        "OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)"
        "[C@H](O)[C@@H](O)[C@@H]1O"
    )
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_MALTOSE,
                "smiles": maltose_smiles,
                "name": "D-maltose",
                "location": "in",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_MALTOSE,
                "smiles": maltose_smiles,
                "name": "D-maltose",
                "location": "out",
            }
        ],
    )


def _malate_proton_symport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_MALATE,
                "smiles": "O=C([O-])C[C@H](O)C(=O)[O-]",
                "name": "(S)-malate(2-)",
                "location": "in",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
        right=[
            {
                "chebi_id": CHEBI_MALATE,
                "smiles": "O=C([O-])C[C@H](O)C(=O)[O-]",
                "name": "(S)-malate(2-)",
                "location": "out",
            },
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
    )


def _sulfur_transport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "out",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "in",
            }
        ],
    )


def _metal_antiport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_FERROUS, "name": "Fe2+", "location": "out"},
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
        ],
        right=[
            {"chebi_id": CHEBI_FERROUS, "name": "Fe2+", "location": "in"},
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
        ],
    )


def _sodium_proton_antiport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
        right=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
    )


def _calcium_sodium_antiport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_CALCIUM, "name": "calcium(2+)", "location": "in"},
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
        ],
        right=[
            {"chebi_id": CHEBI_CALCIUM, "name": "calcium(2+)", "location": "out"},
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
        ],
    )


def _potassium_proton_antiport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_POTASSIUM, "name": "potassium ion", "location": "in"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
        right=[
            {"chebi_id": CHEBI_POTASSIUM, "name": "potassium ion", "location": "out"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
    )


def _sodium_methionine_antiport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "out",
            },
        ],
        right=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "in",
            },
        ],
    )


def _sodium_methionine_symport() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "in"},
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "in",
            },
        ],
        right=[
            {"chebi_id": CHEBI_SODIUM, "name": "sodium ion", "location": "out"},
            {
                "chebi_id": CHEBI_METHIONINE,
                "smiles": "CSCC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-methionine",
                "location": "out",
            },
        ],
    )


def _potassium_uniport() -> Reaction:
    return _reaction(
        left=[{"chebi_id": CHEBI_POTASSIUM, "name": "potassium ion", "location": "in"}],
        right=[{"chebi_id": CHEBI_POTASSIUM, "name": "potassium ion", "location": "out"}],
    )


def _calcium_uniport() -> Reaction:
    return _reaction(
        left=[{"chebi_id": CHEBI_CALCIUM, "name": "calcium(2+)", "location": "in"}],
        right=[{"chebi_id": CHEBI_CALCIUM, "name": "calcium(2+)", "location": "out"}],
    )


def _chloride_uniport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_CHLORIDE,
                "smiles": "[Cl-]",
                "name": "chloride",
                "location": "in",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_CHLORIDE,
                "smiles": "[Cl-]",
                "name": "chloride",
                "location": "out",
            }
        ],
    )


def _sulfate_uniport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_SULFATE,
                "smiles": "[O-]S([O-])(=O)=O",
                "name": "sulfate",
                "location": "in",
            }
        ],
        right=[
            {
                "chebi_id": CHEBI_SULFATE,
                "smiles": "[O-]S([O-])(=O)=O",
                "name": "sulfate",
                "location": "out",
            }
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


def _sorbose_pts_transport() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": "CHEBI:13172",
                "name": "keto-L-sorbose",
                "location": "out",
            },
            {
                "chebi_id": "CHEBI:64837",
                "name": "N(pros)-phospho-L-histidyl-[protein]",
            },
        ],
        right=[
            {
                "chebi_id": "CHEBI:137409",
                "name": "L-sorbose 1-phosphate",
                "location": "in",
            },
            {"chebi_id": "CHEBI:29979", "name": "L-histidyl-[protein]"},
        ],
        label=(
            "keto-L-sorbose(out) + N(pros)-phospho-L-histidyl-[protein] = "
            "L-sorbose 1-phosphate(in) + L-histidyl-[protein]"
        ),
    )


def test_atpase_coupled_monoatomic_cation_transmembrane_transporter_activity_positive() -> None:
    assert ATPaseCoupledMonoatomicCationTransmembraneTransporterActivity().check_membership_impl(
        _atpase_cation_transport()
    ).is_member is True


def test_solute_proton_symporter_activity_positive() -> None:
    assert SoluteProtonSymporterActivity().check_membership_impl(_proton_symport()).is_member is True


def test_sugar_transmembrane_transporter_activity_positive() -> None:
    assert SugarTransmembraneTransporterActivity().check_membership_impl(_glucose_transport()).is_member is True


def test_sugar_transmembrane_transporter_activity_accepts_proton_coupled_fucose() -> None:
    result = SugarTransmembraneTransporterActivity().check_membership_impl(
        _fucose_proton_symport()
    )
    assert result.is_member is True


def test_sugar_transmembrane_transporter_activity_accepts_open_chain_allose() -> None:
    result = SugarTransmembraneTransporterActivity().check_membership_impl(
        _allose_transport()
    )
    assert result.is_member is True


def test_sugar_transmembrane_transporter_activity_accepts_sugar_acid_derivative() -> None:
    result = SugarTransmembraneTransporterActivity().check_membership_impl(
        _dehydrogluconate_proton_symport()
    )
    assert result.is_member is True


def test_sugar_transmembrane_transporter_activity_accepts_sorbose_pts() -> None:
    result = SugarTransmembraneTransporterActivity().check_membership_impl(
        _sorbose_pts_transport()
    )
    assert result.is_member is True


def test_sugar_transmembrane_transporter_activity_rejects_maltose() -> None:
    result = SugarTransmembraneTransporterActivity().check_membership_impl(
        _maltose_transport()
    )
    assert result.is_member is False


def test_monosaccharide_transmembrane_transporter_accepts_proton_coupled_fucose() -> None:
    result = MonosaccharideTransmembraneTransporterActivity().check_membership_impl(
        _fucose_proton_symport()
    )
    assert result.is_member is True


def test_monosaccharide_transmembrane_transporter_accepts_sugar_acid_derivative() -> None:
    result = MonosaccharideTransmembraneTransporterActivity().check_membership_impl(
        _dehydrogluconate_proton_symport()
    )
    assert result.is_member is True


def test_monosaccharide_transmembrane_transporter_accepts_sorbose_pts() -> None:
    result = MonosaccharideTransmembraneTransporterActivity().check_membership_impl(
        _sorbose_pts_transport()
    )
    assert result.is_member is True


def test_monosaccharide_transmembrane_transporter_rejects_maltose() -> None:
    result = MonosaccharideTransmembraneTransporterActivity().check_membership_impl(
        _maltose_transport()
    )
    assert result.is_member is False


def test_sugar_transmembrane_transporter_activity_rejects_dicarboxylate() -> None:
    result = SugarTransmembraneTransporterActivity().check_membership_impl(
        _malate_proton_symport()
    )
    assert result.is_member is False


def test_sulfur_compound_transmembrane_transporter_activity_positive() -> None:
    assert SulfurCompoundTransmembraneTransporterActivity().check_membership_impl(_sulfur_transport()).is_member is True


def test_metal_cation_monoatomic_cation_antiporter_activity_positive() -> None:
    assert MetalCationMonoatomicCationAntiporterActivity().check_membership_impl(_metal_antiport()).is_member is True


def test_metal_cation_monoatomic_cation_antiporter_activity_accepts_sodium_proton() -> None:
    assert (
        MetalCationMonoatomicCationAntiporterActivity().check_membership_impl(
            _sodium_proton_antiport()
        ).is_member
        is True
    )


def test_metal_cation_monoatomic_cation_antiporter_activity_accepts_calcium_sodium() -> None:
    assert (
        MetalCationMonoatomicCationAntiporterActivity().check_membership_impl(
            _calcium_sodium_antiport()
        ).is_member
        is True
    )


def test_metal_cation_monoatomic_cation_antiporter_activity_accepts_potassium_proton() -> None:
    assert (
        MetalCationMonoatomicCationAntiporterActivity().check_membership_impl(
            _potassium_proton_antiport()
        ).is_member
        is True
    )


def test_metal_cation_monoatomic_cation_antiporter_activity_rejects_metal_organic() -> None:
    assert (
        MetalCationMonoatomicCationAntiporterActivity().check_membership_impl(
            _sodium_methionine_antiport()
        ).is_member
        is False
    )


def test_monoatomic_cation_transmembrane_transporter_activity_accepts_cation_symport() -> None:
    assert (
        MonoatomicCationTransmembraneTransporterActivity().check_membership_impl(
            _sodium_methionine_symport()
        ).is_member
        is True
    )


def test_monoatomic_cation_transmembrane_transporter_activity_accepts_potassium_uniport() -> None:
    assert (
        MonoatomicCationTransmembraneTransporterActivity().check_membership_impl(
            _potassium_uniport()
        ).is_member
        is True
    )


def test_monoatomic_cation_transmembrane_transporter_activity_accepts_calcium_uniport() -> None:
    assert (
        MonoatomicCationTransmembraneTransporterActivity().check_membership_impl(
            _calcium_uniport()
        ).is_member
        is True
    )


def test_monoatomic_cation_transmembrane_transporter_activity_rejects_neutral_transport() -> None:
    assert (
        MonoatomicCationTransmembraneTransporterActivity().check_membership_impl(
            _glucose_transport()
        ).is_member
        is False
    )


def test_monoatomic_ion_transmembrane_transporter_activity_accepts_cation_symport() -> None:
    assert (
        MonoatomicIonTransmembraneTransporterActivity().check_membership_impl(
            _sodium_methionine_symport()
        ).is_member
        is True
    )


def test_monoatomic_ion_transmembrane_transporter_activity_accepts_chloride_uniport() -> None:
    assert (
        MonoatomicIonTransmembraneTransporterActivity().check_membership_impl(
            _chloride_uniport()
        ).is_member
        is True
    )


def test_monoatomic_ion_transmembrane_transporter_activity_rejects_polyatomic_anion_uniport() -> None:
    assert (
        MonoatomicIonTransmembraneTransporterActivity().check_membership_impl(
            _sulfate_uniport()
        ).is_member
        is False
    )


def test_monoatomic_ion_transmembrane_transporter_activity_rejects_neutral_transport() -> None:
    assert (
        MonoatomicIonTransmembraneTransporterActivity().check_membership_impl(
            _glucose_transport()
        ).is_member
        is False
    )


def test_transmembrane_transporter_activity_accepts_monoatomic_ion_child() -> None:
    assert (
        TransmembraneTransporterActivity().check_membership_impl(
            _chloride_uniport()
        ).is_member
        is True
    )


def test_transporter_activity_accepts_monoatomic_ion_child() -> None:
    assert (
        TransporterActivity().check_membership_impl(_chloride_uniport()).is_member
        is True
    )


def test_transmembrane_transporter_activity_accepts_direct_polyatomic_ion_transport() -> None:
    assert (
        TransmembraneTransporterActivity().check_membership_impl(
            _sulfate_uniport()
        ).is_member
        is True
    )


def test_transporter_activity_accepts_direct_polyatomic_ion_transport() -> None:
    assert (
        TransporterActivity().check_membership_impl(_sulfate_uniport()).is_member
        is True
    )


def test_transmembrane_transporter_activity_accepts_carbohydrate_group_translocation_child() -> None:
    assert (
        TransmembraneTransporterActivity().check_membership_impl(
            _sucrose_pts_transport()
        ).is_member
        is True
    )


def test_transporter_activity_accepts_carbohydrate_group_translocation_child() -> None:
    assert (
        TransporterActivity().check_membership_impl(_sucrose_pts_transport()).is_member
        is True
    )
