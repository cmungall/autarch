"""Focused tests for batch 8 grouping classifiers."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CO2,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.carbon_nitrogen_ligase_with_glutamine_as_amido_n_donor import (
    CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor,
)
from autarch.ontology.ether_hydrolase import EtherHydrolase
from autarch.ontology.hydrolase_acting_on_halide_bonds import (
    HydrolaseActingOnHalideBonds,
)
from autarch.ontology.hydrolase_acting_on_halide_bonds_in_c_halide_compounds import (
    HydrolaseActingOnHalideBondsInCHalideCompounds,
)
from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors_disulfide_as_acceptor import (
    OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_single_donors_with_incorporation_of_molecular_oxygen_incorporation_of_one_atom_of_oxygen_internal_monooxygenases_or_internal_mixed_function_oxidases import (
    OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfOneAtomOfOxygenInternalMonooxygenasesOrInternalMixedFunctionOxidases,
)


class ParticipantInput(TypedDict, total=False):
    """Subset of participant fields used in classifier tests."""

    chebi_id: str
    smiles: str
    inchi: str
    name: str
    count: int
    polymer_type: PolymerType


ATP_SMILES = (
    "NC1=NC=NC2=C1N=CN2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])"
    "[C@@H](O)[C@H]1O"
)
ADP_SMILES = (
    "NC1=NC=NC2=C1N=CN2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])[O-])[C@@H](O)[C@H]1O"
)
AMP_SMILES = "NC1=NC=NC2=C1N=CN2[C@@H]1O[C@H](COP(=O)([O-])[O-])[C@@H](O)[C@H]1O"
PHOSPHATE_SMILES = "O=P([O-])([O-])[O-]"
DIPHOSPHATE_SMILES = "O=P([O-])([O-])OP(=O)([O-])[O-]"
DEAMIDO_NAD_SMILES = (
    "O=C([O-])C1=CC=C[N+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])"
    "OC[C@H]3O[C@@H](N4C=NC5=C4N=CN=C5N)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)=C1"
)
NAD_PLUS_SMILES = (
    "NC(=O)C1=CC=C[N+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])"
    "OC[C@H]3O[C@@H](N4C=NC5=C4N=CN=C5N)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)=C1"
)
NADH_SMILES = (
    "NC(=O)C1=CN([C@@H]2O[C@H](COP(=O)([O-])OP(=O)([O-])"
    "OC[C@H]3O[C@@H](N4C=NC5=C4N=CN=C5N)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)C=CC1"
)
CHEBI_DEAMIDO_NAD = "CHEBI:58437"
CHEBI_GLUTAMINE = "CHEBI:58359"
CHEBI_GLUTAMATE = "CHEBI:29985"


def _reaction(left: list[ParticipantInput], right: list[ParticipantInput]) -> Reaction:
    return Reaction(
        left_participants=[Participant(**participant) for participant in left],
        right_participants=[Participant(**participant) for participant in right],
    )


def test_ec_184_positive_disulfide_acceptor_redox() -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor()
    reaction = _reaction(
        left=[
            {
                "smiles": "NC(CCSSCCC(N)C(=O)O)C(=O)O",
                "name": "L-homocystine",
            },
            {
                "smiles": "N[C@@H](CCC(=O)NCCS)C(=O)O",
                "name": "glutathione",
                "count": 2,
            },
        ],
        right=[
            {
                "smiles": "N[C@@H](CCS)C(=O)O",
                "name": "L-homocysteine",
                "count": 2,
            },
            {
                "smiles": "N[C@@H](CCC(=O)NCCSSC[C@H](N)C(=O)O)C(=O)O",
                "name": "glutathione disulfide",
            },
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "disulfide" in result.explanation.lower()


def test_ec_184_positive_mixed_disulfide_exchange() -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor()
    reaction = _reaction(
        left=[
            {"smiles": "CSSC", "name": "dimethyl disulfide"},
            {"smiles": "CCS", "name": "ethanethiol"},
        ],
        right=[
            {"smiles": "CSSCC", "name": "ethyl methyl disulfide"},
            {"smiles": "CS", "name": "methanethiol"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "disulfide" in result.explanation.lower()


def test_ec_184_rejects_nadph_linked_sulfur_redox() -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor()
    reaction = _reaction(
        left=[
            {
                "smiles": "N[C@@H](CCC(=O)NCCSSC[C@H](N)C(=O)O)C(=O)O",
                "name": "glutathione disulfide",
            },
            {"chebi_id": CHEBI_NADPH, "name": "NADPH"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
        right=[
            {
                "smiles": "N[C@@H](CCC(=O)NCCS)C(=O)O",
                "name": "glutathione",
                "count": 2,
            },
            {"chebi_id": CHEBI_NADP_PLUS, "name": "NADP(+)"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_184_rejects_thiosulfate_sulfurtransferase_boundary() -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor()
    reaction = _reaction(
        left=[
            {"chebi_id": "CHEBI:33542", "smiles": "[H]SS(=O)(=O)[O-]", "name": "thiosulfate"},
            {"smiles": "NCCS", "name": "glutathione", "count": 2},
        ],
        right=[
            {"smiles": "NCCSSCCN", "name": "glutathione disulfide"},
            {"smiles": "[H][S-]", "name": "hydrogen sulfide"},
            {"smiles": "O=S([O-])[O-]", "name": "sulfite"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron", "count": 2},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
    assert "thiosulfate" in result.explanation.lower()


def test_ec_184_rejects_atp_coupled_sulfiredoxin_boundary() -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor()
    reaction = _reaction(
        left=[
            {"smiles": "CS(=O)[O-]", "name": "S-hydroxy-S-oxy cysteine"},
            {"smiles": "CS", "name": "protein thiol", "count": 2},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
        ],
        right=[
            {"smiles": "CSO", "name": "S-hydroxy cysteine"},
            {"smiles": "CSSC", "name": "protein disulfide"},
            {"chebi_id": CHEBI_ADP, "name": "ADP"},
            {"chebi_id": CHEBI_PHOSPHATE, "name": "phosphate"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
    assert "ntp" in result.explanation.lower()


def test_ec_332_positive_epoxide_hydrolysis() -> None:
    cls = EtherHydrolase()
    reaction = _reaction(
        left=[
            {"smiles": "C1OC1c1ccccc1", "name": "styrene oxide"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"smiles": "OC(CO)c1ccccc1", "name": "phenylethane-1,2-diol"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "ether" in result.explanation.lower()


def test_ec_332_rejects_simple_ester_hydrolysis() -> None:
    cls = EtherHydrolase()
    reaction = _reaction(
        left=[
            {"smiles": "CC(=O)OC", "name": "methyl acetate"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"smiles": "CC(=O)[O-]", "name": "acetate"},
            {"smiles": "CO", "name": "methanol"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_635_positive_glutamine_dependent_amidation() -> None:
    cls = CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor()
    reaction = _reaction(
        left=[
            {
                "chebi_id": "CHEBI:78516",
                "name": "L-aspartyl-tRNA(Asn)",
                "polymer_type": PolymerType.TRNA,
                "smiles": "*P(=O)([O-])OC[C@H]1O[C@@H](N2C=NC3=C2N=CN=C3N)[C@H](O)[C@@H]1OC(=O)[C@@H]([NH3+])CC(=O)[O-]",
            },
            {
                "chebi_id": "CHEBI:58359",
                "smiles": "NC(=O)CC[C@H]([NH3+])C(=O)[O-]",
                "name": "L-glutamine",
            },
            {"chebi_id": CHEBI_ATP, "smiles": ATP_SMILES, "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {
                "chebi_id": "CHEBI:78515",
                "name": "L-asparaginyl-tRNA(Asn)",
                "polymer_type": PolymerType.TRNA,
                "smiles": "*P(=O)([O-])OC[C@H]1O[C@@H](N2C=NC3=C2N=CN=C3N)[C@H](O)[C@@H]1OC(=O)[C@@H](N)CC(N)=O",
            },
            {
                "chebi_id": "CHEBI:29985",
                "smiles": "[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]",
                "name": "L-glutamate",
            },
            {"chebi_id": CHEBI_ADP, "smiles": ADP_SMILES, "name": "ADP"},
            {"chebi_id": CHEBI_PHOSPHATE, "smiles": PHOSPHATE_SMILES, "name": "phosphate"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron", "count": 2},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "glutamine" in result.explanation.lower()


def test_ec_635_positive_deamido_nad_synthetase() -> None:
    cls = CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_DEAMIDO_NAD, "smiles": DEAMIDO_NAD_SMILES, "name": "deamido-NAD(+)"},
            {"chebi_id": CHEBI_GLUTAMINE, "smiles": "NC(=O)CC[C@H]([NH3+])C(=O)[O-]", "name": "L-glutamine"},
            {"chebi_id": CHEBI_ATP, "smiles": ATP_SMILES, "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_GLUTAMATE, "smiles": "[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]", "name": "L-glutamate"},
            {"chebi_id": CHEBI_AMP, "smiles": AMP_SMILES, "name": "AMP"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "smiles": DIPHOSPHATE_SMILES, "name": "diphosphate"},
            {"chebi_id": CHEBI_NAD_PLUS, "smiles": NAD_PLUS_SMILES, "name": "NAD(+)"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "glutamine" in result.explanation.lower()


def test_ec_635_rejects_nad_redox_context() -> None:
    cls = CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor()
    reaction = _reaction(
        left=[
            {"smiles": "CC(=O)[O-]", "name": "acetate"},
            {"chebi_id": CHEBI_GLUTAMINE, "smiles": "NC(=O)CC[C@H]([NH3+])C(=O)[O-]", "name": "L-glutamine"},
            {"chebi_id": CHEBI_ATP, "smiles": ATP_SMILES, "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
            {"chebi_id": CHEBI_NAD_PLUS, "smiles": NAD_PLUS_SMILES, "name": "NAD(+)"},
        ],
        right=[
            {"smiles": "CC(N)=O", "name": "acetamide"},
            {"chebi_id": CHEBI_GLUTAMATE, "smiles": "[NH3+][C@@H](CCC(=O)[O-])C(=O)[O-]", "name": "L-glutamate"},
            {"chebi_id": CHEBI_AMP, "smiles": AMP_SMILES, "name": "AMP"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "smiles": DIPHOSPHATE_SMILES, "name": "diphosphate"},
            {"chebi_id": CHEBI_NADH, "smiles": NADH_SMILES, "name": "NADH"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
    assert "redox" in result.explanation.lower()


def test_ec_635_rejects_ammonia_ligase_branch() -> None:
    cls = CarbonNitrogenLigaseWithGlutamineAsAmidoNDonor()
    reaction = _reaction(
        left=[
            {"smiles": "[NH3+]CCC[C@H]([NH3+])C(=O)[O-]", "name": "L-lysine"},
            {"smiles": "O=C([O-])CC[C@H]([NH3+])C(=O)[O-]", "name": "L-glutamate"},
            {"chebi_id": CHEBI_ATP, "smiles": ATP_SMILES, "name": "ATP"},
            {"smiles": "N", "name": "ammonia"},
        ],
        right=[
            {
                "smiles": "[NH3+]CCC[C@H](NC(=O)CC[C@H]([NH3+])C(=O)[O-])C(=O)[O-]",
                "name": "glutamyl-lysine",
            },
            {"chebi_id": CHEBI_ADP, "smiles": ADP_SMILES, "name": "ADP"},
            {"chebi_id": CHEBI_PHOSPHATE, "smiles": PHOSPHATE_SMILES, "name": "phosphate"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_11312_positive_internal_monooxygenase() -> None:
    cls = (
        OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfOneAtomOfOxygenInternalMonooxygenasesOrInternalMixedFunctionOxidases()
    )
    reaction = _reaction(
        left=[
            {
                "smiles": "[NH3+][C@@H](CC1=CC=CC=C1)C(=O)[O-]",
                "name": "L-phenylalanine",
            },
            {"chebi_id": CHEBI_O2, "smiles": "O=O", "name": "dioxygen"},
        ],
        right=[
            {"smiles": "NC(=O)CC1=CC=CC=C1", "name": "2-phenylacetamide"},
            {"chebi_id": CHEBI_CO2, "smiles": "O=C=O", "name": "carbon dioxide"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "internal monooxygenase" in result.explanation.lower()


def test_ec_11312_accepts_anionic_amide_luciferin_product() -> None:
    cls = (
        OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfOneAtomOfOxygenInternalMonooxygenasesOrInternalMixedFunctionOxidases()
    )
    reaction = _reaction(
        left=[
            {
                "smiles": "[NH3+][C@@H](CC1=CC=CC=C1)C(=O)[O-]",
                "name": "amino acid luciferin analog",
            },
            {"chebi_id": CHEBI_O2, "smiles": "O=O", "name": "dioxygen"},
        ],
        right=[
            {
                "smiles": "O=C([N-])CC1=CC=CC=C1",
                "name": "anionic amide product",
            },
            {"chebi_id": CHEBI_CO2, "smiles": "O=C=O", "name": "carbon dioxide"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_ec_11312_rejects_nadph_monooxygenase() -> None:
    cls = (
        OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfOneAtomOfOxygenInternalMonooxygenasesOrInternalMixedFunctionOxidases()
    )
    reaction = _reaction(
        left=[
            {"smiles": "c1ccc(cc1)CC(=O)[O-]", "name": "phenylacetate"},
            {"chebi_id": CHEBI_NADPH, "name": "NADPH"},
            {"chebi_id": CHEBI_O2, "smiles": "O=O", "name": "dioxygen"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
        right=[
            {"smiles": "c1cc(O)c(cc1)CC(=O)[O-]", "name": "hydroxyphenylacetate"},
            {"chebi_id": CHEBI_NADP_PLUS, "name": "NADP(+)"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_381_positive_haloalkane_hydrolysis() -> None:
    cls = HydrolaseActingOnHalideBondsInCHalideCompounds()
    reaction = _reaction(
        left=[
            {"smiles": "CCCCCCCl", "name": "1-chlorohexane"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"smiles": "CCCCCCO", "name": "hexan-1-ol"},
            {"chebi_id": "CHEBI:17996", "smiles": "[Cl-]", "name": "chloride"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "halide" in result.explanation.lower()


def test_ec_381_accepts_polyhalomethane_carbonyl_hydrolysis() -> None:
    cls = HydrolaseActingOnHalideBondsInCHalideCompounds()
    reaction = _reaction(
        left=[
            {
                "chebi_id": "CHEBI:17194",
                "smiles": "ClCBr",
                "name": "bromochloromethane",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"chebi_id": "CHEBI:15858", "smiles": "[Br-]", "name": "bromide"},
            {
                "chebi_id": "CHEBI:16842",
                "smiles": "[H]C([H])=O",
                "name": "formaldehyde",
            },
            {"chebi_id": "CHEBI:17996", "smiles": "[Cl-]", "name": "chloride"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron", "count": 2},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "carbonyl" in result.explanation.lower()


def test_ec_381_rejects_single_halide_carbonyl_conversion() -> None:
    cls = HydrolaseActingOnHalideBondsInCHalideCompounds()
    reaction = _reaction(
        left=[
            {"smiles": "OCCBr", "name": "2-bromoethanol"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"smiles": "CC=O", "name": "acetaldehyde"},
            {"chebi_id": "CHEBI:15858", "smiles": "[Br-]", "name": "bromide"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_381_rejects_dichloromethane_carbonyl_lyase_boundary() -> None:
    cls = HydrolaseActingOnHalideBondsInCHalideCompounds()
    reaction = _reaction(
        left=[
            {"smiles": "ClCCl", "name": "dichloromethane"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {
                "chebi_id": "CHEBI:16842",
                "smiles": "[H]C([H])=O",
                "name": "formaldehyde",
            },
            {"chebi_id": "CHEBI:17996", "smiles": "[Cl-]", "name": "chloride", "count": 2},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron", "count": 2},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_381_rejects_reductive_dehalogenation() -> None:
    cls = HydrolaseActingOnHalideBondsInCHalideCompounds()
    reaction = _reaction(
        left=[
            {"smiles": "CCCCCCCl", "name": "1-chlorohexane"},
            {"smiles": "[H][H]", "name": "dihydrogen"},
        ],
        right=[
            {"smiles": "CCCCCC", "name": "hexane"},
            {"chebi_id": "CHEBI:17996", "smiles": "[Cl-]", "name": "chloride"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ec_38_parent_accepts_mixed_polyhalomethane_hydrolysis() -> None:
    cls = HydrolaseActingOnHalideBonds()
    reaction = _reaction(
        left=[
            {
                "chebi_id": "CHEBI:17194",
                "smiles": "ClCBr",
                "name": "bromochloromethane",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"chebi_id": "CHEBI:15858", "smiles": "[Br-]", "name": "bromide"},
            {
                "chebi_id": "CHEBI:16842",
                "smiles": "[H]C([H])=O",
                "name": "formaldehyde",
            },
            {"chebi_id": "CHEBI:17996", "smiles": "[Cl-]", "name": "chloride"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron", "count": 2},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "c-halide child" in result.explanation.lower()


def test_ec_38_parent_accepts_phosphorus_fluoride_hydrolysis() -> None:
    cls = HydrolaseActingOnHalideBonds()
    reaction = _reaction(
        left=[
            {
                "chebi_id": "CHEBI:17941",
                "smiles": "CC(C)OP(=O)(F)OC(C)C",
                "name": "diisopropyl fluorophosphate",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {
                "chebi_id": "CHEBI:57896",
                "smiles": "CC(C)OP(=O)([O-])OC(C)C",
                "name": "diisopropyl phosphate",
            },
            {"chebi_id": "CHEBI:17051", "smiles": "[F-]", "name": "fluoride"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron", "count": 2},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "phosphorus-halide" in result.explanation.lower()


def test_ec_38_parent_rejects_halogenated_ester_hydrolysis_without_halide_release() -> None:
    cls = HydrolaseActingOnHalideBonds()
    reaction = _reaction(
        left=[
            {
                "smiles": (
                    "CC1(C)[C@@H](C=C(Cl)Cl)[C@@H]1C(=O)"
                    "OCC1=CC(OC2=CC=CC=C2)=CC=C1"
                ),
                "name": "(-)-trans-permethrin",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {
                "smiles": "OCC1=CC(OC2=CC=CC=C2)=CC=C1",
                "name": "(3-phenoxyphenyl)methanol",
            },
            {
                "smiles": "CC1(C)[C@@H](C=C(Cl)Cl)[C@@H]1C(=O)[O-]",
                "name": (
                    "(1S,3R)-3-(2,2-dichlorovinyl)-2,2-"
                    "dimethylcyclopropanecarboxylate"
                ),
            },
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
