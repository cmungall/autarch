"""Focused positive tests for additional GO-backed wrappers with support >= 10."""

from __future__ import annotations

from typing import Callable

import pytest
from typing_extensions import TypedDict

from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
)
from autarch.ontology.abc_type_transporter_activity import ABCTypeTransporterActivity
from autarch.ontology.active_monoatomic_ion_transmembrane_transporter_activity import (
    ActiveMonoatomicIonTransmembraneTransporterActivity,
)
from autarch.ontology.active_transmembrane_transporter_activity import (
    ActiveTransmembraneTransporterActivity,
)
from autarch.ontology.acyltransferase import Acyltransferase
from autarch.ontology.acetyltransferase import Acetyltransferase
from autarch.ontology.alcohol_dehydrogenase_nad_or_nadp import (
    AlcoholDehydrogenaseNADOrNADP,
)
from autarch.ontology.aldehyde_dehydrogenase_nad_or_nadp import (
    AldehydeDehydrogenaseNADOrNADP,
)
from autarch.ontology.antioxidant_activity import AntioxidantActivity
from autarch.ontology.atp_dependent_activity import ATPDependentActivity
from autarch.ontology.carbohydrate_kinase_activity import CarbohydrateKinaseActivity
from autarch.ontology.carbohydrate_transmembrane_transporter_activity import (
    CarbohydrateTransmembraneTransporterActivity,
)
from autarch.ontology.catalytic_activity_acting_on_a_rrna import (
    CatalyticActivityActingOnARRNA,
)
from autarch.ontology.catalytic_activity_acting_on_a_nucleic_acid import (
    CatalyticActivityActingOnANucleicAcid,
)
from autarch.ontology.catalytic_activity_acting_on_a_protein import (
    CatalyticActivityActingOnAProtein,
)
from autarch.ontology.catalytic_activity_acting_on_a_trna import (
    CatalyticActivityActingOnATRNA,
)
from autarch.ontology.catalytic_activity_acting_on_rna import (
    CatalyticActivityActingOnRNA,
)
from autarch.ontology.deacylase_activity import DeacylaseActivity
from autarch.ontology.ligase_activity_forming_carbon_oxygen_bonds import (
    LigaseActivityFormingCarbonOxygenBonds,
)
from autarch.ontology.monoatomic_cation_transmembrane_transporter_activity import (
    MonoatomicCationTransmembraneTransporterActivity,
)
from autarch.ontology.monoatomic_ion_transmembrane_transporter_activity import (
    MonoatomicIonTransmembraneTransporterActivity,
)
from autarch.ontology.n_acetyltransferase import NAcetyltransferase
from autarch.ontology.n_acyltransferase import NAcyltransferase
from autarch.ontology.nucleoside_triphosphate_diphosphatase_activity import (
    NucleosideTriphosphateDiphosphataseActivity,
)
from autarch.ontology.o_acetyltransferase import OAcetyltransferase
from autarch.ontology.o_acyltransferase import OAcyltransferase
from autarch.ontology.protein_n_acyltransferase_activity import (
    ProteinNAcyltransferaseActivity,
)
from autarch.ontology.proton_transmembrane_transporter_activity import (
    ProtonTransmembraneTransporterActivity,
)
from autarch.ontology.rna_dihydrouridine_synthase import RNADihydrouridineSynthase
from autarch.ontology.rna_methyltransferase import RNAMethyltransferase
from autarch.ontology.rrna_methyltransferase import RRNAMethyltransferase
from autarch.ontology.s_adenosylmethionine_dependent_methyltransferase import (
    SAdenosylmethionineDependentMethyltransferase,
)
from autarch.ontology.s_methyltransferase import SMethyltransferase
from autarch.ontology.lipase import Lipase
from autarch.ontology.transmembrane_transporter_activity import (
    TransmembraneTransporterActivity,
)
from autarch.ontology.transporter_activity import TransporterActivity
from autarch.ontology.trna_dihydrouridine_synthase import TRNADihydrouridineSynthase
from autarch.ontology.trna_methyltransferase import TRNAMethyltransferase

CHEBI_POLYPHOSPHATE = "CHEBI:16838"
CHEBI_SULFATE = "CHEBI:16189"
CHEBI_D_XYLOSE = "CHEBI:53455"
CHEBI_PEPTIDYL_PROLINE_CIS = "CHEBI:83155"
CHEBI_PEPTIDYL_PROLINE_TRANS = "CHEBI:83154"
CHEBI_CYTIDINE_IN_TRNA = "CHEBI:82748"
CHEBI_METHYLCYTIDINE_IN_TRNA = "CHEBI:74483"
CHEBI_TRNA_DIHYDROURIDINE = "CHEBI:74443"
CHEBI_TRNA_URIDINE = "CHEBI:65315"
CHEBI_D_TYROSYL_TRNA = "CHEBI:78723"
CHEBI_D_TYROSINE = "CHEBI:58570"
CHEBI_TRNA = "CHEBI:78442"
CHEBI_D_GLUCOSE = "CHEBI:4167"
CHEBI_D_GLUCOSE_6_PHOSPHATE = "CHEBI:61548"
CHEBI_ACETYL_COA = "CHEBI:57288"
CHEBI_ACETYL_PHOSPHATE = "CHEBI:22191"
CHEBI_NAT_A_SUBSTRATE = "CHEBI:64739"
CHEBI_NAT_A_PRODUCT = "CHEBI:133375"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_S_METHYL_METHIONINE = "CHEBI:58252"
CHEBI_PSEUDOURIDINE_IN_RRNA = "CHEBI:65314"
CHEBI_METHYLPSEUDOURIDINE_IN_RRNA = "CHEBI:74890"
CHEBI_SUPEROXIDE = "CHEBI:18421"
CHEBI_TYROSINE = "CHEBI:58315"


class ParticipantInput(TypedDict, total=False):
    chebi_id: str
    smiles: str
    name: str
    count: int
    location: str
    polymer_index: str
    polymer_type: PolymerType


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


def _atp_coupled_transport(
    substrate_left: ParticipantInput, substrate_right: ParticipantInput
) -> Reaction:
    return _reaction(
        left=[
            substrate_left,
            {"chebi_id": CHEBI_ATP, "smiles": "P", "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "smiles": "[H]O[H]", "name": "water"},
        ],
        right=[
            substrate_right,
            {"chebi_id": CHEBI_ADP, "smiles": "P", "name": "ADP"},
            {"chebi_id": CHEBI_POLYPHOSPHATE, "name": "polyphosphate"},
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "hydron"},
        ],
    )


def _protein_isomerase_reaction() -> Reaction:
    return _reaction(
        left=[{"chebi_id": CHEBI_PEPTIDYL_PROLINE_CIS}],
        right=[{"chebi_id": CHEBI_PEPTIDYL_PROLINE_TRANS}],
    )


def _trna_methylation_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_CYTIDINE_IN_TRNA},
            {"chebi_id": CHEBI_SAM},
        ],
        right=[
            {"chebi_id": CHEBI_METHYLCYTIDINE_IN_TRNA},
            {"chebi_id": CHEBI_SAH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _abc_carbohydrate_transport_reaction() -> Reaction:
    return _atp_coupled_transport(
        {
            "chebi_id": CHEBI_D_XYLOSE,
            "smiles": "OC[C@H]1O[C@H](O)[C@@H](O)[C@H](O)C1",
            "name": "D-xylopyranose",
            "location": "out",
        },
        {
            "chebi_id": CHEBI_D_XYLOSE,
            "smiles": "OC[C@H]1O[C@H](O)[C@@H](O)[C@H](O)C1",
            "name": "D-xylopyranose",
            "location": "in",
        },
    )


def _hydron_translocation_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
        ],
        right=[
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
        ],
    )


def _active_hydron_translocation_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "in"},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
        ],
        right=[
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron", "location": "out"},
            {"chebi_id": CHEBI_ADP, "name": "ADP"},
        ],
    )


def _active_sulfate_transport_reaction() -> Reaction:
    return _atp_coupled_transport(
        {
            "chebi_id": CHEBI_SULFATE,
            "smiles": "O=S(=O)([O-])[O-]",
            "name": "sulfate",
            "location": "out",
        },
        {
            "chebi_id": CHEBI_SULFATE,
            "smiles": "O=S(=O)([O-])[O-]",
            "name": "sulfate",
            "location": "in",
        },
    )


def _deacylase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": CHEBI_D_TYROSYL_TRNA,
                "name": "D-tyrosyl-tRNA",
                "polymer_type": PolymerType.TRNA,
            },
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_D_TYROSINE, "name": "D-tyrosine"},
            {"chebi_id": CHEBI_TRNA, "name": "tRNA", "polymer_type": PolymerType.TRNA},
        ],
    )


def _alcohol_dehydrogenase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"smiles": "CCO", "name": "ethanol"},
            {"chebi_id": CHEBI_NAD_PLUS, "name": "NAD+"},
        ],
        right=[
            {"smiles": "CC=O", "name": "acetaldehyde"},
            {"chebi_id": CHEBI_NADH, "name": "NADH"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
    )


def _antioxidant_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_SUPEROXIDE},
            {"chebi_id": CHEBI_H_PLUS},
        ],
        right=[
            {"chebi_id": CHEBI_O2},
            {"chebi_id": CHEBI_H2O2},
        ],
    )


def _aminoacyl_trna_ligase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_TRNA, "polymer_type": PolymerType.TRNA, "name": "tRNA"},
            {"chebi_id": CHEBI_TYROSINE, "name": "L-tyrosine"},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
        ],
        right=[
            {
                "chebi_id": CHEBI_TRNA,
                "polymer_type": PolymerType.TRNA,
                "name": "tyrosyl-tRNA",
            },
            {"chebi_id": CHEBI_AMP, "name": "AMP"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
        label="tRNA + L-tyrosine + ATP = tyrosyl-tRNA + AMP + diphosphate",
    )


def _s_methyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_METHIONINE},
            {"chebi_id": CHEBI_SAM},
        ],
        right=[
            {"chebi_id": CHEBI_S_METHYL_METHIONINE},
            {"chebi_id": CHEBI_SAH},
        ],
    )


def _polysialic_o_acetyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "name": "sialic acid polymer",
                "polymer_type": PolymerType.SIALIC_ACID_POLYMER,
                "polymer_index": "n",
            },
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
        ],
        right=[
            {
                "name": "acetylated sialic acid polymer",
                "polymer_type": PolymerType.SIALIC_ACID_POLYMER,
                "polymer_index": "n",
            },
            {"chebi_id": CHEBI_COA, "name": "CoA"},
        ],
    )


def _rrna_methylation_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_PSEUDOURIDINE_IN_RRNA},
            {"chebi_id": CHEBI_SAM},
        ],
        right=[
            {"chebi_id": CHEBI_METHYLPSEUDOURIDINE_IN_RRNA},
            {"chebi_id": CHEBI_SAH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _lipase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": "CHEBI:17855",
                "smiles": "CC(=O)OCC(COC(C)=O)OC(C)=O",
                "name": "triacetin",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
            {"chebi_id": CHEBI_H2O, "smiles": "O", "name": "water"},
        ],
        right=[
            {"chebi_id": "CHEBI:15734", "smiles": "OCC(O)CO", "name": "glycerol"},
            {
                "chebi_id": "CHEBI:18059",
                "smiles": "CC(=O)O",
                "name": "acetate",
                "count": 3,
            },
        ],
    )


def _rna_dihydrouridine_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_TRNA_DIHYDROURIDINE},
            {"chebi_id": CHEBI_NADP_PLUS},
        ],
        right=[
            {"chebi_id": CHEBI_TRNA_URIDINE},
            {"chebi_id": CHEBI_NADPH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _generic_trna_context_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "adenosine(37) in tRNA"},
            {"chebi_id": CHEBI_SAM},
        ],
        right=[
            {"name": "N(6)-methyladenosine(37) in tRNA"},
            {"chebi_id": CHEBI_SAH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _generic_rrna_context_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "guanosine(966) in 16S rRNA"},
            {"chebi_id": CHEBI_SAM},
        ],
        right=[
            {"name": "N(2)-methylguanosine(966) in 16S rRNA"},
            {"chebi_id": CHEBI_SAH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _generic_rna_context_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "a 3'-end 2',3'-cyclophospho-ribonucleotide-RNA"},
            {"chebi_id": CHEBI_H2O},
        ],
        right=[
            {"name": "a 3'-end 2'-phospho-ribonucleotide-RNA"},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _generic_dna_context_reaction() -> Reaction:
    return _reaction(
        left=[{"name": "cyclobutadithymidine in DNA"}],
        right=[{"name": "a thymidine dimer in DNA"}],
    )


def _snrna_context_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "adenosine in U6 snRNA"},
            {"chebi_id": CHEBI_SAM},
        ],
        right=[
            {"name": "N(6)-methyladenosine in U6 snRNA"},
            {"chebi_id": CHEBI_SAH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _reverse_trna_methylation_context_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "N(1)-methyladenosine(9) in tRNA"},
            {"chebi_id": CHEBI_SAH, "name": "S-adenosyl-L-homocysteine"},
        ],
        right=[
            {"name": "adenosine(9) in tRNA"},
            {"chebi_id": CHEBI_SAM, "name": "S-adenosyl-L-methionine"},
        ],
    )


def _folate_trna_methylation_context_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "uridine(54) in tRNA"},
            {"name": "(6R)-5,10-methylene-5,6,7,8-tetrahydrofolate"},
            {"chebi_id": CHEBI_NADH},
            {"chebi_id": CHEBI_H_PLUS},
        ],
        right=[
            {"name": "5-methyluridine(54) in tRNA"},
            {"name": "(6S)-5,6,7,8-tetrahydrofolate"},
            {"chebi_id": CHEBI_NAD_PLUS},
        ],
    )


def _nucleoside_triphosphate_diphosphatase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_ATP},
            {"chebi_id": CHEBI_H2O},
        ],
        right=[
            {"chebi_id": CHEBI_AMP},
            {"chebi_id": CHEBI_DIPHOSPHATE},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _n_acetyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_NAT_A_SUBSTRATE, "polymer_type": PolymerType.PROTEIN},
            {"chebi_id": CHEBI_ACETYL_COA},
        ],
        right=[
            {"chebi_id": CHEBI_NAT_A_PRODUCT, "polymer_type": PolymerType.PROTEIN},
            {"chebi_id": CHEBI_COA},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _generic_n_acetyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "D-tryptophan"},
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
        ],
        right=[
            {"name": "N-acetyl-D-tryptophan"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label="D-tryptophan + acetyl-CoA = N-acetyl-D-tryptophan + CoA + H(+)",
    )


def _acetyl_phosphate_n_acetyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_ACETYL_PHOSPHATE, "name": "acetyl phosphate(2-)"},
            {"name": "L-lysine"},
        ],
        right=[
            {"name": "N(6)-acetyl-L-lysine"},
            {"chebi_id": CHEBI_POLYPHOSPHATE, "name": "polyphosphate"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label="acetyl phosphate + L-lysine = N(6)-acetyl-L-lysine + phosphate + H(+)",
    )


def _generic_o_acetyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "benzyl alcohol"},
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
        ],
        right=[
            {"name": "benzyl acetate"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
        ],
        label="benzyl alcohol + acetyl-CoA = benzyl acetate + CoA",
    )


def _n_acetyl_o_acetyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "N-acetylneuraminate"},
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
        ],
        right=[
            {"name": "N-acetyl-4-O-acetylneuraminate"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
        ],
        label="N-acetylneuraminate + acetyl-CoA = N-acetyl-4-O-acetylneuraminate + CoA",
    )


def _o_deacetyl_acceptor_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "4-O-deacetylvindoline"},
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
        ],
        right=[
            {"name": "vindoline"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
        ],
        label="4-O-deacetylvindoline + acetyl-CoA = vindoline + CoA",
    )


def _generic_n_acyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "name": "tetradecanoyl-CoA",
                "smiles": "CCCCCCCCCCCCCC(=O)SCC",
            },
            {"name": "glycine", "smiles": "NCC(=O)O"},
        ],
        right=[
            {
                "name": "N-tetradecanoylglycine",
                "smiles": "CCCCCCCCCCCCCC(=O)NCC(=O)O",
            },
            {"chebi_id": CHEBI_COA, "name": "CoA"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label="tetradecanoyl-CoA + glycine = N-tetradecanoylglycine + CoA + H(+)",
    )


def _generic_o_acyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "name": "propanoyl-CoA",
                "smiles": "CCC(=O)SCC",
            },
            {"name": "ethanol", "smiles": "CCO"},
        ],
        right=[
            {"name": "ethyl propanoate", "smiles": "CCC(=O)OCC"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
        ],
        label="ethanol + propanoyl-CoA = ethyl propanoate + CoA",
    )


def _parent_acyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "name": "benzoyl-CoA",
                "smiles": "O=C(C1=CC=CC=C1)SCC",
            },
            {"name": "glycine", "smiles": "NCC(=O)O"},
        ],
        right=[
            {"name": "N-benzoylglycine", "smiles": "O=C(C1=CC=CC=C1)NCC(=O)O"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label="benzoyl-CoA + glycine = N-benzoylglycine + CoA + H(+)",
    )


def _reverse_protein_n_acyltransferase_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "chebi_id": "CHEBI:83690",
                "name": "N-terminal N(alpha)-acetyl-L-seryl-[protein]",
                "polymer_type": PolymerType.PROTEIN,
            },
            {"chebi_id": CHEBI_COA, "name": "CoA"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        right=[
            {
                "chebi_id": "CHEBI:64738",
                "name": "N-terminal L-seryl-[protein]",
                "polymer_type": PolymerType.PROTEIN,
            },
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
        ],
        label=(
            "N-terminal N(alpha)-acetyl-L-seryl-[protein] + CoA + H(+) = "
            "N-terminal L-seryl-[protein] + acetyl-CoA"
        ),
    )


def _coa_transferase_like_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "succinyl-CoA", "smiles": "O=C(CCC(=O)O)SCC"},
            {"name": "3-oxoadipate", "smiles": "O=C(O)CCC(=O)CC(=O)O"},
        ],
        right=[
            {"name": "3-oxoadipyl-CoA", "smiles": "O=C(CCC(=O)CC(=O)O)SCC"},
            {"name": "succinate", "smiles": "O=C(O)CCC(=O)O"},
        ],
        label="3-oxoadipate + succinyl-CoA = 3-oxoadipyl-CoA + succinate",
    )


def _sam_sah_acyl_carrier_methylation_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "(E)-caffeoyl-CoA", "smiles": "O=C(/C=C/C1=CC(O)=C(O)C=C1)SCC"},
            {"chebi_id": CHEBI_SAM, "name": "S-adenosyl-L-methionine"},
        ],
        right=[
            {"name": "(E)-feruloyl-CoA", "smiles": "COC1=CC(/C=C/C(=O)SCC)=CC=C1O"},
            {"chebi_id": CHEBI_SAH, "name": "S-adenosyl-L-homocysteine"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label=(
            "(E)-caffeoyl-CoA + S-adenosyl-L-methionine = "
            "(E)-feruloyl-CoA + S-adenosyl-L-homocysteine + H(+)"
        ),
    )


def _n_acyl_lactone_reaction() -> Reaction:
    return _reaction(
        left=[
            {
                "name": "a fatty acyl-[ACP]",
                "smiles": "CCCCCCCC(=O)SCC",
            },
            {"chebi_id": CHEBI_SAM, "name": "S-adenosyl-L-methionine"},
        ],
        right=[
            {
                "name": "an N-acyl-L-homoserine lactone",
                "smiles": "CCCCCCCC(=O)NCCOC(=O)C",
            },
            {"name": "holo-[ACP]"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label=(
            "a fatty acyl-[ACP] + S-adenosyl-L-methionine = "
            "an N-acyl-L-homoserine lactone + holo-[ACP] + H(+)"
        ),
    )


def _acetyl_coa_hydrolysis_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {"name": "acetate"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
        label="acetyl-CoA + H2O = acetate + CoA + H(+)",
    )


def _phenylacetyl_coa_transfer_reaction() -> Reaction:
    return _reaction(
        left=[
            {"name": "phenylacetyl-CoA"},
            {"name": "glycine"},
        ],
        right=[
            {"name": "phenylacetylglycine"},
            {"chebi_id": CHEBI_COA, "name": "CoA"},
        ],
        label="phenylacetyl-CoA + glycine = phenylacetylglycine + CoA",
    )


def _carbohydrate_kinase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"chebi_id": CHEBI_D_GLUCOSE},
            {"chebi_id": CHEBI_ATP},
        ],
        right=[
            {"chebi_id": CHEBI_D_GLUCOSE_6_PHOSPHATE},
            {"chebi_id": CHEBI_ADP},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )


def _aldehyde_dehydrogenase_reaction() -> Reaction:
    return _reaction(
        left=[
            {"smiles": "CC=O", "name": "acetaldehyde"},
            {"smiles": "OP(=O)([O-])[O-]", "name": "phosphate"},
            {"chebi_id": CHEBI_NAD_PLUS, "name": "NAD+"},
        ],
        right=[
            {"smiles": "CC(=O)OP(=O)([O-])[O-]", "name": "acetyl phosphate"},
            {"chebi_id": CHEBI_NADH, "name": "NADH"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
    )


@pytest.mark.parametrize(
    ("cls", "reaction_factory"),
    [
        (CatalyticActivityActingOnAProtein, _protein_isomerase_reaction),
        (SAdenosylmethionineDependentMethyltransferase, _trna_methylation_reaction),
        (CatalyticActivityActingOnANucleicAcid, _trna_methylation_reaction),
        (CatalyticActivityActingOnRNA, _trna_methylation_reaction),
        (CatalyticActivityActingOnARRNA, _rrna_methylation_reaction),
        (CatalyticActivityActingOnATRNA, _trna_methylation_reaction),
        (TransporterActivity, _abc_carbohydrate_transport_reaction),
        (TransmembraneTransporterActivity, _abc_carbohydrate_transport_reaction),
        (ActiveTransmembraneTransporterActivity, _abc_carbohydrate_transport_reaction),
        (ATPDependentActivity, _abc_carbohydrate_transport_reaction),
        (MonoatomicIonTransmembraneTransporterActivity, _hydron_translocation_reaction),
        (
            MonoatomicCationTransmembraneTransporterActivity,
            _hydron_translocation_reaction,
        ),
        (DeacylaseActivity, _deacylase_reaction),
        (ABCTypeTransporterActivity, _abc_carbohydrate_transport_reaction),
        (ProtonTransmembraneTransporterActivity, _hydron_translocation_reaction),
        (TRNAMethyltransferase, _trna_methylation_reaction),
        (AlcoholDehydrogenaseNADOrNADP, _alcohol_dehydrogenase_reaction),
        (AntioxidantActivity, _antioxidant_reaction),
        (LigaseActivityFormingCarbonOxygenBonds, _aminoacyl_trna_ligase_reaction),
        (
            ActiveMonoatomicIonTransmembraneTransporterActivity,
            _active_hydron_translocation_reaction,
        ),
        (
            CarbohydrateTransmembraneTransporterActivity,
            _abc_carbohydrate_transport_reaction,
        ),
        (SMethyltransferase, _s_methyltransferase_reaction),
        (OAcyltransferase, _polysialic_o_acetyltransferase_reaction),
        (OAcetyltransferase, _polysialic_o_acetyltransferase_reaction),
        (RRNAMethyltransferase, _rrna_methylation_reaction),
        (RNADihydrouridineSynthase, _rna_dihydrouridine_reaction),
        (TRNADihydrouridineSynthase, _rna_dihydrouridine_reaction),
        (
            NucleosideTriphosphateDiphosphataseActivity,
            _nucleoside_triphosphate_diphosphatase_reaction,
        ),
        (NAcyltransferase, _n_acetyltransferase_reaction),
        (NAcetyltransferase, _n_acetyltransferase_reaction),
        (CarbohydrateKinaseActivity, _carbohydrate_kinase_reaction),
        (AldehydeDehydrogenaseNADOrNADP, _aldehyde_dehydrogenase_reaction),
        (Lipase, _lipase_reaction),
    ],
)
def test_go_support10_additional_wrapper_positive_examples(
    cls: type,
    reaction_factory: Callable[[], Reaction],
) -> None:
    result = cls().check_membership(reaction_factory())
    assert result.is_member is True


@pytest.mark.parametrize(
    "cls",
    [
        MonoatomicIonTransmembraneTransporterActivity,
        ActiveMonoatomicIonTransmembraneTransporterActivity,
    ],
)
def test_monoatomic_ion_wrappers_reject_polyatomic_anion_transport(cls) -> None:
    reaction = _active_sulfate_transport_reaction()

    assert cls().check_membership(reaction).is_member is False


def test_broad_rna_context_wrappers_match_direct_participant_context() -> None:
    trna_reaction = _generic_trna_context_reaction()
    rrna_reaction = _generic_rrna_context_reaction()
    rna_reaction = _generic_rna_context_reaction()
    dna_reaction = _generic_dna_context_reaction()
    snrna_reaction = _snrna_context_reaction()

    assert (
        CatalyticActivityActingOnATRNA().check_membership_impl(trna_reaction).is_member
        is True
    )
    assert (
        CatalyticActivityActingOnRNA().check_membership_impl(trna_reaction).is_member
        is True
    )
    assert (
        CatalyticActivityActingOnANucleicAcid()
        .check_membership_impl(trna_reaction)
        .is_member
        is True
    )

    assert (
        CatalyticActivityActingOnARRNA().check_membership_impl(rrna_reaction).is_member
        is True
    )
    assert (
        CatalyticActivityActingOnRNA().check_membership_impl(rrna_reaction).is_member
        is True
    )
    assert (
        CatalyticActivityActingOnANucleicAcid()
        .check_membership_impl(rrna_reaction)
        .is_member
        is True
    )

    assert (
        CatalyticActivityActingOnRNA().check_membership_impl(rna_reaction).is_member
        is True
    )
    assert (
        CatalyticActivityActingOnANucleicAcid()
        .check_membership_impl(rna_reaction)
        .is_member
        is True
    )
    assert (
        CatalyticActivityActingOnRNA().check_membership_impl(snrna_reaction).is_member
        is True
    )
    assert (
        CatalyticActivityActingOnANucleicAcid()
        .check_membership_impl(snrna_reaction)
        .is_member
        is True
    )

    assert (
        CatalyticActivityActingOnRNA().check_membership_impl(dna_reaction).is_member
        is False
    )
    assert (
        CatalyticActivityActingOnANucleicAcid()
        .check_membership_impl(dna_reaction)
        .is_member
        is True
    )


def test_rna_context_wrappers_reject_protein_names_that_mention_rna() -> None:
    reaction = _reaction(
        left=[
            {
                "name": "[DNA-directed RNA polymerase]",
                "polymer_type": PolymerType.PROTEIN,
            },
            {"chebi_id": CHEBI_ATP},
        ],
        right=[
            {
                "name": "phospho-[DNA-directed RNA polymerase]",
                "polymer_type": PolymerType.PROTEIN,
            },
            {"chebi_id": CHEBI_ADP},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )

    assert (
        CatalyticActivityActingOnRNA().check_membership_impl(reaction).is_member
        is False
    )
    assert (
        CatalyticActivityActingOnANucleicAcid()
        .check_membership_impl(reaction)
        .is_member
        is False
    )


def test_rna_methyltransferases_match_generic_methylation_context() -> None:
    trna_reaction = _generic_trna_context_reaction()
    rrna_reaction = _generic_rrna_context_reaction()
    reverse_reaction = _reverse_trna_methylation_context_reaction()
    folate_reaction = _folate_trna_methylation_context_reaction()

    assert RNAMethyltransferase().check_membership_impl(trna_reaction).is_member is True
    assert (
        TRNAMethyltransferase().check_membership_impl(trna_reaction).is_member is True
    )
    assert RNAMethyltransferase().check_membership_impl(rrna_reaction).is_member is True
    assert (
        RRNAMethyltransferase().check_membership_impl(rrna_reaction).is_member is True
    )
    assert (
        TRNAMethyltransferase().check_membership_impl(reverse_reaction).is_member
        is True
    )
    assert (
        RNAMethyltransferase().check_membership_impl(folate_reaction).is_member is True
    )
    assert (
        TRNAMethyltransferase().check_membership_impl(folate_reaction).is_member is True
    )


def test_acetyltransferases_match_generic_acetyl_donor_context() -> None:
    n_acetyl_reaction = _generic_n_acetyltransferase_reaction()
    acetyl_phosphate_reaction = _acetyl_phosphate_n_acetyltransferase_reaction()
    o_acetyl_reaction = _generic_o_acetyltransferase_reaction()
    n_acetyl_o_acetyl_reaction = _n_acetyl_o_acetyltransferase_reaction()
    o_deacetyl_reaction = _o_deacetyl_acceptor_reaction()

    assert (
        Acetyltransferase().check_membership_impl(n_acetyl_reaction).is_member is True
    )
    assert (
        NAcetyltransferase().check_membership_impl(n_acetyl_reaction).is_member is True
    )
    assert NAcyltransferase().check_membership_impl(n_acetyl_reaction).is_member is True

    assert (
        Acetyltransferase().check_membership_impl(acetyl_phosphate_reaction).is_member
        is True
    )
    assert (
        NAcetyltransferase().check_membership_impl(acetyl_phosphate_reaction).is_member
        is True
    )

    assert (
        Acetyltransferase().check_membership_impl(o_acetyl_reaction).is_member is True
    )
    assert (
        OAcetyltransferase().check_membership_impl(o_acetyl_reaction).is_member is True
    )
    assert OAcyltransferase().check_membership_impl(o_acetyl_reaction).is_member is True

    assert (
        OAcetyltransferase().check_membership_impl(n_acetyl_o_acetyl_reaction).is_member
        is True
    )
    assert (
        NAcetyltransferase().check_membership_impl(n_acetyl_o_acetyl_reaction).is_member
        is False
    )

    assert (
        Acetyltransferase().check_membership_impl(o_deacetyl_reaction).is_member is True
    )
    assert (
        OAcetyltransferase().check_membership_impl(o_deacetyl_reaction).is_member
        is True
    )
    assert (
        OAcyltransferase().check_membership_impl(o_deacetyl_reaction).is_member is True
    )


def test_acetyltransferases_reject_hydrolysis_and_non_acetyl_coa_context() -> None:
    hydrolysis = _acetyl_coa_hydrolysis_reaction()
    phenylacetyl_transfer = _phenylacetyl_coa_transfer_reaction()

    assert Acetyltransferase().check_membership_impl(hydrolysis).is_member is False
    assert NAcetyltransferase().check_membership_impl(hydrolysis).is_member is False
    assert OAcetyltransferase().check_membership_impl(hydrolysis).is_member is False

    assert (
        Acetyltransferase().check_membership_impl(phenylacetyl_transfer).is_member
        is False
    )
    assert (
        NAcetyltransferase().check_membership_impl(phenylacetyl_transfer).is_member
        is False
    )
    assert (
        OAcetyltransferase().check_membership_impl(phenylacetyl_transfer).is_member
        is False
    )


def test_acyltransferases_match_generic_n_and_o_acyl_context() -> None:
    n_acyl_reaction = _generic_n_acyltransferase_reaction()
    o_acyl_reaction = _generic_o_acyltransferase_reaction()

    assert NAcyltransferase().check_membership_impl(n_acyl_reaction).is_member is True
    assert OAcyltransferase().check_membership_impl(n_acyl_reaction).is_member is False

    assert OAcyltransferase().check_membership_impl(o_acyl_reaction).is_member is True
    assert NAcyltransferase().check_membership_impl(o_acyl_reaction).is_member is False


def test_o_acyltransferase_rejects_n_acyl_lactone_context() -> None:
    reaction = _n_acyl_lactone_reaction()

    assert NAcyltransferase().check_membership_impl(reaction).is_member is True
    assert OAcyltransferase().check_membership_impl(reaction).is_member is False


def test_parent_acyltransferase_rejects_carrier_swap_and_sam_methylation() -> None:
    acyl_transfer = _parent_acyltransferase_reaction()
    coa_transfer = _coa_transferase_like_reaction()
    sam_methylation = _sam_sah_acyl_carrier_methylation_reaction()

    assert Acyltransferase().check_membership_impl(acyl_transfer).is_member is True
    assert Acyltransferase().check_membership_impl(coa_transfer).is_member is False
    assert Acyltransferase().check_membership_impl(sam_methylation).is_member is False


def test_protein_n_acyltransferase_matches_reverse_seryl_acetylation() -> None:
    reaction = _reverse_protein_n_acyltransferase_reaction()

    assert (
        ProteinNAcyltransferaseActivity().check_membership_impl(reaction).is_member
        is True
    )
