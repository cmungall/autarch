"""carbon-oxygen lyases."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.adp_dependent_nadh_or_nadph_hydrate_dehydratase import (
    ADPDependentNADHOrNADPHHydrateDehydratase,
)
from autarch.ontology.atp_dependent_nadh_or_nadph_hydrate_dehydratase import (
    ATPDependentNADHOrNADPHHydrateDehydratase,
)
from autarch.ontology.carbon_oxygen_lyase_acting_on_phosphates import (
    CarbonOxygenLyaseActingOnPhosphates,
)
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.carbonate_dehydratase import CarbonateDehydratase
from autarch.ontology.gamma_humulene_synthase import GammaHumuleneSynthase
from autarch.ontology.glycerol_dehydratase import GlycerolDehydratase
from autarch.ontology.hydro_lyase import HydroLyase
from autarch.ontology.lipid_utils import (
    atom_count,
    carbon_count,
    count_pattern,
    oxygen_count,
)
from autarch.ontology.pectate_lyase import PectateLyase
from autarch.ontology.pinene_synthase import PineneSynthase
from autarch.ontology.prephenate_dehydratase import PrephenateDehydratase
from autarch.ontology.terpene_synthase import TerpeneSynthase
from autarch.ontology.three_hydroxyacyl_coa_dehydratase import (
    ThreeHydroxyacylCoADehydratase,
)

CHEBI_PYRUVATE = "CHEBI:15361"
CHEBI_HYDROSULFIDE = "CHEBI:29919"
CHEBI_ACETATE = "CHEBI:30089"

_ETHER_SMARTS = Chem.MolFromSmarts("[#6][OX2][#6]")
_CARBOXYLATE_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX1-,OX2H]")
_CARBONYL_SMARTS = Chem.MolFromSmarts("[CX3]=[OX1]")
_ALKENE_SMARTS = Chem.MolFromSmarts("[C;X3]=[C;X3]")
_THIOETHER_SMARTS = Chem.MolFromSmarts("[#6][SX2H0,SX2H1]")
_O_ACYL_HOMOSERINE_SMARTS = Chem.MolFromSmarts(
    "[NX3,NX4+][CH]([CX3](=[OX1])[OX1-,OX2H])[CH2][CH2][OX2][CX3](=[OX1])[#6]"
)
_AROMATIC_ATOM_SMARTS = Chem.MolFromSmarts("[a]")
_SALICYLATE_SMARTS = Chem.MolFromSmarts(
    "[c]1([CX3](=[OX1])[OX1-,OX2H])[c]([OX2H])[cH][cH][cH][cH]1"
)


class CarbonOxygenLyases(ExplicitEcAggregate):
    """carbon-oxygen lyases."""

    EC_NUMBER_PREFIX = "4.2.-.-"
    CHILD_CLASSES = (
        ADPDependentNADHOrNADPHHydrateDehydratase,
        ATPDependentNADHOrNADPHHydrateDehydratase,
        CarbonateDehydratase,
        GammaHumuleneSynthase,
        GlycerolDehydratase,
        PectateLyase,
        PrephenateDehydratase,
        CarbonOxygenLyaseActingOnPhosphates,
        HydroLyase,
        PineneSynthase,
        TerpeneSynthase,
        ThreeHydroxyacylCoADehydratase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return (
            super().supports_evaluation(reaction)
            or _has_conserved_ether_fragmentation_context(reaction)
            or _has_homoserine_sulfide_substitution_context(reaction)
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_conserved_ether_fragmentation_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "carbon-oxygen lyase: conserved C/O-only ether "
                    "fragmentation without water hydrolysis"
                ),
            )

        if _has_homoserine_sulfide_substitution_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "carbon-oxygen lyase: O-acyl homoserine releases acetate "
                    "while hydrosulfide forms homocysteine"
                ),
            )

        return child_result


def _has_homoserine_sulfide_substitution_context(reaction: Reaction) -> bool:
    """Return true for O-acyl homoserine sulfide substitution."""
    if any(
        participant.chebi_id == CHEBI_H2O
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    left_core = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    right_core = [
        participant
        for participant in reaction.right_participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    if len(left_core) != 2 or len(right_core) != 2:
        return False
    if _atom_profile(left_core) != _atom_profile(right_core):
        return False
    return (
        any(_is_o_acyl_homoserine_like(participant) for participant in left_core)
        and any(_is_hydrosulfide_like(participant) for participant in left_core)
        and any(_is_homocysteine_like(participant) for participant in right_core)
        and any(_is_acetate_like(participant) for participant in right_core)
    )


def _has_conserved_ether_fragmentation_context(reaction: Reaction) -> bool:
    """Return true for non-hydrolytic C-O ether fragmentation."""
    if any(
        participant.chebi_id == CHEBI_H2O
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    left_core = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    right_core = [
        participant
        for participant in reaction.right_participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]
    if len(left_core) != 1 or len(right_core) != 2:
        return False
    if not all(
        _is_carbon_oxygen_only(participant) for participant in left_core + right_core
    ):
        return False
    if _atom_profile(left_core) != _atom_profile(right_core):
        return False
    if _feature_total(left_core, carbon_count) < 6:
        return False
    if _feature_total(left_core, oxygen_count) < 5:
        return False

    substrate = left_core[0]
    substrate_ether_count = _pattern_count(substrate, _ETHER_SMARTS)
    if substrate_ether_count < 1:
        return False
    if _pattern_total(right_core, _ETHER_SMARTS) >= substrate_ether_count:
        return False
    if _pattern_total(right_core, _CARBOXYLATE_SMARTS) < 2:
        return False

    return (
        _has_glycolate_fumarate_products(right_core)
        or _has_duplicated_uronate_products(right_core)
        or _has_pyruvate_ether_fragmentation_products(right_core)
    )


def _has_glycolate_fumarate_products(products: list[Participant]) -> bool:
    """Return true for glycolate plus fumarate product context."""
    return any(_is_glycolate_like(product) for product in products) and any(
        _is_fumarate_like(product) for product in products
    )


def _has_duplicated_uronate_products(products: list[Participant]) -> bool:
    """Return true when a glycosidic uronate substrate splits symmetrically."""
    if len(products) != 2:
        return False
    if not _same_participant(products[0], products[1]):
        return False
    return all(
        carbon_count(product) == 6
        and oxygen_count(product) >= 6
        and _pattern_count(product, _CARBOXYLATE_SMARTS) == 1
        and _pattern_count(product, _CARBONYL_SMARTS) >= 2
        for product in products
    )


def _has_pyruvate_ether_fragmentation_products(products: list[Participant]) -> bool:
    """Return true for pyruvate-releasing C-O ether lyase products."""
    if len(products) != 2:
        return False

    pyruvate_indices = [
        index for index, product in enumerate(products) if _is_pyruvate_like(product)
    ]
    if len(pyruvate_indices) != 1:
        return False

    coproduct = products[1 - pyruvate_indices[0]]
    if _pattern_count(coproduct, _AROMATIC_ATOM_SMARTS) > 0:
        return _pattern_count(coproduct, _SALICYLATE_SMARTS) >= 1
    return (
        carbon_count(coproduct) >= 10
        and _pattern_count(coproduct, _CARBOXYLATE_SMARTS) >= 2
        and _ring_count(coproduct) == 1
    )


def _is_pyruvate_like(participant: Participant) -> bool:
    """Return true for pyruvate by identifier or small oxocarboxylate shape."""
    return participant.chebi_id == CHEBI_PYRUVATE or (
        carbon_count(participant) == 3
        and oxygen_count(participant) == 3
        and _pattern_count(participant, _CARBOXYLATE_SMARTS) == 1
        and _pattern_count(participant, _CARBONYL_SMARTS) == 2
    )


def _is_glycolate_like(participant: Participant) -> bool:
    """Return true for a C2 hydroxycarboxylate product."""
    return (
        carbon_count(participant) == 2
        and oxygen_count(participant) == 3
        and _pattern_count(participant, _CARBOXYLATE_SMARTS) == 1
        and _pattern_count(participant, _CARBONYL_SMARTS) == 1
    )


def _is_fumarate_like(participant: Participant) -> bool:
    """Return true for an alkene dicarboxylate product."""
    return (
        carbon_count(participant) == 4
        and oxygen_count(participant) == 4
        and _pattern_count(participant, _CARBOXYLATE_SMARTS) == 2
        and _pattern_count(participant, _ALKENE_SMARTS) == 1
    )


def _is_hydrosulfide_like(participant: Participant) -> bool:
    """Return true for hydrosulfide by identifier or single-sulfur shape."""
    return participant.chebi_id == CHEBI_HYDROSULFIDE or (
        carbon_count(participant) == 0
        and oxygen_count(participant) == 0
        and atom_count(participant, 16) == 1
    )


def _is_acetate_like(participant: Participant) -> bool:
    """Return true for acetate by identifier or C2 carboxylate shape."""
    return participant.chebi_id == CHEBI_ACETATE or (
        carbon_count(participant) == 2
        and oxygen_count(participant) == 2
        and _pattern_count(participant, _CARBOXYLATE_SMARTS) == 1
        and _pattern_count(participant, _CARBONYL_SMARTS) == 1
    )


def _is_homocysteine_like(participant: Participant) -> bool:
    """Return true for a C4 sulfur-containing amino acid product."""
    return (
        carbon_count(participant) == 4
        and oxygen_count(participant) == 2
        and atom_count(participant, 7) == 1
        and atom_count(participant, 16) == 1
        and _pattern_count(participant, _CARBOXYLATE_SMARTS) == 1
        and _pattern_count(participant, _THIOETHER_SMARTS) >= 1
    )


def _is_o_acyl_homoserine_like(participant: Participant) -> bool:
    """Return true for O-acyl homoserine donors."""
    return (
        carbon_count(participant) == 6
        and atom_count(participant, 7) == 1
        and atom_count(participant, 16) == 0
        and _pattern_count(participant, _CARBOXYLATE_SMARTS) >= 1
        and _pattern_count(participant, _O_ACYL_HOMOSERINE_SMARTS) >= 1
    )


def _is_carbon_oxygen_only(participant: Participant) -> bool:
    """Return true when all explicit heavy atoms are carbon or oxygen."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return all(atom.GetAtomicNum() in {6, 8} for atom in mol.GetAtoms())


def _same_participant(left: Participant, right: Participant) -> bool:
    """Return true when two participants expose the same structure or identifier."""
    if left.chebi_id is not None and left.chebi_id == right.chebi_id:
        return True
    return left.smiles is not None and left.smiles == right.smiles


def _feature_total(
    participants: list[Participant],
    feature_fn,
) -> int:
    """Sum a participant feature over a side of the reaction."""
    return sum(feature_fn(participant) for participant in participants)


def _atom_profile(participants: list[Participant]) -> tuple[int, int, int, int, int]:
    """Return C/O/N/S/P atom counts for a reaction side."""
    return (
        _feature_total(participants, carbon_count),
        _feature_total(participants, oxygen_count),
        sum(atom_count(participant, 7) for participant in participants),
        sum(atom_count(participant, 16) for participant in participants),
        sum(atom_count(participant, 15) for participant in participants),
    )


def _pattern_total(
    participants: list[Participant],
    pattern: Chem.Mol | None,
) -> int:
    """Count SMARTS matches across participants."""
    return sum(_pattern_count(participant, pattern) for participant in participants)


def _pattern_count(participant: Participant, pattern: Chem.Mol | None) -> int:
    """Count SMARTS matches in one participant."""
    return count_pattern(participant, pattern)


def _ring_count(participant: Participant) -> int:
    """Return ring count for one participant."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return len(mol.GetRingInfo().AtomRings())
