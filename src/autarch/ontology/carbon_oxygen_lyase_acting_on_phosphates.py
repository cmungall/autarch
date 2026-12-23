"""carbon-oxygen lyase activity, acting on phosphates."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.gamma_humulene_synthase import GammaHumuleneSynthase
from autarch.ontology.lipid_utils import (
    carbon_count,
    count_pattern,
    is_prenyl_diphosphate_like,
    nitrogen_count,
    oxygen_count,
    phosphate_count,
    sulfur_count,
)
from autarch.ontology.pinene_synthase import PineneSynthase
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.terpene_synthase import TerpeneSynthase

CHEBI_RHEA_PHOSPHATE = "CHEBI:16838"
CHEBI_PHOSPHATE_3_MINUS = "CHEBI:18367"
PHOSPHATE_PRODUCT_IDS = {
    CHEBI_PHOSPHATE,
    CHEBI_RHEA_PHOSPHATE,
    CHEBI_PHOSPHATE_3_MINUS,
}
CHEBI_TRIPHOSPHATE = "CHEBI:18036"
PHOSPHATE_LEAVING_GROUP_IDS = PHOSPHATE_PRODUCT_IDS | {
    CHEBI_DIPHOSPHATE,
    CHEBI_TRIPHOSPHATE,
}
_CARBONYL_SMARTS = Chem.MolFromSmarts("[CX3]=[OX1]")
_CARBOXYLATE_SMARTS = Chem.MolFromSmarts("[CX3](=[OX1])[OX1-,OX2H]")
_HOMOSERINE_O_PHOSPHATE_SMARTS = Chem.MolFromSmarts(
    "[NX3,NX4+][CH]([CX3](=[OX1])[OX1-,OX2H])[CH2][CH2][OX2][PX4]"
)
_THREONINE_PRODUCT_SMARTS = Chem.MolFromSmarts(
    "[CH3][CH]([OX2H])[CH]([NX3,NX4+])[CX3](=[OX1])[OX1-,OX2H]"
)


class CarbonOxygenLyaseActingOnPhosphates(ReactionClass):
    """carbon-oxygen lyase activity, acting on phosphates."""

    GO_ID = "GO:0016838"
    EC_NUMBER_PREFIX = "4.2.3.-"
    CHILD_CLASSES = (
        TerpeneSynthase,
        PineneSynthase,
        GammaHumuleneSynthase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return (
            aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)
            or _is_water_captured_terpene_phosphate_lyase(
                reaction.left_participants,
                reaction.right_participants,
            )
            or _is_homoserine_phosphate_to_threonine_elimination(
                reaction.left_participants,
                reaction.right_participants,
            )
            or _is_carbonyl_forming_phosphate_elimination(
                reaction.left_participants,
                reaction.right_participants,
            )
            or _is_intramolecular_phosphate_elimination(
                reaction.left_participants,
                reaction.right_participants,
            )
        )

    def check_membership_impl(self, reaction: Reaction):
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Carbon-oxygen lyase acting on phosphates",
        )
        if child_result.is_member:
            return child_result

        if _is_water_captured_terpene_phosphate_lyase(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Carbon-oxygen lyase acting on phosphates: water-captured "
                    "terpene formation from a prenyl diphosphate with "
                    "diphosphate release"
                ),
            )

        if _is_homoserine_phosphate_to_threonine_elimination(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Carbon-oxygen lyase acting on phosphates: "
                    "O-phospho-homoserine undergoes water-coupled phosphate "
                    "elimination and rearrangement to threonine"
                ),
            )

        if _is_carbonyl_forming_phosphate_elimination(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Carbon-oxygen lyase acting on phosphates: phosphate "
                    "elimination forms a more carbonyl-rich product"
                ),
            )

        if _is_intramolecular_phosphate_elimination(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Carbon-oxygen lyase acting on phosphates: "
                    "intramolecular phosphate elimination forms a "
                    "dephosphorylated organic product"
                ),
            )

        return child_result


def _is_water_captured_terpene_phosphate_lyase(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Detect terpene alcohol/ether formation from prenyl diphosphate plus water."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False
    if not any(participant.chebi_id == CHEBI_DIPHOSPHATE for participant in right):
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    right_core = [
        participant
        for participant in right
        if participant.chebi_id not in {CHEBI_DIPHOSPHATE, CHEBI_H_PLUS}
    ]
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    substrate = left_core[0]
    product = right_core[0]
    if not _is_strict_prenyl_diphosphate(substrate):
        return False
    if (
        phosphate_count(product) > 0
        or nitrogen_count(product) > 0
        or sulfur_count(product) > 0
    ):
        return False

    substrate_carbons = carbon_count(substrate)
    if substrate_carbons not in {10, 15, 20}:
        return False
    if carbon_count(product) != substrate_carbons:
        return False
    if oxygen_count(product) != 1:
        return False
    return not _is_plain_prenyl_alcohol(product)


def _is_homoserine_phosphate_to_threonine_elimination(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Detect threonine synthase-style phosphate elimination."""
    if not any(participant.chebi_id == CHEBI_H2O for participant in left):
        return False
    if any(participant.chebi_id == CHEBI_H2O for participant in right):
        return False
    if not any(participant.chebi_id in PHOSPHATE_PRODUCT_IDS for participant in right):
        return False
    if any(participant.chebi_id == CHEBI_NH4 for participant in right):
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    right_core = [
        participant
        for participant in right
        if participant.chebi_id not in PHOSPHATE_PRODUCT_IDS | {CHEBI_H_PLUS}
    ]
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    substrate = left_core[0]
    product = right_core[0]
    if phosphate_count(substrate) != 1 or phosphate_count(product) != 0:
        return False
    if carbon_count(substrate) != 4 or carbon_count(product) != 4:
        return False
    if nitrogen_count(substrate) != 1 or nitrogen_count(product) != 1:
        return False
    if sulfur_count(substrate) != 0 or sulfur_count(product) != 0:
        return False
    if oxygen_count(product) >= oxygen_count(substrate):
        return False
    if count_pattern(substrate, _CARBOXYLATE_SMARTS) != 1:
        return False
    if count_pattern(product, _CARBOXYLATE_SMARTS) != 1:
        return False
    if count_pattern(substrate, _HOMOSERINE_O_PHOSPHATE_SMARTS) < 1:
        return False
    return count_pattern(product, _THREONINE_PRODUCT_SMARTS) >= 1


def _is_carbonyl_forming_phosphate_elimination(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Detect small phosphate eliminations that generate aldehyde/keto products."""
    if not any(participant.chebi_id in PHOSPHATE_PRODUCT_IDS for participant in right):
        return False
    if any(participant.chebi_id == CHEBI_H2O for participant in left) and not any(
        participant.chebi_id == CHEBI_NH4 for participant in right
    ):
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]
    right_core = [
        participant
        for participant in right
        if participant.chebi_id not in PHOSPHATE_PRODUCT_IDS | {CHEBI_H_PLUS, CHEBI_NH4}
    ]
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    substrate = left_core[0]
    product = right_core[0]
    if phosphate_count(substrate) < 1 or phosphate_count(product) > 0:
        return False
    if carbon_count(substrate) == 0 or carbon_count(product) != carbon_count(substrate):
        return False
    return _carbonyl_count(product) > _carbonyl_count(substrate)


def _is_intramolecular_phosphate_elimination(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    """Detect non-hydrolytic phosphate elimination from one organic substrate."""
    if any(participant.chebi_id == CHEBI_H2O for participant in left + right):
        return False
    if not any(
        participant.chebi_id in PHOSPHATE_LEAVING_GROUP_IDS for participant in right
    ):
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in {CHEBI_H_PLUS}
    ]
    right_core = [
        participant
        for participant in right
        if participant.chebi_id not in PHOSPHATE_LEAVING_GROUP_IDS | {CHEBI_H_PLUS}
    ]
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    substrate = left_core[0]
    product = right_core[0]
    if phosphate_count(substrate) < 1 or phosphate_count(product) > 0:
        return False
    if carbon_count(substrate) == 0 or carbon_count(product) != carbon_count(substrate):
        return False
    if nitrogen_count(product) != nitrogen_count(substrate):
        return False
    if sulfur_count(product) != sulfur_count(substrate):
        return False
    return oxygen_count(product) < oxygen_count(substrate)


def _is_strict_prenyl_diphosphate(participant: Participant) -> bool:
    """Return true for diphosphorylated C5-isoprenoid substrates."""
    return is_prenyl_diphosphate_like(participant) and phosphate_count(participant) == 2


def _is_plain_prenyl_alcohol(participant: Participant) -> bool:
    """Exclude direct prenyl-diphosphate hydrolysis to simple chain alcohols."""
    name = (participant.name or "").lower()
    return any(
        marker in name
        for marker in (
            "geraniol",
            "farnesol",
            "geranylgeraniol",
            "phytol",
        )
    )


def _carbonyl_count(participant: Participant) -> int:
    """Count carbonyl groups in one participant."""
    mol = participant.get_mol()
    if mol is None or _CARBONYL_SMARTS is None:
        return 0
    return len(mol.GetSubstructMatches(_CARBONYL_SMARTS))
