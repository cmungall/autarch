"""carbohydrate kinase activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.hexokinase import Hexokinase
from autarch.ontology.lipid_utils import (
    carbon_count,
    nitrogen_count,
    oxygen_count,
    phosphate_count,
    sulfur_count,
)

CHEBI_RHEA_PHOSPHATE = "CHEBI:16838"
CHEBI_N_ACYL_D_MANNOSAMINE = "CHEBI:16062"
CHEBI_N_ACYL_D_MANNOSAMINE_6_PHOSPHATE = "CHEBI:57666"

FREE_PHOSPHATE_IDS = {
    CHEBI_PHOSPHATE,
    CHEBI_RHEA_PHOSPHATE,
    "CHEBI:18367",  # phosphate(3-)
}

CARBOHYDRATE_CHEBI_IDS = {
    CHEBI_N_ACYL_D_MANNOSAMINE,
    CHEBI_N_ACYL_D_MANNOSAMINE_6_PHOSPHATE,
}

CARBOHYDRATE_NAME_TOKENS = (
    "allose",
    "arabino",
    "arabinose",
    "fructo",
    "fructose",
    "fuculose",
    "galacto",
    "galactate",
    "galactonate",
    "galactosamine",
    "galactose",
    "gluco",
    "gluconate",
    "glucosamine",
    "glucose",
    "heptose",
    "hexose",
    "manno",
    "mannosamine",
    "pentose",
    "rhamnulose",
    "ribo",
    "ribose",
    "ribulose",
    "sugar",
    "xylo",
    "xylulose",
)

NON_CARBOHYDRATE_CONTEXT_TOKENS = (
    "adenosine",
    "cytidine",
    "deoxyribonucleoside",
    "dna",
    "guanosine",
    "nucleotide",
    "protein",
    "ribonucleoside",
    "thymidine",
    "trna",
    "uridine",
)


class CarbohydrateKinaseActivity(ExplicitGoAggregate):
    """carbohydrate kinase activity."""

    GO_ID = "GO:0019200"
    CONCEPT_PHRASE = "carbohydrate kinase activity"
    CHILD_CLASSES = (Hexokinase,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _is_structural_carbohydrate_phosphorylation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Carbohydrate kinase activity: carbohydrate-like substrate "
                    "gains one phosphate from ATP or diphosphate"
                ),
            )

        return child_result


def _is_structural_carbohydrate_phosphorylation(reaction: Reaction) -> bool:
    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)

    has_atp_donor = CHEBI_ATP in left_ids and CHEBI_ADP in right_ids
    has_diphosphate_donor = (
        CHEBI_DIPHOSPHATE in left_ids
        and bool(FREE_PHOSPHATE_IDS.intersection(right_ids))
    )
    if not (has_atp_donor or has_diphosphate_donor):
        return False

    left_core = _core_participants(
        reaction.left_participants,
        {CHEBI_ATP, CHEBI_DIPHOSPHATE, CHEBI_H_PLUS},
    )
    right_core = _core_participants(
        reaction.right_participants,
        {CHEBI_ADP, CHEBI_H_PLUS, *FREE_PHOSPHATE_IDS},
    )

    if len(left_core) != 1 or len(right_core) != 1:
        return False

    substrate = left_core[0]
    product = right_core[0]
    if not _is_carbohydrate_like(substrate) or not _is_carbohydrate_like(product):
        return False

    if carbon_count(substrate) != carbon_count(product):
        return False

    return phosphate_count(product) == phosphate_count(substrate) + 1


def _core_participants(
    participants: list[Participant],
    excluded_chebi_ids: set[str],
) -> list[Participant]:
    core = [
        participant
        for participant in participants
        if participant.chebi_id not in excluded_chebi_ids
    ]
    structural_core = [
        participant
        for participant in core
        if participant.chebi_id or participant.smiles or participant.inchi
    ]
    return structural_core or core


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id for participant in participants if participant.chebi_id
    }


def _is_carbohydrate_like(participant: Participant) -> bool:
    if participant.polymer_type is not None:
        return False
    if participant.chebi_id not in CARBOHYDRATE_CHEBI_IDS:
        if not _has_carbohydrate_name(participant):
            return False
    if participant.is_thioester():
        return False

    mol = participant.get_mol()
    if mol is None:
        return True

    carbons = carbon_count(participant)
    if carbons < 3 or carbons > 12:
        return False
    if oxygen_count(participant) < 3:
        return False
    if nitrogen_count(participant) > 1 or sulfur_count(participant) > 0:
        return False
    return True


def _has_carbohydrate_name(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    if any(token in name for token in NON_CARBOHYDRATE_CONTEXT_TOKENS):
        return False
    return any(token in name for token in CARBOHYDRATE_NAME_TOKENS)
