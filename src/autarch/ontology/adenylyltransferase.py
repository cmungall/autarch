"""adenylyltransferase activity."""

import re

from autarch.datamodel import ClassificationResult, Participant, PolymerType, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CTP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
    CHEBI_UDP,
    CHEBI_UTP,
)
from autarch.ontology.ampylase import AMPylase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.nucleotidyltransferase import Nucleotidyltransferase
from autarch.ontology.reaction import (
    IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE,
    ReactionClass,
)

ADENINE_DONORS = {CHEBI_ATP, CHEBI_ADP}
NON_ADENINE_DONORS = {CHEBI_CTP, CHEBI_CDP, CHEBI_GTP, CHEBI_GDP, CHEBI_UTP, CHEBI_UDP}
PRENYL_ADENOSINE_MARKERS = ("dimethylallyl", "prenyl")
CHEBI_ADENYLYL_SULFATE = "CHEBI:58243"
CHEBI_SULFATE = "CHEBI:16189"
CHEBI_ADENOSINE_PHOSPHORAMIDATE = "CHEBI:57890"
CHEBI_POLYPHOSPHATE = "CHEBI:16838"
PHOSPHATE_LEAVING_GROUPS = {CHEBI_PHOSPHATE, CHEBI_DIPHOSPHATE, CHEBI_POLYPHOSPHATE}
ADENOSYL_POLYPHOSPHATE_MARKERS = (
    "bis(5'-adenosyl)",
    "triphosphoadenylyl",
    "pppa2'p5'a",
)
RNA_3_PRIME_ADENYLATION_PRODUCT = "rna(n)-3'-adenine ribonucleotide"


class Adenylyltransferase(ReactionClass):
    """adenylyltransferase activity."""

    GO_ID = "GO:0070566"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = (AMPylase,)

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(
            reaction
        ) or aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Adenylyltransferase",
        )
        if child_result.is_member:
            return child_result

        if has_adenylyltransferase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Adenylyltransferase: adenine nucleotide donor transfers an "
                    "adenylyl group with phosphate leaving-group release"
                ),
            )

        return child_result


def has_adenylyltransferase_context(reaction: Reaction) -> bool:
    """Return true for simple adenine-nucleotide nucleotidyl transfer."""
    label = (reaction.label or "").lower()
    if any(marker in label for marker in PRENYL_ADENOSINE_MARKERS):
        return False

    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)
    if _label_has_free_atp_product(reaction.label or ""):
        return False

    if _matches_adenylyl_sulfate_context(reaction):
        return True
    if _matches_adenosyl_polyphosphate_synthesis(reaction):
        return True
    if _matches_rna_3_prime_adenylation(reaction):
        return True

    parent_result = Nucleotidyltransferase().check_membership_impl(reaction)
    if not parent_result.is_member:
        return False

    all_ids = left_ids | right_ids
    return bool(all_ids & ADENINE_DONORS) and not bool(all_ids & NON_ADENINE_DONORS)


def _label_has_free_atp_product(label: str) -> bool:
    label_parts = label.lower().split("=")
    if len(label_parts) < 2:
        return False
    product_label = label_parts[1]
    return re.search(r"(^|[^a-z])atp([^a-z]|$)", product_label) is not None


def _matches_adenylyl_sulfate_context(reaction: Reaction) -> bool:
    if _has_water(reaction):
        return False

    return any(
        _direction_matches_adenylyl_sulfate(left, right)
        for left, right in (
            (reaction.left_participants, reaction.right_participants),
            (reaction.right_participants, reaction.left_participants),
        )
    )


def _direction_matches_adenylyl_sulfate(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_ids = _participant_ids(left)
    right_ids = _participant_ids(right)

    if (
        CHEBI_SULFATE in left_ids
        and bool(left_ids & ADENINE_DONORS)
        and CHEBI_ADENYLYL_SULFATE in right_ids
        and bool(right_ids & PHOSPHATE_LEAVING_GROUPS)
    ):
        return True

    return {CHEBI_ADENYLYL_SULFATE, CHEBI_NH4} <= left_ids and {
        CHEBI_ADENOSINE_PHOSPHORAMIDATE,
        CHEBI_SULFATE,
    } <= right_ids


def _matches_adenosyl_polyphosphate_synthesis(reaction: Reaction) -> bool:
    if _has_water(reaction):
        return False

    return any(
        _direction_matches_adenosyl_polyphosphate(left, right, reaction.label or "")
        for left, right in (
            (reaction.left_participants, reaction.right_participants),
            (reaction.right_participants, reaction.left_participants),
        )
    )


def _direction_matches_adenosyl_polyphosphate(
    left: list[Participant],
    right: list[Participant],
    label: str,
) -> bool:
    left_ids = _participant_ids(left)
    right_ids = _participant_ids(right)
    if not left_ids & ADENINE_DONORS:
        return False
    if left_ids & NON_ADENINE_DONORS:
        return False
    if not right_ids & PHOSPHATE_LEAVING_GROUPS:
        return False

    left_core = [
        participant
        for participant in left
        if participant.chebi_id not in ADENINE_DONORS | {CHEBI_H_PLUS}
    ]
    if left_core:
        return False

    product_text = " ".join([label, *(_participant_text(participant) for participant in right)]).lower()
    return any(marker in product_text for marker in ADENOSYL_POLYPHOSPHATE_MARKERS)


def _matches_rna_3_prime_adenylation(reaction: Reaction) -> bool:
    if _has_water(reaction):
        return False

    return any(
        _direction_matches_rna_3_prime_adenylation(left, right)
        for left, right in (
            (reaction.left_participants, reaction.right_participants),
            (reaction.right_participants, reaction.left_participants),
        )
    )


def _direction_matches_rna_3_prime_adenylation(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_ids = _participant_ids(left)
    right_ids = _participant_ids(right)
    if CHEBI_ATP not in left_ids or CHEBI_DIPHOSPHATE not in right_ids:
        return False
    if left_ids & NON_ADENINE_DONORS:
        return False

    has_rna_substrate = any(
        participant.polymer_type == PolymerType.RNA and participant.polymer_index == "n"
        for participant in left
    )
    has_adenylated_rna_product = any(
        RNA_3_PRIME_ADENYLATION_PRODUCT in _participant_text(participant).lower()
        for participant in right
    )
    return has_rna_substrate and has_adenylated_rna_product


def _has_water(reaction: Reaction) -> bool:
    return any(
        participant.chebi_id == CHEBI_H2O
        for participant in reaction.left_participants + reaction.right_participants
    )


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id for participant in participants if participant.chebi_id
    }


def _participant_text(participant: Participant) -> str:
    return " ".join(part for part in (participant.name, participant.chebi_id) if part)
