"""xylosyltransferase activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.udp_xylosyltransferase_activity import (
    UDPXylosyltransferaseActivity,
)

CHEBI_DOLICHYL_XYLOSYL_PHOSPHATE = "CHEBI:58096"
CHEBI_DOLICHYL_PHOSPHATE = "CHEBI:57683"


class XylosyltransferaseActivity(ExplicitGoAggregate):
    """xylosyltransferase activity."""

    GO_ID = "GO:0042285"
    CONCEPT_PHRASE = "xylosyltransferase activity"
    CHILD_CLASSES = (UDPXylosyltransferaseActivity,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _is_lipid_linked_xylosyl_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "xylosyltransferase activity: dolichyl xylosyl phosphate "
                    "donates a xylosyl group with dolichyl phosphate release"
                ),
            )

        return child_result


def _is_lipid_linked_xylosyl_transfer(reaction: Reaction) -> bool:
    return _check_lipid_linked_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _check_lipid_linked_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _check_lipid_linked_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_ids = {participant.chebi_id for participant in left if participant.chebi_id}
    right_ids = {participant.chebi_id for participant in right if participant.chebi_id}
    if CHEBI_DOLICHYL_XYLOSYL_PHOSPHATE not in left_ids:
        return False
    if CHEBI_DOLICHYL_PHOSPHATE not in right_ids:
        return False

    right_products = [
        participant
        for participant in right
        if participant.chebi_id not in {CHEBI_DOLICHYL_PHOSPHATE, CHEBI_H_PLUS}
    ]
    return any(_has_xylosyl_marker(participant) for participant in right_products)


def _has_xylosyl_marker(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return "xylosyl" in name or "xylose" in name
