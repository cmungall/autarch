"""tRNA (guanine) methyltransferase activity.

Catalysis of the transfer of a methyl group from S-adenosyl-L-methionine to guanine in tRNA.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS, CHEBI_SAH, CHEBI_SAM
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_GUANOSINE_IN_TRNA = "CHEBI:74269"
METHYLATED_GUANOSINE_IN_TRNA = {
    "CHEBI:73542",
    "CHEBI:74445",
    "CHEBI:74480",
    "CHEBI:74481",
    "CHEBI:74513",
}


class TRNAGuanineMethyltransferaseActivity(ReactionClass):
    """tRNA (guanine) methyltransferase activity.

    Catalysis of the transfer of a methyl group from S-adenosyl-L-methionine to guanine in tRNA.
    """

    GO_ID = "GO:0016423"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        reaction_text = _reaction_text(reaction)
        if "trna" not in reaction_text or "rrna" in reaction_text:
            return ClassificationResult(
                is_member=False,
                explanation="Requires guanosine methylation in tRNA rather than rRNA",
            )

        forward = self._check_direction(
            left_participants=reaction.left_participants,
            right_participants=reaction.right_participants,
        )
        if forward:
            return ClassificationResult(
                is_member=True,
                explanation="tRNA (guanine) methyltransferase activity: SAM-dependent methylation of guanosine in tRNA",
            )

        reverse = self._check_direction(
            left_participants=reaction.right_participants,
            right_participants=reaction.left_participants,
        )
        if reverse:
            return ClassificationResult(
                is_member=True,
                explanation="tRNA (guanine) methyltransferase activity: SAM-dependent methylation of guanosine in tRNA (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires SAM/SAH coupling and the supported guanosine-in-tRNA to methylated-guanosine-in-tRNA branch",
        )

    @staticmethod
    def _check_direction(
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        if not any(_is_sam(participant) for participant in left_participants):
            return False
        if not any(_is_sah(participant) for participant in right_participants):
            return False

        left_core = _core_ids(left_participants)
        right_core = _core_ids(right_participants)
        return left_core == {CHEBI_GUANOSINE_IN_TRNA} and bool(
            right_core & METHYLATED_GUANOSINE_IN_TRNA
        )


def _core_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id
        for participant in participants
        if participant.chebi_id
        and not _is_sam(participant)
        and not _is_sah(participant)
        and not _is_hydron(participant)
    }


def _reaction_text(reaction: Reaction) -> str:
    names = [
        participant.name or ""
        for participant in reaction.left_participants + reaction.right_participants
    ]
    return " ".join([reaction.label or "", *names]).lower()


def _participant_name(participant: Participant) -> str:
    return (participant.name or "").lower()


def _is_sam(participant: Participant) -> bool:
    return (
        participant.chebi_id == CHEBI_SAM
        or "s-adenosyl-l-methionine" in _participant_name(participant)
    )


def _is_sah(participant: Participant) -> bool:
    return (
        participant.chebi_id == CHEBI_SAH
        or "s-adenosyl-l-homocysteine" in _participant_name(participant)
    )


def _is_hydron(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id == CHEBI_H_PLUS or name == "hydron" or "h(+)" in name
