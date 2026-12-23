"""succinyltransferase activity.

Catalysis of transfer of a succinyl group from succinyl-CoA to an acceptor
substrate.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

SUCCINYL_COA_IDS = {"CHEBI:15380", "CHEBI:57292"}
PHOSPHATE_PRODUCT_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838"}


class SuccinyltransferaseActivity(ReactionClass):
    """succinyltransferase activity.

    Catalysis of transfer of a succinyl group from succinyl-CoA to an acceptor
    substrate.
    """

    GO_ID = "GO:0016748"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants, reaction.right_participants
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants, reaction.left_participants
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )
        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        left_ids = {participant.chebi_id for participant in left_participants}
        right_ids = {participant.chebi_id for participant in right_participants}
        if not any(
            participant.chebi_id in SUCCINYL_COA_IDS
            for participant in left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No succinyl-CoA donor detected",
            )
        if not any(
            participant.chebi_id == CHEBI_COA for participant in right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Requires released coenzyme A",
            )

        left_core = [
            participant
            for participant in left_participants
            if participant.chebi_id not in SUCCINYL_COA_IDS | {CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in right_participants
            if participant.chebi_id not in {CHEBI_COA, CHEBI_H_PLUS}
        ]
        if not left_core or not right_core:
            return ClassificationResult(
                is_member=False,
                explanation="Expected an acceptor substrate and a succinylated product",
            )
        if all(participant.chebi_id == CHEBI_H2O for participant in left_core):
            return ClassificationResult(
                is_member=False,
                explanation="Succinyl-CoA hydrolysis does not transfer succinyl to an acceptor",
            )
        if _has_succinyl_coa_ligase_signature(left_ids, right_ids):
            return ClassificationResult(
                is_member=False,
                explanation="NTP-dependent succinyl-CoA synthetase reaction is not succinyl transfer",
            )
        if _has_acyl_coa_condensation_signature(left_core, right_core):
            return ClassificationResult(
                is_member=False,
                explanation="Acyl-CoA thioester condensation is a C-acyltransferase context, not succinyl transfer to an external acceptor",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Succinyltransferase activity: succinyl-CoA donor releases CoA during succinyl transfer",
        )


def _has_succinyl_coa_ligase_signature(
    left_ids: set[str | None],
    right_ids: set[str | None],
) -> bool:
    """Return True for reversed succinyl-CoA synthetase chemistry."""
    return (
        bool(PHOSPHATE_PRODUCT_IDS & left_ids)
        and bool({CHEBI_ADP, CHEBI_GDP} & left_ids)
        and bool({CHEBI_ATP, CHEBI_GTP} & right_ids)
    )


def _has_acyl_coa_condensation_signature(
    left_core: list[Participant],
    right_core: list[Participant],
) -> bool:
    """Return True when the acceptor and product are both acyl-CoA thioesters."""
    non_water_acceptors = [
        participant for participant in left_core if participant.chebi_id != CHEBI_H2O
    ]
    return (
        bool(non_water_acceptors)
        and all(participant.is_thioester() for participant in non_water_acceptors)
        and any(participant.is_thioester() for participant in right_core)
    )
