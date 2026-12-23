"""CoA-ligase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_DIPHOSPHATE,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.cholate_coa_ligase import CholateCoALigase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.reaction import ReactionClass

_SPECTATOR_CHEBIS = {CHEBI_H_PLUS}
CHEBI_POLYPHOSPHATE = "CHEBI:16838"


class CoALigase(ReactionClass):
    """CoA-ligase activity."""

    GO_ID = "GO:0016405"
    CHILD_CLASSES = (CholateCoALigase,)

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(
            reaction, cls.CHILD_CLASSES
        ) or _has_coa_ligase_context(reaction)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "CoA-ligase",
        )
        if child_result.is_member:
            return child_result

        if _has_coa_ligase_direction(
            reaction.left_participants, reaction.right_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="CoA-ligase: ATP-dependent ligation of CoA to an acyl substrate",
            )

        if _has_coa_ligase_direction(
            reaction.right_participants, reaction.left_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="CoA-ligase: ATP-dependent ligation of CoA to an acyl substrate (reverse reaction orientation)",
            )

        return child_result


def _has_coa_ligase_context(reaction: Reaction) -> bool:
    return _has_coa_ligase_direction(
        reaction.left_participants, reaction.right_participants
    ) or _has_coa_ligase_direction(
        reaction.right_participants, reaction.left_participants
    )


def _has_coa_ligase_direction(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    substrate_ids = _participant_ids(substrate_participants)
    product_ids = _participant_ids(product_participants)
    return (
        CHEBI_ATP in substrate_ids
        and CHEBI_COA in substrate_ids
        and _has_activation_products(product_ids)
        and _has_acyl_coa_product(product_participants)
        and _has_acid_like_substrate(substrate_participants)
    )


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None
    }


def _has_activation_products(product_ids: set[str]) -> bool:
    return (
        CHEBI_AMP in product_ids
        and CHEBI_DIPHOSPHATE in product_ids
    ) or (
        CHEBI_ADP in product_ids
        and (CHEBI_PHOSPHATE in product_ids or CHEBI_POLYPHOSPHATE in product_ids)
    )


def _has_acyl_coa_product(participants: list[Participant]) -> bool:
    return any(_is_acyl_coa(participant) for participant in participants)


def _is_acyl_coa(participant: Participant) -> bool:
    if participant.chebi_id == CHEBI_COA:
        return False
    name = (participant.name or "").lower()
    return (
        "-coa" in name
        or " coenzyme a" in name
        or participant.is_thioester()
    )


def _has_acid_like_substrate(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id not in {
            CHEBI_ATP,
            CHEBI_COA,
            CHEBI_H_PLUS,
        }
        and (
            participant.is_carboxylic_acid()
            or _looks_like_acid_name(participant)
        )
        for participant in participants
        if participant.chebi_id not in _SPECTATOR_CHEBIS
    )


def _looks_like_acid_name(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return any(
        marker in name
        for marker in (
            "acid",
            "ate",
            "biotin",
            "carnitine",
        )
    )
