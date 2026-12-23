"""Protein-acting 2-oxoglutarate-dependent dioxygenase helper."""

from __future__ import annotations

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_CO2, CHEBI_H2O, CHEBI_H_PLUS, CHEBI_O2
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.reaction import (
    IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE,
    ReactionClass,
)
from autarch.ontology.two_oxoglutarate_dependent_dioxygenase import (
    CHEBI_2_OXOGLUTARATE,
    CHEBI_SUCCINATE,
)


class ProteinTwoOxoglutarateDependentDioxygenaseActivity(ReactionClass):
    """Protein-acting 2-oxoglutarate-dependent dioxygenase helper."""

    GO_ID: ClassVar[Optional[str]] = None
    EC_NUMBER_PREFIX = "1.14.11.-"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    LEFT_SPECTATORS = {CHEBI_2_OXOGLUTARATE, CHEBI_O2, CHEBI_H_PLUS}
    RIGHT_SPECTATORS = {CHEBI_SUCCINATE, CHEBI_CO2, CHEBI_H2O, CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            "Protein-acting 2-oxoglutarate-dependent dioxygenase: protein substrate oxygenation coupled to succinate and carbon dioxide formation",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            "Protein-acting 2-oxoglutarate-dependent dioxygenase: protein substrate oxygenation coupled to succinate and carbon dioxide formation (reverse reaction orientation)",
        )
        if reverse.is_member:
            return reverse

        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
        explanation: str,
    ) -> ClassificationResult:
        left_ids = {
            participant.chebi_id
            for participant in left_participants
            if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id
            for participant in right_participants
            if participant.chebi_id
        }
        if CHEBI_2_OXOGLUTARATE not in left_ids or CHEBI_O2 not in left_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires 2-oxoglutarate and dioxygen cosubstrates",
            )
        if CHEBI_SUCCINATE not in right_ids or CHEBI_CO2 not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires succinate and carbon dioxide coproducts",
            )

        left_reactive = [
            participant
            for participant in left_participants
            if participant.chebi_id not in self.LEFT_SPECTATORS
        ]
        right_reactive = [
            participant
            for participant in right_participants
            if participant.chebi_id not in self.RIGHT_SPECTATORS
        ]
        if not any(is_protein_like(participant) for participant in left_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a protein-like substrate",
            )
        if not any(is_protein_like(participant) for participant in right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a protein-like product",
            )

        return ClassificationResult(is_member=True, explanation=explanation)
