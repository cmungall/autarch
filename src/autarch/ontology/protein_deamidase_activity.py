"""Protein glutamine/asparagine deamidase helper."""

from __future__ import annotations

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS, CHEBI_NH3, CHEBI_NH4
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.reaction import (
    IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE,
    ReactionClass,
)

GLUTAMINYL_PROTEINS = {
    "CHEBI:30011",  # L-glutaminyl-[protein]
    "CHEBI:64722",  # N-terminal L-glutaminyl-[protein]
}
GLUTAMYL_PROTEINS = {
    "CHEBI:29973",  # L-glutamyl-[protein]
    "CHEBI:64721",  # N-terminal L-glutamyl-[protein]
}
ASPARAGINYL_PROTEINS = {
    "CHEBI:50347",  # L-asparaginyl-[protein]
    "CHEBI:50348",  # N-terminal L-asparaginyl-[protein]
}
ASPARTYL_PROTEINS = {
    "CHEBI:29961",  # L-aspartyl-[protein]
    "CHEBI:64720",  # N-terminal L-aspartyl-[protein]
}


class ProteinDeamidaseActivity(ReactionClass):
    """Protein glutamine/asparagine deamidase helper.

    Catalysis of water-dependent deamidation of glutaminyl or asparaginyl
    protein residues to the corresponding acidic residue with ammonia release.
    """

    GO_ID: ClassVar[Optional[str]] = None
    EC_NUMBER_PREFIX = "3.5.1.-"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    LEFT_SPECTATORS = {CHEBI_H2O, CHEBI_H_PLUS}
    RIGHT_SPECTATORS = {CHEBI_NH3, CHEBI_NH4, CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for protein glutamine/asparagine deamidation."""
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            "Protein deamidase activity: protein glutamine/asparagine side-chain hydrolysis releases ammonia",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            "Protein deamidase activity: protein glutamine/asparagine side-chain hydrolysis releases ammonia (reverse reaction orientation)",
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
        if not any(participant.chebi_id == CHEBI_H2O for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires water as a substrate",
            )
        if not any(_is_ammonia(participant) for participant in right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires ammonia or ammonium release",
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
        if any(
            _is_c_terminal_deamidation_participant(participant)
            for participant in left_reactive + right_reactive
        ):
            return ClassificationResult(
                is_member=False,
                explanation="C-terminal peptidyl deamidation is outside the protein-acting helper",
            )
        if _has_residue_conversion(left_reactive, right_reactive):
            return ClassificationResult(is_member=True, explanation=explanation)

        return ClassificationResult(
            is_member=False,
            explanation="No supported protein glutamine/asparagine deamidation pair detected",
        )


def _has_residue_conversion(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for glutamine->glutamate or asparagine->aspartate protein pairs."""
    return (
        any(_is_glutaminyl_protein(participant) for participant in substrates)
        and any(_is_glutamyl_protein(participant) for participant in products)
    ) or (
        any(_is_asparaginyl_protein(participant) for participant in substrates)
        and any(_is_aspartyl_protein(participant) for participant in products)
    )


def _is_glutaminyl_protein(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in GLUTAMINYL_PROTEINS or (
        is_protein_like(participant)
        and _mentions_any(name, ("glutaminyl", "glutamine"))
    )


def _is_glutamyl_protein(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in GLUTAMYL_PROTEINS or (
        is_protein_like(participant)
        and _mentions_any(name, ("glutamyl", "glutamate"))
    )


def _is_asparaginyl_protein(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in ASPARAGINYL_PROTEINS or (
        is_protein_like(participant)
        and _mentions_any(name, ("asparaginyl", "asparagine"))
    )


def _is_aspartyl_protein(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in ASPARTYL_PROTEINS or (
        is_protein_like(participant)
        and _mentions_any(name, ("aspartyl", "aspartate"))
    )


def _is_ammonia(participant: Participant) -> bool:
    if participant.chebi_id in {CHEBI_NH3, CHEBI_NH4}:
        return True
    return _mentions_any(
        (participant.name or "").lower(),
        ("nh3", "nh4", "ammonia", "ammonium"),
    )


def _is_c_terminal_deamidation_participant(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return "c-terminal" in name and (
        _mentions_any(name, ("glutamine", "glutaminyl", "asparagine", "asparaginyl"))
        or _mentions_any(name, ("glutamate", "glutamyl", "aspartate", "aspartyl"))
    )


def _mentions_any(text: str, terms: tuple[str, ...]) -> bool:
    return any(term in text for term in terms)
