"""sphingomyelin phosphodiesterase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass


def _participants_text(participants: list[Participant]) -> str:
    """Return normalized participant names."""
    return " ".join(participant.name or "" for participant in participants).casefold()


def _has_sphingomyelin_substrate_context(participants: list[Participant]) -> bool:
    """Return True for sphingomyelin substrate names."""
    return "sphingomyelin" in _participants_text(participants)


def _has_sphingomyelinase_products(participants: list[Participant]) -> bool:
    """Return True for the two supported sphingomyelin phosphodiesterase products."""
    text = _participants_text(participants)
    has_ceramide_like = "n-acylsphing" in text or "ceramide" in text
    return has_ceramide_like and (
        "phosphocholine" in text
        or ("choline" in text and ("1-phosphate" in text or "ceramide 1-phosphate" in text))
    )


class SphingomyelinPhosphodiesteraseActivity(ReactionClass):
    """sphingomyelin phosphodiesterase activity.

    Catalysis of sphingomyelin hydrolysis to ceramide-like and choline-bearing
    products, covering both phosphocholine release and phosphodiesterase D
    cleavage to ceramide 1-phosphate plus choline.
    """

    GO_ID = "GO:0004767"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward.is_member:
            return forward
        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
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
        if not any(participant.chebi_id == CHEBI_H2O for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires water as a hydrolytic substrate",
            )
        if not _has_sphingomyelin_substrate_context(left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Expected a sphingomyelin substrate",
            )
        if not _has_sphingomyelinase_products(right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Products do not match sphingomyelin phosphodiesterase cleavage",
            )
        return ClassificationResult(
            is_member=True,
            explanation="Sphingomyelin phosphodiesterase activity: hydrolysis of sphingomyelin to ceramide-like and choline-bearing products",
        )
