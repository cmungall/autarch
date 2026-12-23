"""squalene-hopene cyclase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_SQUALENE = "CHEBI:15440"


class SqualeneHopeneCyclaseActivity(ReactionClass):
    """squalene-hopene cyclase activity."""

    GO_ID = "GO:0051007"
    EC_NUMBER_PREFIX = "5.4.99.17"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.all_participants()
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrated squalene branches are adjacent lyase chemistry",
            )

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
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        left_core = _core_participants(left)
        right_core = _core_participants(right)

        if len(left_core) != 1 or left_core[0].chebi_id != CHEBI_SQUALENE:
            return ClassificationResult(
                is_member=False,
                explanation="Requires squalene as the substrate scaffold",
            )

        if len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Requires one cyclized hydrocarbon product",
            )

        product = right_core[0]
        if product.chebi_id == CHEBI_SQUALENE or not _is_hopene_like(product):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a cyclized C30 hydrocarbon product",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Squalene-hopene cyclase activity: cyclization of squalene to a hopene-like triterpene hydrocarbon",
        )


def _core_participants(participants: list[Participant]) -> list[Participant]:
    """Return participants other than hydron bookkeeping."""
    return [
        participant
        for participant in participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]


def _is_hopene_like(participant: Participant) -> bool:
    mol = participant.get_mol()
    if mol is None:
        return False
    carbon_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
    hetero_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() not in (1, 6))
    ring_count = mol.GetRingInfo().NumRings()
    return carbon_count == 30 and hetero_count == 0 and ring_count >= 4
