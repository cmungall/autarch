"""oxidosqualene cyclase activity.

Catalysis of the cyclization of (S)-2,3-epoxysqualene to form a triterpene.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_OXIDOSQUALENE = "CHEBI:15441"


class OxidosqualeneCyclaseActivity(ReactionClass):
    """oxidosqualene cyclase activity.

    Catalysis of the cyclization of (S)-2,3-epoxysqualene to form a triterpene.
    """

    GO_ID = "GO:0031559"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.all_participants()
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrated oxidosqualene branches are ambiguous with adjacent lyase chemistry",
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
        left_core = [
            participant
            for participant in left
            if participant.chebi_id != CHEBI_H_PLUS
        ]
        right_core = [
            participant
            for participant in right
            if participant.chebi_id != CHEBI_H_PLUS
        ]

        if len(left_core) != 1 or left_core[0].chebi_id != CHEBI_OXIDOSQUALENE:
            return ClassificationResult(
                is_member=False,
                explanation="Requires (S)-2,3-epoxysqualene as the substrate scaffold",
            )

        if len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Requires one triterpene product",
            )

        product = right_core[0]
        if product.chebi_id == CHEBI_OXIDOSQUALENE or not self._is_cyclized_triterpene(
            product
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a cyclized triterpene-like product",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Oxidosqualene cyclase activity: cyclization of (S)-2,3-epoxysqualene to a triterpene scaffold",
        )

    @staticmethod
    def _is_cyclized_triterpene(participant: Participant) -> bool:
        mol = participant.get_mol()
        if mol is None:
            return False
        carbon_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
        oxygen_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 8)
        ring_count = mol.GetRingInfo().NumRings()
        return carbon_count == 30 and oxygen_count == 1 and ring_count >= 1
