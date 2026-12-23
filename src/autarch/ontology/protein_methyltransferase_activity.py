"""protein methyltransferase activity.

Catalysis of the transfer of a methyl group to a protein substrate.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_SAH, CHEBI_SAM
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.reaction import (
    IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE,
    ReactionClass,
)


class ProteinMethyltransferaseActivity(ReactionClass):
    """protein methyltransferase activity.

    Catalysis of the transfer of a methyl group to a protein substrate.
    """

    GO_ID = "GO:0008276"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = {
            participant.chebi_id
            for participant in reaction.left_participants
            if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id
            for participant in reaction.right_participants
            if participant.chebi_id
        }

        left_proteins = [
            participant
            for participant in reaction.left_participants
            if is_protein_like(participant)
        ]
        right_proteins = [
            participant
            for participant in reaction.right_participants
            if is_protein_like(participant)
        ]
        if CHEBI_SAM in left_ids and CHEBI_SAH in right_ids:
            return self._protein_context_result(
                left_proteins,
                right_proteins,
                "Protein methyltransferase activity: SAM-dependent methyl transfer on a protein-like substrate",
            )

        if CHEBI_SAM in right_ids and CHEBI_SAH in left_ids:
            return self._protein_context_result(
                left_proteins,
                right_proteins,
                "Protein methyltransferase activity: SAM-dependent methyl transfer on a protein-like substrate (reverse reaction orientation)",
            )

        if self._has_methyl_dna_cysteine_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Protein methyltransferase activity: methylated DNA transfers a methyl group to a protein cysteine",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires SAM/SAH coupling or methyl-DNA transfer to a protein cysteine",
        )

    @staticmethod
    def _protein_context_result(
        left_proteins: list[Participant],
        right_proteins: list[Participant],
        explanation: str,
    ) -> ClassificationResult:
        if not left_proteins or not right_proteins:
            return ClassificationResult(
                is_member=False,
                explanation="Requires protein-like participants on both sides of the reaction",
            )

        return ClassificationResult(
            is_member=True,
            explanation=explanation,
        )

    @staticmethod
    def _has_methyl_dna_cysteine_transfer(reaction: Reaction) -> bool:
        """Detect methylated-DNA repair via methyl transfer to a protein cysteine."""
        left_names = " | ".join(
            (participant.name or "").lower()
            for participant in reaction.left_participants
        )
        right_names = " | ".join(
            (participant.name or "").lower()
            for participant in reaction.right_participants
        )
        return (
            "methyl" in left_names
            and " in dna" in left_names
            and "cystein" in left_names
            and "s-methyl" in right_names
            and "cystein" in right_names
            and " in dna" in right_names
        )
