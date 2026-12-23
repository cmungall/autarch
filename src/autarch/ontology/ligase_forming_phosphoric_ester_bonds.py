"""Ligase forming phosphoric ester bonds classification.

EC 6.5 ligases catalyze the formation of phosphodiester bonds,
primarily DNA and RNA ligases that seal nicks in nucleic acid strands.
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_AMP, CHEBI_ATP, CHEBI_DIPHOSPHATE
from autarch.ontology.ligase import Ligase

NUCLEIC_ACID_LIGASE_MARKERS = {
    "dna ligase",
    "rna ligase",
    "polynucleotide ligase",
    "dna nick",
}
PHOSPHORIC_ESTER_MARKERS = {
    "phosphodiester",
    "phosphoric ester",
    "cyclophospho",
}


def _reaction_text(reaction: Reaction) -> str:
    """Return normalized reaction and participant text."""
    return " ".join(
        [reaction.label or ""]
        + [
            participant.name or ""
            for participant in reaction.left_participants + reaction.right_participants
        ]
    ).casefold()


class LigaseFormingPhosphoricEsterBonds(Ligase):
    """ligase activity, forming phosphoric ester bonds

    Catalysis of the joining of two molecules via a phosphoric ester bond,
    with the concomitant hydrolysis of ATP or a similar triphosphate.

    Examples:
    - DNA ligase: seals single-strand nicks in double-stranded DNA
    - RNA ligase: joins RNA fragments
    - Polynucleotide ligase

    These enzymes form phosphodiester bonds in nucleic acid backbones.
    """

    GO_ID = "GO:0016886"  # ligase activity, forming phosphoric ester bonds
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = "6.5.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a phosphoric ester bond-forming ligase.

        Strategy:
        1. Must be a ligase (ATP-dependent bond formation)
        2. Look for phosphodiester/cyclic phosphate formation by label
        """
        text = _reaction_text(reaction)
        if self._is_cyclic_rna_phosphate_formation(reaction, text):
            return ClassificationResult(
                is_member=True,
                explanation="Phosphoric ester ligase: ATP-dependent cyclic RNA phosphate formation",
            )

        # First check if it's a ligase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a ligase: {parent_result.explanation}",
            )

        # Label-based detection for nucleic acid ligases.
        if any(marker in text for marker in NUCLEIC_ACID_LIGASE_MARKERS):
            return ClassificationResult(
                is_member=True,
                explanation="Phosphoric ester ligase: DNA/RNA ligase detected by label",
            )

        if any(marker in text for marker in PHOSPHORIC_ESTER_MARKERS):
            return ClassificationResult(
                is_member=True,
                explanation="Phosphoric ester ligase: phosphoric ester bond formation detected by label",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No phosphoric ester bond formation evidence",
        )

    @staticmethod
    def _is_cyclic_rna_phosphate_formation(reaction: Reaction, text: str) -> bool:
        """Detect RNA 3'-phosphate cyclization to a 2',3'-cyclic phosphate."""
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
        return (
            CHEBI_ATP in left_ids
            and CHEBI_AMP in right_ids
            and CHEBI_DIPHOSPHATE in right_ids
            and "rna" in text
            and "cyclophospho" in text
        )
