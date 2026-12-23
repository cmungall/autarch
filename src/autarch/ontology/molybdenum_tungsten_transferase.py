"""Molybdenum/tungsten transferase reaction classification.

Transferases (EC 2.10) that transfer molybdenum- or tungsten-containing
groups. The primary reaction is molybdopterin molybdotransferase, which
inserts molybdenum into the molybdopterin cofactor.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_AMP
from autarch.ontology.transferase import Transferase

CHEBI_ADENYLYL_MOLYBDOPTERIN = "CHEBI:62727"
CHEBI_MOLYBDATE = "CHEBI:36264"
CHEBI_MO_MOLYBDOPTERIN = "CHEBI:71302"


class MolybdenumTungstenTransferase(Transferase):
    """Catalysis of the reaction adenylyl-molybdopterin + molybdate = molybdenum cofactor + AMP."""

    GO_ID = "GO:0061599"  # molybdopterin molybdotransferase activity
    EC_NUMBER_PREFIX = "2.10.-.-"  # Transferring molybdenum or tungsten

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a molybdenum/tungsten transferase.

        Strategy:
        1. Require adenylyl-molybdopterin plus molybdate as substrates
        2. Require Mo-molybdopterin plus AMP as products
        """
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
        left_ids = {participant.chebi_id for participant in left_participants}
        right_ids = {participant.chebi_id for participant in right_participants}
        if {
            CHEBI_ADENYLYL_MOLYBDOPTERIN,
            CHEBI_MOLYBDATE,
        } <= left_ids and {CHEBI_MO_MOLYBDOPTERIN, CHEBI_AMP} <= right_ids:
            return ClassificationResult(
                is_member=True,
                explanation="Molybdenum/tungsten transferase: molybdate inserted into adenylyl-molybdopterin",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Missing adenylyl-molybdopterin + molybdate to Mo-molybdopterin + AMP signature",
        )
