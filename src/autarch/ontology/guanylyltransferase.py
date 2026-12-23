"""guanylyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import (
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CTP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_UDP,
    CHEBI_UTP,
)
from autarch.ontology.nucleotidyltransferase import Nucleotidyltransferase
from autarch.ontology.reaction import IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE


def _reaction_text(reaction: Reaction) -> str:
    """Return normalized reaction and participant text."""
    return " ".join(
        [reaction.label]
        + [
            participant.name or ""
            for participant in reaction.left_participants + reaction.right_participants
        ]
    ).casefold()


class Guanylyltransferase(Nucleotidyltransferase):
    """guanylyltransferase activity."""

    GO_ID = "GO:0070568"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    SPECIFIC_DONORS = {CHEBI_GTP, CHEBI_GDP}
    OTHER_DONORS = {CHEBI_CTP, CHEBI_CDP, CHEBI_UTP, CHEBI_UDP}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Restrict nucleotidyl transfer to guanylyl donors."""
        if self._is_trna_his_guanylylation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Guanylyltransferase: GTP-dependent tRNA(His) 5'-end guanylylation",
            )

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return parent_result

        all_ids = {
            participant.chebi_id
            for participant in reaction.all_participants()
            if participant.chebi_id
        }
        if not (all_ids & self.SPECIFIC_DONORS):
            return ClassificationResult(
                is_member=False,
                explanation="No guanylyl donor detected",
            )
        if all_ids & self.OTHER_DONORS:
            return ClassificationResult(
                is_member=False,
                explanation="Contains a non-guanylyl nucleotide donor",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Guanylyltransferase: nucleotidyl transfer using a guanine nucleotide donor",
        )

    @staticmethod
    def _is_trna_his_guanylylation(reaction: Reaction) -> bool:
        """Detect ATP-assisted GTP transfer to the tRNA(His) 5' end."""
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
        if {CHEBI_ATP, CHEBI_GTP, CHEBI_H2O} - left_ids:
            return False
        if {CHEBI_AMP, CHEBI_DIPHOSPHATE} - right_ids:
            return False

        text = _reaction_text(reaction)
        return "trna(his)" in text and "phospho-guanosine" in text
