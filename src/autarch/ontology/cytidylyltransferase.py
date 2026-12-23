"""cytidylyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import (
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CTP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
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


class Cytidylyltransferase(Nucleotidyltransferase):
    """cytidylyltransferase activity."""

    GO_ID = "GO:0070567"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    SPECIFIC_DONORS = {CHEBI_CTP, CHEBI_CDP}
    OTHER_DONORS = {CHEBI_GTP, CHEBI_GDP, CHEBI_UTP, CHEBI_UDP}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Restrict nucleotidyl transfer to cytidylyl donors."""
        if self._is_trna_cca_end_addition(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Cytidylyltransferase: CTP-dependent tRNA CCA-end addition",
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
                explanation="No cytidylyl donor detected",
            )
        if all_ids & self.OTHER_DONORS:
            return ClassificationResult(
                is_member=False,
                explanation="Contains a non-cytidylyl nucleotide donor",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Cytidylyltransferase: nucleotidyl transfer using a cytidine nucleotide donor",
        )

    @staticmethod
    def _is_trna_cca_end_addition(reaction: Reaction) -> bool:
        """Detect cached tRNA precursor to 3' CCA-end maturation."""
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
        if (
            {CHEBI_ATP, CHEBI_CTP} - left_ids
            or CHEBI_DIPHOSPHATE not in right_ids
        ):
            return False

        text = _reaction_text(reaction)
        return "trna precursor" in text and "3' cca end" in text
