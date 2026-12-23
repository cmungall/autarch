"""uridylyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import (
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

URIDYLYL_TEXT_MARKERS = ("udp-", "udp-monosaccharide")
OTHER_NUCLEOTIDYL_TEXT_MARKERS = ("cdp-", "gdp-", "ctp", "gtp")


def _reaction_text(reaction: Reaction) -> str:
    """Return normalized reaction and participant text."""
    return " ".join(
        [reaction.label]
        + [
            participant.name or ""
            for participant in reaction.left_participants + reaction.right_participants
        ]
    ).casefold()


class Uridylyltransferase(Nucleotidyltransferase):
    """uridylyltransferase activity."""

    GO_ID = "GO:0070569"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE
    SPECIFIC_DONORS = {CHEBI_UTP, CHEBI_UDP}
    OTHER_DONORS = {CHEBI_CTP, CHEBI_CDP, CHEBI_GTP, CHEBI_GDP}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Restrict nucleotidyl transfer to uridylyl donors."""
        if self._is_udp_monosaccharide_formation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Uridylyltransferase: UTP-dependent UDP-monosaccharide formation",
            )

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return parent_result

        all_ids = {
            participant.chebi_id
            for participant in reaction.all_participants()
            if participant.chebi_id
        }
        text = _reaction_text(reaction)
        has_uridine_context = bool(all_ids & self.SPECIFIC_DONORS) or any(
            marker in text for marker in URIDYLYL_TEXT_MARKERS
        )
        if not has_uridine_context:
            return ClassificationResult(
                is_member=False,
                explanation="No uridylyl donor detected",
            )
        if all_ids & self.OTHER_DONORS or any(
            marker in text for marker in OTHER_NUCLEOTIDYL_TEXT_MARKERS
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Contains a non-uridylyl nucleotide donor",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Uridylyltransferase: nucleotidyl transfer using a uridine nucleotide donor",
        )

    @staticmethod
    def _is_udp_monosaccharide_formation(reaction: Reaction) -> bool:
        """Detect generic UTP + monosaccharide 1-phosphate activation."""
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
        if CHEBI_UTP not in left_ids or CHEBI_DIPHOSPHATE not in right_ids:
            return False

        text = _reaction_text(reaction)
        return (
            "monosaccharide 1-phosphate" in text
            and "udp-monosaccharide" in text
        )
