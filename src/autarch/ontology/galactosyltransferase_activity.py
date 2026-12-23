"""galactosyltransferase activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_UDP
from autarch.ontology.specific_hexosyltransferase_activity import (
    SpecificHexosyltransferaseActivity,
)


class GalactosyltransferaseActivity(SpecificHexosyltransferaseActivity):
    """galactosyltransferase activity."""

    GO_ID = "GO:0008378"
    CONCEPT_PHRASE = "galactosyltransferase activity"
    DONOR_IDS = frozenset({"CHEBI:18307", "CHEBI:66914"})
    PRODUCT_IDS = frozenset({CHEBI_UDP})

    CHEBI_RAFFINOSE = "CHEBI:16634"
    CHEBI_SUCROSE = "CHEBI:17992"
    CHEBI_GALACTOSYL_RAFFINOSE = "CHEBI:27603"
    CHEBI_STACHYOSE = "CHEBI:17164"
    CHEBI_GALACTINOL = "CHEBI:17505"
    CHEBI_MYO_INOSITOL = "CHEBI:17268"
    CHEBI_MONOGALACTOSYL_DIACYLGLYCEROL = "CHEBI:17615"
    CHEBI_DIGALACTOSYL_DIACYLGLYCEROL = "CHEBI:87082"
    CHEBI_DIACYLGLYCEROL = "CHEBI:17815"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        result = super().check_membership_impl(reaction)
        if result.is_member or reaction.is_transport_reaction():
            return result

        forward = self._check_non_nucleotide_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward.is_member:
            return forward

        reverse = self._check_non_nucleotide_direction(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )

        return result

    @classmethod
    def _check_non_nucleotide_direction(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        if cls._is_raffinose_disproportionation(left_participants, right_participants):
            return ClassificationResult(
                is_member=True,
                explanation="galactosyltransferase activity: raffinose donor transfers galactosyl group to raffinose",
            )
        if cls._is_galactinol_oligosaccharide_transfer(
            left_participants,
            right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="galactosyltransferase activity: galactinol donor transfers galactosyl group to an oligosaccharide acceptor",
            )
        if cls._is_galactolipid_disproportionation(
            left_participants,
            right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="galactosyltransferase activity: galactolipid donor transfers galactosyl group to a galactolipid acceptor",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No non-nucleotide galactosyl donor family matched",
        )

    @classmethod
    def _is_raffinose_disproportionation(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        right_ids = cls._participant_ids(right_participants)
        return (
            cls._participant_count(left_participants, cls.CHEBI_RAFFINOSE) >= 2
            and cls.CHEBI_GALACTOSYL_RAFFINOSE in right_ids
            and cls.CHEBI_SUCROSE in right_ids
        )

    @classmethod
    def _is_galactinol_oligosaccharide_transfer(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        left_ids = cls._participant_ids(left_participants)
        right_ids = cls._participant_ids(right_participants)
        if (
            cls.CHEBI_GALACTINOL not in left_ids
            or cls.CHEBI_MYO_INOSITOL not in right_ids
        ):
            return False
        return (
            cls.CHEBI_SUCROSE in left_ids
            and cls.CHEBI_RAFFINOSE in right_ids
        ) or (
            cls.CHEBI_RAFFINOSE in left_ids
            and cls.CHEBI_STACHYOSE in right_ids
        )

    @classmethod
    def _is_galactolipid_disproportionation(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        right_ids = cls._participant_ids(right_participants)
        return (
            cls._participant_count(
                left_participants,
                cls.CHEBI_MONOGALACTOSYL_DIACYLGLYCEROL,
            )
            >= 2
            and cls.CHEBI_DIGALACTOSYL_DIACYLGLYCEROL in right_ids
            and cls.CHEBI_DIACYLGLYCEROL in right_ids
        )

    @staticmethod
    def _participant_ids(participants: list[Participant]) -> set[str]:
        return {
            participant.chebi_id
            for participant in participants
            if participant.chebi_id
        }

    @staticmethod
    def _participant_count(participants: list[Participant], chebi_id: str) -> int:
        return sum(
            max(participant.count, 1)
            for participant in participants
            if participant.chebi_id == chebi_id
        )
