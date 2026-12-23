"""oxidoreductase activity, acting on NAD(P)H."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
)
from autarch.ontology.acting_on_nadh_or_nadph import ActingOnNADHOrNADPH

REDUCED_TO_OXIDIZED_NICOTINAMIDE = {
    CHEBI_NADH: CHEBI_NAD_PLUS,
    CHEBI_NADPH: CHEBI_NADP_PLUS,
}

CHEBI_FE2 = "CHEBI:29033"
CHEBI_FE3 = "CHEBI:29034"
CHEBI_FERRIHEME_B = "CHEBI:55376"
CHEBI_FERROHEME_B = "CHEBI:60344"
CHEBI_GENERIC_ACCEPTOR_A = "CHEBI:13193"
CHEBI_GENERIC_REDUCED_ACCEPTOR_AH2 = "CHEBI:17499"


class OxidoreductaseActingOnNADHOrNADPH(ActingOnNADHOrNADPH):
    """oxidoreductase activity, acting on NAD(P)H."""

    GO_ID = "GO:0016651"
    EC_NUMBER_PREFIX = "1.6.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_ec16_reduced_nicotinamide_donor_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Oxidoreductase acting on NADH/NADPH: reduced nicotinamide "
                    "donor with transhydrogenase or ferric/heme reductase context"
                ),
            )

        return child_result


def _has_ec16_reduced_nicotinamide_donor_context(reaction: Reaction) -> bool:
    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)

    has_donor_pair = any(
        reduced in left_ids and oxidized in right_ids
        for reduced, oxidized in REDUCED_TO_OXIDIZED_NICOTINAMIDE.items()
    )
    if not has_donor_pair:
        return False

    if _has_transhydrogenase_acceptor_pair(left_ids, right_ids):
        return True

    return _has_generic_acceptor_pair(
        left_ids,
        right_ids,
    ) or _has_ferric_or_heme_reductase_pair(left_ids, right_ids)


def _has_generic_acceptor_pair(left_ids: set[str], right_ids: set[str]) -> bool:
    return (
        CHEBI_GENERIC_ACCEPTOR_A in left_ids
        and CHEBI_GENERIC_REDUCED_ACCEPTOR_AH2 in right_ids
    )


def _has_ferric_or_heme_reductase_pair(
    left_ids: set[str],
    right_ids: set[str],
) -> bool:
    return (
        CHEBI_FE3 in left_ids
        and CHEBI_FE2 in right_ids
        or CHEBI_FERRIHEME_B in left_ids
        and CHEBI_FERROHEME_B in right_ids
    )


def _has_transhydrogenase_acceptor_pair(
    left_ids: set[str],
    right_ids: set[str],
) -> bool:
    return (
        CHEBI_NAD_PLUS in left_ids
        and CHEBI_NADH in right_ids
        or CHEBI_NADP_PLUS in left_ids
        and CHEBI_NADPH in right_ids
    )


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id for participant in participants if participant.chebi_id
    }
