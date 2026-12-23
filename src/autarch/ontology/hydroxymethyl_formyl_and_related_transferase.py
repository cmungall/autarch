"""hydroxymethyl-, formyl- and related transferase activity.

Catalysis of the transfer of a hydroxymethyl- or formyl group from one
compound (donor) to another (acceptor).
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import (
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_SAH,
    CHEBI_SAM,
)
from autarch.ontology.transferase import Transferase


class HydroxymethylFormylAndRelatedTransferase(Transferase):
    """hydroxymethyl-, formyl- and related transferase activity.

    Catalysis of the transfer of a hydroxymethyl- or formyl group from one
    compound (donor) to another (acceptor).
    """

    GO_ID = "GO:0016742"
    EC_NUMBER_PREFIX = "2.1.2.-"
    ONE_CARBON_FOLATE_DONORS = {
        "CHEBI:15636",
        "CHEBI:195366",
        "CHEBI:57456",
        "CHEBI:57457",
    }
    TETRAHYDROFOLATE_FORMS = {"CHEBI:57453"}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for one-carbon transfer using tetrahydrofolate-derived carriers."""
        participant_chebis = {
            participant.chebi_id
            for participant in reaction.all_participants()
            if participant.chebi_id
        }
        if CHEBI_SAM in participant_chebis or CHEBI_SAH in participant_chebis:
            return ClassificationResult(
                is_member=False,
                explanation="SAM/SAH methyl-transfer chemistry is not a folate one-carbon transferase",
            )
        if CHEBI_ATP in participant_chebis:
            return ClassificationResult(
                is_member=False,
                explanation="ATP-dependent chemistry is not hydroxymethyl/formyl transferase activity",
            )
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

        has_forward_folate_cycle = bool(left_ids & self.ONE_CARBON_FOLATE_DONORS) and bool(
            right_ids & self.TETRAHYDROFOLATE_FORMS
        )
        has_reverse_folate_cycle = bool(left_ids & self.TETRAHYDROFOLATE_FORMS) and bool(
            right_ids & self.ONE_CARBON_FOLATE_DONORS
        )
        if not (has_forward_folate_cycle or has_reverse_folate_cycle):
            return ClassificationResult(
                is_member=False,
                explanation="No tetrahydrofolate one-carbon donor/product pair detected",
            )
        if (
            participant_chebis
            & {CHEBI_NAD_PLUS, CHEBI_NADH, CHEBI_NADP_PLUS, CHEBI_NADPH}
            and not _has_glycine_cleavage_one_carbon_signature(left_ids, right_ids)
            and not _has_glycine_cleavage_one_carbon_signature(right_ids, left_ids)
        ):
            return ClassificationResult(
                is_member=False,
                explanation="NAD(P)-dependent redox chemistry is not hydroxymethyl/formyl transferase activity",
            )

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in self.ONE_CARBON_FOLATE_DONORS
            | self.TETRAHYDROFOLATE_FORMS
            | {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id not in self.ONE_CARBON_FOLATE_DONORS
            | self.TETRAHYDROFOLATE_FORMS
            | {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        if not left_core or not right_core:
            return ClassificationResult(
                is_member=False,
                explanation="No non-folate donor/acceptor pair to receive the transferred one-carbon unit",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Folate-dependent one-carbon transfer between a tetrahydrofolate carrier and a non-folate acceptor",
        )


CHEBI_CO2 = "CHEBI:16526"
CHEBI_GLYCINE = "CHEBI:57305"
CHEBI_METHYLENE_THF = "CHEBI:15636"
CHEBI_NH4 = "CHEBI:28938"
CHEBI_THF = "CHEBI:57453"


def _has_glycine_cleavage_one_carbon_signature(
    substrates: set[str],
    products: set[str],
) -> bool:
    """Return True for glycine/THF conversion to methylene-THF plus CO2/NH4."""
    return (
        CHEBI_GLYCINE in substrates
        and CHEBI_THF in substrates
        and CHEBI_METHYLENE_THF in products
        and {CHEBI_CO2, CHEBI_NH4} <= products
    )
