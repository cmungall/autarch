"""amino-acid dehydrogenase [NAD(P)+] activity."""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh2_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor,
)


class AminoAcidDehydrogenaseNADOrNADP(
    OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor
):
    """amino-acid dehydrogenase [NAD(P)+] activity."""

    GO_ID = "GO:0050018"
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = None

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check amino-acid dehydrogenase while excluding adjacent synthase chemistry."""
        label_lower = reaction.label.lower() if reaction.label else ""
        if "dehydroquinate" in label_lower:
            return ClassificationResult(
                is_member=False,
                explanation="Dehydroquinate synthase is outside amino-acid dehydrogenase",
            )
        return super().check_membership_impl(reaction)
