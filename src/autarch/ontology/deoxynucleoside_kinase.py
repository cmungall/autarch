"""deoxynucleoside kinase activity.

Catalysis of NTP-dependent phosphorylation of deoxynucleosides to the
corresponding 5'-monophosphates.
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_ADP, CHEBI_ATP, CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_RIBONUCLEOSIDE_5_TRIPHOSPHATE = "CHEBI:61557"
CHEBI_RIBONUCLEOSIDE_5_DIPHOSPHATE = "CHEBI:57930"


class DeoxynucleosideKinase(ReactionClass):
    """deoxynucleoside kinase activity.

    Catalysis of NTP-dependent phosphorylation of deoxynucleosides to the
    corresponding 5'-monophosphates.
    """

    GO_ID = "GO:0019136"
    EC_NUMBER_PREFIX = "2.7.1.145"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    DONOR_TO_PRODUCT = {
        CHEBI_ATP: CHEBI_ADP,
        CHEBI_RIBONUCLEOSIDE_5_TRIPHOSPHATE: CHEBI_RIBONUCLEOSIDE_5_DIPHOSPHATE,
    }

    SUBSTRATE_TO_PRODUCT = {
        "CHEBI:15698": "CHEBI:57566",
        "CHEBI:18274": "CHEBI:65317",
        "CHEBI:17748": "CHEBI:63528",
        "CHEBI:17172": "CHEBI:57673",
        "CHEBI:17256": "CHEBI:58245",
        "CHEBI:27596": "CHEBI:58777",
    }

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = [participant.chebi_id for participant in reaction.left_participants if participant.chebi_id]
        right_ids = [participant.chebi_id for participant in reaction.right_participants if participant.chebi_id]

        donor_product = [
            (donor, product)
            for donor, product in self.DONOR_TO_PRODUCT.items()
            if donor in left_ids and product in right_ids
        ]
        if not donor_product:
            return ClassificationResult(
                is_member=False,
                explanation="Requires ATP/ADP or generic NTP/NDP donor pair",
            )

        donor_ids = set(self.DONOR_TO_PRODUCT)
        donor_product_ids = set(self.DONOR_TO_PRODUCT.values())
        left_core = [chebi_id for chebi_id in left_ids if chebi_id not in donor_ids | {CHEBI_H_PLUS}]
        right_core = [chebi_id for chebi_id in right_ids if chebi_id not in donor_product_ids | {CHEBI_H_PLUS}]
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Expected one deoxynucleoside substrate and one monophosphate product",
            )

        substrate = left_core[0]
        product = right_core[0]
        if self.SUBSTRATE_TO_PRODUCT.get(substrate) != product:
            return ClassificationResult(
                is_member=False,
                explanation="Substrate/product branch does not match a supported deoxynucleoside kinase pair",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Deoxynucleoside kinase: NTP-dependent phosphorylation of a deoxynucleoside",
        )
