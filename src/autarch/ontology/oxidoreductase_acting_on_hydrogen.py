"""Oxidoreductase acting on hydrogen as donor.

EC 1.12: Hydrogenases that use molecular hydrogen (H2) as electron donor.

These enzymes catalyze the oxidation of H2:
- [NiFe]-hydrogenase: H2 + acceptor → 2H+ + reduced acceptor
- [FeFe]-hydrogenase: H2 + ferredoxin(ox) → 2H+ + ferredoxin(red)
- H2:NAD+ oxidoreductase: H2 + NAD+ → H+ + NADH
"""

import re

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase

# Molecular hydrogen
CHEBI_H2 = "CHEBI:18276"  # molecular hydrogen (dihydrogen)


class OxidoreductaseActingOnHydrogen(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which hydrogen acts as an electron donor.

    EC 1.12.x.x includes:
    - [NiFe]-hydrogenase: H2 + acceptor = 2 H+ + reduced acceptor
    - [FeFe]-hydrogenase: H2 + ferredoxin(ox) = 2 H+ + ferredoxin(red)
    - H2:NAD+ oxidoreductase: H2 + NAD+ = H+ + NADH

    Examples:
    - H2 + NAD+ = H+ + NADH
    - H2 + 2 ferricytochrome c3 = 2 H+ + 2 ferrocytochrome c3
    - H2 + acceptor = reduced acceptor
    """

    GO_ID = "GO:0016695"  # oxidoreductase activity, acting on hydrogen as donor
    EC_NUMBER_PREFIX = "1.12.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a hydrogenase (H2 as donor).

        Strategy:
        1. Must have molecular hydrogen (H2) as a reactant/donor
        2. Product-only H2 evolution is not enough
        This is a very specific class: H2 is the defining substrate.
        """
        # Check for molecular hydrogen as reactant (donor)
        if _has_h2(reaction.left_participants) or _label_has_h2_donor(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Hydrogenase: molecular hydrogen (H2) as electron donor",
            )

        if _has_h2(reaction.right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Molecular hydrogen is a product, not the donor",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No molecular hydrogen (H2) donor detected",
        )


def _has_h2(participants: list[Participant]) -> bool:
    """Return True when participants include molecular hydrogen."""
    return any(participant.chebi_id == CHEBI_H2 for participant in participants)


def _label_has_h2_donor(reaction: Reaction) -> bool:
    """Return True when the reaction label places H2/dihydrogen on the donor side."""
    if not reaction.label or "=" not in reaction.label:
        return False
    left_label = reaction.label.split("=", maxsplit=1)[0].lower()
    return any(
        re.fullmatch(r"(?:\d+\s+)?(?:h2|dihydrogen)", term.strip())
        for term in left_label.split("+")
    )
