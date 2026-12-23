"""Heme-dependent oxidase reaction classification.

GO:0016675 is specifically "oxidoreductase activity, acting on a heme group
of donors" - this covers cytochrome oxidases and similar heme-dependent reactions.

History
-------

## 2025-12-22 (v2)

Major fix: GO:0016675 is a SPECIFIC term for heme-dependent oxidoreductases,
not general oxidases. The classifier was matching any O2→H2O/H2O2 reaction
(165 FP, 0 TP). Fixed by:
1. Requiring heme/cytochrome indicators in participant names or ChEBI IDs
2. This is a specialized classifier, not a general oxidase detector

## 2025-12-22 (v1)

Fixed false positives by excluding oxygenases. Key distinction:
- Oxidases: O2 is terminal electron acceptor → H2O or H2O2 (no NAD(P)H needed)
- Oxygenases: O2 atoms are incorporated into substrate (use NAD(P)H as reductant)
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.pattern_dsl import var, optional
from autarch.molecules import (
    oxygen, water, hydrogen_peroxide, h_plus, p,
)

CHEBI_FE_II = "CHEBI:29033"
CHEBI_FE_III = "CHEBI:29034"
CHEBI_NITRATE = "CHEBI:17632"
CHEBI_NITRITE = "CHEBI:16301"


class OxidoreductaseActingOnAHemeGroupOfDonors(Oxidoreductase):
    """oxidoreductase acting on a heme group of donors

    Examples:
    - Cytochrome c oxidase: cytochrome c + O2 → oxidized cytochrome c + H2O
    - Glucose oxidase: glucose + O2 → gluconate + H2O2
    - Monoamine oxidase: amine + O2 → aldehyde + NH3 + H2O2
    """

    GO_ID = "GO:0016675"  # oxidoreductase activity, acting on a heme group of donors
    EC_NUMBER_PREFIX = "1.9.-.-"  # oxygen as acceptor
    HEME_CHEBI_IDS = {
        "CHEBI:17627",   # heme (generic)
        "CHEBI:60344",   # heme b
        "CHEBI:30413",   # heme c
        "CHEBI:18070",   # cytochrome c (protein)
        "CHEBI:18367",   # cytochrome (generic)
    }
    HEME_LABEL_PATTERNS = ("cytochrome", "heme", "haem", "ferricytochrome", "ferrocytochrome")

    # Define patterns using DSL with operator overloading
    # Type as list[Reaction] for mypy compatibility
    PATTERNS: list[Reaction] = [
        # Terminal oxidation: substrate + O2 → product + H2O + H+?
        var("substrate") + p(oxygen) >> var("product") + p(water) + optional(h_plus),
        # Peroxide formation: substrate + O2 → product + H2O2
        var("substrate") + p(oxygen) >> var("product") + p(hydrogen_peroxide),
        # Complex oxidation: substrate1 + substrate2 + O2 → product1 + product2 + H2O + H+?
        var("substrate1") + var("substrate2") + p(oxygen)
        >> var("product1") + var("product2") + p(water) + optional(h_plus),
        # Multiple substrate oxidation with H2O2: substrate1 + substrate2 + O2 → product1 + product2 + H2O2
        var("substrate1") + var("substrate2") + p(oxygen)
        >> var("product1") + var("product2") + p(hydrogen_peroxide),
        # Simple oxidation without H+ production: substrate + O2 → product + H2O
        var("substrate") + p(oxygen) >> var("product") + p(water),
        # General O2-dependent reaction: substrate + O2 → product + byproduct
        var("substrate") + p(oxygen) >> var("product") + var("byproduct"),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a heme-dependent oxidase.

        GO:0016675 is "oxidoreductase activity, acting on a heme group of donors"
        This is a SPECIFIC class for cytochrome oxidases and similar enzymes.

        Strategy:
        1. MUST involve heme/cytochrome (by ChEBI ID or label pattern)
        2. Reduced heme/cytochrome must act as the electron donor
        3. Supported acceptors are nitrate or free Fe(III)
        """
        label_lower = reaction.label.lower() if reaction.label else ""

        if not self._has_heme_context(reaction, label_lower):
            return ClassificationResult(
                is_member=False,
                explanation="No heme/cytochrome involvement - GO:0016675 requires heme group donors"
            )

        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            label_lower,
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            label_lower,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )

        return forward

    def _check_direction(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
        label_lower: str,
    ) -> ClassificationResult:
        if self._has_nitrate_acceptor(donor_side, product_side):
            return ClassificationResult(
                is_member=True,
                explanation="Heme-group donor oxidoreductase: reduced cytochrome reduces nitrate to nitrite",
            )

        if self._has_ferric_iron_acceptor(label_lower):
            return ClassificationResult(
                is_member=True,
                explanation="Heme-group donor oxidoreductase: reduced cytochrome reduces Fe(III)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Heme/cytochrome present, but not a supported heme-donor nitrate or Fe(III) acceptor branch",
        )

    def _has_heme_context(self, reaction: Reaction, label_lower: str) -> bool:
        return any(
            participant.chebi_id in self.HEME_CHEBI_IDS
            for participant in reaction.left_participants + reaction.right_participants
        ) or any(pattern in label_lower for pattern in self.HEME_LABEL_PATTERNS)

    @staticmethod
    def _has_nitrate_acceptor(
        donor_side: list[Participant],
        product_side: list[Participant],
    ) -> bool:
        donor_ids = {participant.chebi_id for participant in donor_side}
        product_ids = {participant.chebi_id for participant in product_side}
        return (
            CHEBI_FE_II in donor_ids
            and CHEBI_NITRATE in donor_ids
            and CHEBI_FE_III in product_ids
            and CHEBI_NITRITE in product_ids
        )

    @staticmethod
    def _has_ferric_iron_acceptor(label_lower: str) -> bool:
        return (
            "fe(3+) + fe(ii)-[cytochrome" in label_lower
            and "= fe(2+) + fe(iii)-[cytochrome" in label_lower
        )
