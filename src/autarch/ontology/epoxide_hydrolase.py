"""Epoxide Hydrolase reaction classification using structural ring opening.

Epoxide Hydrolases are ultra-specific hydrolases that open epoxide rings
by adding water across the ring. These enzymes are crucial for detoxification
of reactive epoxides formed during xenobiotic metabolism.

Key biochemical signature: epoxide + H2O → diol

This tests our ability to recognize specific ring-opening reactions
and distinguish them from other hydrolases.

History
-------

## 2026-05-06

Replaced exact ChEBI checks and the generic Hydrolase parent gate with a
structural epoxide-opening rule. Epoxide hydrolysis is a hydration/ring-opening
reaction that can yield a single diol product, so it should not require the
generic bond-cleavage hydrolase pattern with multiple products.

## 2025-12-22

Fixed critical bug: classifier was not calling parent Hydrolase.check_membership_impl(),
causing it to match any 2-reactant hydrolysis reaction. Now properly inherits from
Hydrolase and requires epoxide-specific ChEBI IDs.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.ether_hydrolase import EtherHydrolase
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE


class EpoxideHydrolase(EtherHydrolase):
    """epoxide hydrolase

    Examples:
    - Microsomal epoxide hydrolase: benzo[a]pyrene epoxide detoxification
    - Soluble epoxide hydrolase: fatty acid epoxide metabolism
    - Cholesterol 5,6-epoxide hydrolase: sterol metabolism

    This is ULTRA-SPECIFIC:
    - Only ~20-30 reactions in databases
    - Requires epoxide substrate (3-membered oxygen ring)
    - Forms vicinal diol products
    - Essential for detoxification
    """

    GO_ID = "GO:0004301"  # epoxide hydrolase activity
    EC_NUMBER_PREFIX = "3.3.2.10"  # epoxide hydrolase activity
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    LEFT_SPECTATOR_CHEBIS = {CHEBI_H2O, CHEBI_H_PLUS}
    RIGHT_SPECTATOR_CHEBIS = {CHEBI_H_PLUS}
    EPOXIDE_PATTERN = Chem.MolFromSmarts("[O;r3]1[C;r3][C;r3]1")
    HYDROXYL_PATTERN = Chem.MolFromSmarts("[O;H1][C;!$(C=O)]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is epoxide hydrolase using RING-SPECIFIC criteria.

        EPOXIDE HYDROLASE SIGNATURE:
        1. Must be water-dependent ether hydrolysis
        2. Must lose a three-membered epoxide ring
        3. Should produce a vicinal diol/triol product
        4. Should not involve cofactors (enforced by EtherHydrolase)

        This tests recognition of specific ring chemistry!
        """
        ether_result = super().check_membership_impl(reaction)
        if not ether_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not epoxide hydrolysis: {ether_result.explanation}",
            )

        if not self._has_epoxide_to_vicinal_diol_hydration(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No epoxide ring opening to a vicinal diol detected",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Epoxide hydrolase: water opens an epoxide ring to a vicinal diol",
        )

    def _has_epoxide_to_vicinal_diol_hydration(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        left_reactive = [
            participant
            for participant in left_participants
            if participant.chebi_id not in self.LEFT_SPECTATOR_CHEBIS
            and participant.get_mol() is not None
        ]
        right_reactive = [
            participant
            for participant in right_participants
            if participant.chebi_id not in self.RIGHT_SPECTATOR_CHEBIS
            and participant.get_mol() is not None
        ]

        left_epoxides = sum(
            self._substructure_count(participant, self.EPOXIDE_PATTERN)
            for participant in left_reactive
        )
        right_epoxides = sum(
            self._substructure_count(participant, self.EPOXIDE_PATTERN)
            for participant in right_reactive
        )
        left_hydroxyls = sum(
            self._substructure_count(participant, self.HYDROXYL_PATTERN)
            for participant in left_reactive
        )
        right_hydroxyls = sum(
            self._substructure_count(participant, self.HYDROXYL_PATTERN)
            for participant in right_reactive
        )

        return left_epoxides > right_epoxides and right_hydroxyls >= left_hydroxyls + 2
