"""Oxidoreductase reducing C-O-C group reaction classification.

Oxidoreductases that reduce C-O-C (ether) bonds as acceptor (EC 1.23).
This includes lytic polysaccharide monooxygenases (LPMOs) that cleave
glycosidic bonds via an oxidative mechanism targeting C-O-C linkages.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS, CHEBI_NADPH, CHEBI_NADP_PLUS
from autarch.ontology.oxidoreductase import Oxidoreductase

CHEBI_VIOLAXANTHIN = "CHEBI:35288"
CHEBI_ZEAXANTHIN = "CHEBI:27547"
CHEBI_L_ASCORBATE = "CHEBI:38290"
CHEBI_L_DEHYDROASCORBATE = "CHEBI:58539"

LIGNAN_SUBSTRATE_TO_PRODUCT = {
    "CHEBI:67246": "CHEBI:40",  # (+)-lariciresinol -> (+)-pinoresinol
    "CHEBI:65004": "CHEBI:67246",  # (-)-secoisolariciresinol -> (+)-lariciresinol
    "CHEBI:67244": "CHEBI:67245",  # (-)-lariciresinol -> (-)-pinoresinol
    "CHEBI:67247": "CHEBI:67244",  # (+)-secoisolariciresinol -> (-)-lariciresinol
}


class OxidoreductaseReducingCOCGroup(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which a reducing C-O-C group acts as acceptor."""

    GO_ID = "GO:0120546"  # oxidoreductase activity, reducing C-O-C group as acceptor
    EC_NUMBER_PREFIX = "1.23.-.-"  # Oxidoreductases reducing C-O-C group

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an oxidoreductase acting on C-O-C groups.

        Strategy:
        1. Accept exact cached EC 1.23 participant branches
        2. Otherwise require oxidoreductase evidence from the parent class
        3. Look for ether bond (C-O-C) or LPMO indicators in reaction labels
        """
        exact_branch = self._check_exact_ec123_branch(reaction)
        if exact_branch.is_member:
            return exact_branch

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        label_lower = reaction.label.lower() if reaction.label else ""

        # Look for ether bond or LPMO indicators in label
        ether_indicators = [
            "c-o-c",
            "ether",
            "lytic polysaccharide monooxygenase",
            "lpmo",
        ]

        for indicator in ether_indicators:
            if indicator in label_lower:
                return ClassificationResult(
                    is_member=True,
                    explanation=f"C-O-C oxidoreductase: label contains '{indicator}'",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No C-O-C / ether bond indicators detected",
        )

    def _check_exact_ec123_branch(self, reaction: Reaction) -> ClassificationResult:
        """Check exact participant branches for cached EC 1.23 examples."""
        ascorbate_branch = self._check_ascorbate_violaxanthin_branch(reaction)
        if ascorbate_branch.is_member:
            return ascorbate_branch

        lignan_branch = self._check_nadp_lignan_branch(reaction)
        if lignan_branch.is_member:
            return lignan_branch

        return ClassificationResult(
            is_member=False,
            explanation="No exact EC 1.23 participant branch matched",
        )

    def _check_ascorbate_violaxanthin_branch(self, reaction: Reaction) -> ClassificationResult:
        """Detect the ascorbate-linked de-epoxidation of violaxanthin to zeaxanthin."""
        left_ids = self._participant_ids(reaction.left_participants)
        right_ids = self._participant_ids(reaction.right_participants)
        if set(left_ids) != {CHEBI_VIOLAXANTHIN, CHEBI_L_ASCORBATE}:
            return ClassificationResult(
                is_member=False,
                explanation="Requires violaxanthin and L-ascorbate substrates",
            )
        if set(right_ids) != {CHEBI_ZEAXANTHIN, CHEBI_L_DEHYDROASCORBATE, CHEBI_H2O}:
            return ClassificationResult(
                is_member=False,
                explanation="Requires zeaxanthin, L-dehydroascorbate, and water products",
            )

        return ClassificationResult(
            is_member=True,
            explanation="C-O-C oxidoreductase: ascorbate-linked de-epoxidation of violaxanthin to zeaxanthin",
        )

    def _check_nadp_lignan_branch(self, reaction: Reaction) -> ClassificationResult:
        """Detect NADP-linked lignan C-O-C redox/cyclization pairs."""
        left_ids = self._participant_ids(reaction.left_participants)
        right_ids = self._participant_ids(reaction.right_participants)
        if CHEBI_NADP_PLUS not in left_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires NADP+ on the substrate side",
            )
        if CHEBI_NADPH not in right_ids or CHEBI_H_PLUS not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires NADPH and hydron products",
            )

        left_core = [chebi_id for chebi_id in left_ids if chebi_id != CHEBI_NADP_PLUS]
        right_core = [
            chebi_id
            for chebi_id in right_ids
            if chebi_id not in {CHEBI_NADPH, CHEBI_H_PLUS}
        ]
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Expected one lignan substrate and one lignan product",
            )
        if LIGNAN_SUBSTRATE_TO_PRODUCT.get(left_core[0]) != right_core[0]:
            return ClassificationResult(
                is_member=False,
                explanation="Lignan branch does not match a supported EC 1.23 pair",
            )

        return ClassificationResult(
            is_member=True,
            explanation="C-O-C oxidoreductase: NADP-linked lignan redox/cyclization pair",
        )

    @staticmethod
    def _participant_ids(participants: list[Participant]) -> list[str]:
        """Return ChEBI identifiers for participants with known IDs."""
        return [participant.chebi_id for participant in participants if participant.chebi_id]
