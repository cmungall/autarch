"""glycerophospholipase activity.

Catalysis of hydrolysis of glycerophospholipids to smaller lipid fragments and
phosphate-containing alcohol products.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import Moiety
from autarch.molecules import CHEBI_H2O
from autarch.ontology.lipid_utils import (
    carbon_count,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass


ACYL_GLYCEROPHOSPHO_SUBSTRATE_MARKERS = (
    "1-acyl-sn-glycero-3-phospho",
    "2-acyl-sn-glycero-3-phospho",
    "1,2-diacyl-sn-glycero-3-phospho",
    "n-acyl-1,2-diacyl-sn-glycero-3-phospho",
)

DEACYLATED_GLYCEROPHOSPHO_PRODUCT_MARKERS = (
    "1-acyl-sn-glycero-3-phospho",
    "2-acyl-sn-glycero-3-phospho",
    "sn-glycero-3-phospho",
    "sn-glycerol 3-phospho",
)

DIACYL_LIPID_PRODUCT_MARKERS = (
    "1,2-diacyl-sn-glycerol",
    "1,2-diacyl-sn-glycero-3-phosphate",
)


def _participants_text(participants: list[Participant]) -> str:
    """Return normalized participant names for RHEA generic lipid context."""
    return " ".join(participant.name or "" for participant in participants).casefold()


def _has_acyl_glycerophospho_substrate_context(participants: list[Participant]) -> bool:
    """Return True for acylated glycerophospholipid substrate names."""
    text = _participants_text(participants)
    return any(marker in text for marker in ACYL_GLYCEROPHOSPHO_SUBSTRATE_MARKERS) or (
        "phosphatidyl" in text and "phospho" in text
    )


def _has_deacylated_glycerophospho_product_context(
    participants: list[Participant],
) -> bool:
    """Return True for lyso/deacylated glycerophospho product names."""
    text = _participants_text(participants)
    return any(marker in text for marker in DEACYLATED_GLYCEROPHOSPHO_PRODUCT_MARKERS)


def _has_diacyl_lipid_product_context(participants: list[Participant]) -> bool:
    """Return True for diacylglycerol or phosphatidate product names."""
    text = _participants_text(participants)
    return any(marker in text for marker in DIACYL_LIPID_PRODUCT_MARKERS)


def _has_fatty_acid_release(participants: list[Participant]) -> bool:
    """Return True when products release a fatty acid or generic carboxylate."""
    text = _participants_text(participants)
    if "fatty acid" in text or "carboxylate" in text:
        return True
    return any(
        participant.has_moiety(Moiety.CARBOXYL) and carbon_count(participant) >= 8
        for participant in participants
    )


class GlycerophospholipaseActivity(ReactionClass):
    """glycerophospholipase activity.

    Catalysis of hydrolysis of glycerophospholipids to smaller lipid fragments
    and phosphate-containing alcohol products.
    """

    GO_ID = "GO:0004620"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward.is_member:
            return forward
        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )
        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        if not any(participant.chebi_id == CHEBI_H2O for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires water as a hydrolytic substrate",
            )

        if not _has_acyl_glycerophospho_substrate_context(left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Expected an acylated glycerophospholipid substrate",
            )

        has_headgroup_cleavage_products = _has_diacyl_lipid_product_context(
            right_participants
        )
        has_deacylation_products = _has_fatty_acid_release(
            right_participants
        ) and _has_deacylated_glycerophospho_product_context(right_participants)
        if not (has_headgroup_cleavage_products or has_deacylation_products):
            return ClassificationResult(
                is_member=False,
                explanation="Products do not match glycerophospholipid headgroup cleavage or acyl-chain hydrolysis",
            )

        return ClassificationResult(
            is_member=True,
            explanation=(
                "Glycerophospholipase activity: hydrolysis of an acylated "
                "glycerophospholipid into characteristic lipid fragments"
            ),
        )
