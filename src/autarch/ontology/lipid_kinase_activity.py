"""lipid kinase activity.

Catalysis of ATP-dependent phosphorylation of a lipid substrate.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CTP,
    CHEBI_H_PLUS,
)
from autarch.ontology.lipid_utils import phosphate_count
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

LIPID_KINASE_DONOR_PAIRS = {
    CHEBI_ATP: CHEBI_ADP,
    CHEBI_CTP: CHEBI_CDP,
}
LIPID_NAME_MARKERS = (
    "diacyl",
    "phosphatidyl",
    "glycero-3-phospho",
    "acylsphing",
    "sphing",
    "ceramide",
)


def _name_text(participant: Participant) -> str:
    """Return a normalized participant name for lipid-family checks."""
    return (participant.name or "").casefold()


def _has_lipid_family_marker(participants: list[Participant]) -> bool:
    """Return True when a side has a lipid-family name marker."""
    return any(
        marker in _name_text(participant)
        for participant in participants
        for marker in LIPID_NAME_MARKERS
    )


def _lipid_phosphate_candidates(participants: list[Participant]) -> list[Participant]:
    """Return structured candidates when the side is lipid-family annotated."""
    if not _has_lipid_family_marker(participants):
        return []
    return [
        participant
        for participant in participants
        if participant.get_mol() is not None and participant.chebi_id != CHEBI_H_PLUS
    ]


class LipidKinaseActivity(ReactionClass):
    """lipid kinase activity.

    Catalysis of ATP-dependent phosphorylation of a lipid substrate.
    """

    GO_ID = "GO:0001727"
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
        donor_pair = next(
            (
                (donor, product)
                for donor, product in LIPID_KINASE_DONOR_PAIRS.items()
                if any(participant.chebi_id == donor for participant in left_participants)
                and any(participant.chebi_id == product for participant in right_participants)
            ),
            None,
        )
        if donor_pair is None:
            return ClassificationResult(
                is_member=False,
                explanation="Requires ATP/ADP or CTP/CDP phosphoryl-donor pair",
            )
        donor_id, product_id = donor_pair

        left_core = [
            participant
            for participant in left_participants
            if participant.chebi_id not in {donor_id, CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in right_participants
            if participant.chebi_id not in {product_id, CHEBI_H_PLUS}
        ]

        substrates = _lipid_phosphate_candidates(left_core)
        products = _lipid_phosphate_candidates(right_core)
        if len(substrates) != 1 or len(products) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Expected one lipid-family substrate and one lipid-family phosphate product",
            )

        if phosphate_count(products[0]) != phosphate_count(substrates[0]) + 1:
            return ClassificationResult(
                is_member=False,
                explanation="Lipid kinase products must gain exactly one phosphate group",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Lipid kinase activity: nucleotide-dependent phosphorylation of a lipid-family substrate",
        )
