"""L-amino-acid N-acetyltransferase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import Moiety
from autarch.molecules import CHEBI_ACETYL_COA, CHEBI_COA, CHEBI_PHOSPHATE
from autarch.ontology.biochemical_context_utils import is_amino_acid_like
from autarch.ontology.lipid_utils import carbon_count
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_ACETYL_PHOSPHATE = "CHEBI:15351"
ACETYL_PHOSPHATE_IDS = {CHEBI_ACETYL_PHOSPHATE, "CHEBI:22191"}
PHOSPHATE_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838", "CHEBI:18367"}

SUPPORTED_N_ACETYL_L_PRODUCT_MARKERS = (
    "n-acetyl-l-",
    "n(alpha)-acetyl-l-",
    "n(6)-acetyl-l-lysine",
)

REJECTED_PRODUCT_MARKERS = (
    "n-acetyl-d-",
    "d-amino acid",
    "o-acetyl-",
    "phosphinothricin",
    "cephalosporin",
    "n(4)-acetyl-",
    "n(6)-acetyl-n(6)-hydroxy",
)


class LAminoAcidNAcetyltransferaseActivity(ReactionClass):
    """L-amino-acid N-acetyltransferase activity."""

    GO_ID = "GO:0140085"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            reaction.label,
            "right",
        )
        if forward.is_member:
            return forward
        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            reaction.label,
            "left",
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )
        return forward

    @staticmethod
    def _check_direction(
        left_participants: list[Participant],
        right_participants: list[Participant],
        label: str,
        product_label_side: str,
    ) -> ClassificationResult:
        if _is_acetyl_ornithine_glutamate_transfer(
            left_participants, right_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="L-amino-acid N-acetyltransferase activity: acetyl group transferred from N-acetyl-L-ornithine to L-glutamate",
            )

        left_ids = {
            participant.chebi_id
            for participant in left_participants
            if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id
            for participant in right_participants
            if participant.chebi_id
        }
        has_acetyl_donor = CHEBI_ACETYL_COA in left_ids or bool(
            ACETYL_PHOSPHATE_IDS & left_ids
        )
        has_leaving_group = CHEBI_COA in right_ids or bool(PHOSPHATE_IDS & right_ids)
        if not (has_acetyl_donor and has_leaving_group):
            return ClassificationResult(
                is_member=False,
                explanation="Requires an acetyl donor with CoA or phosphate leaving-group release",
            )

        product_text = _side_text(right_participants, label, product_label_side)
        if _has_rejected_product_context(
            product_text
        ) or not _has_supported_n_acetyl_l_product(product_text):
            return ClassificationResult(
                is_member=False,
                explanation="Requires N-acetyl-L-amino-acid product context",
            )

        substrates = [
            participant
            for participant in left_participants
            if is_amino_acid_like(participant)
        ]
        products = [
            participant
            for participant in right_participants
            if participant.has_moiety(Moiety.CARBOXYL)
            and carbon_count(participant) >= 4
        ]
        if not substrates or not products:
            return ClassificationResult(
                is_member=False,
                explanation="Requires amino-acid substrate and acetylated organic product",
            )

        for substrate in substrates:
            for product in products:
                if carbon_count(product) in {
                    carbon_count(substrate) + 2,
                    carbon_count(substrate),
                }:
                    return ClassificationResult(
                        is_member=True,
                        explanation="L-amino-acid N-acetyltransferase activity: acetyl transfer to an amino-acid substrate",
                    )

        return ClassificationResult(
            is_member=False, explanation="No amino-acid acetylation pattern detected"
        )


def _is_acetyl_ornithine_glutamate_transfer(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    """Return true for N-acetylornithine/glutamate transacetylation."""
    left_text = _participant_text(left_participants)
    right_text = _participant_text(right_participants)
    return (
        "n(2)-acetyl-l-ornithine" in left_text
        and "l-glutamate" in left_text
        and "n-acetyl-l-glutamate" in right_text
        and "l-ornithin" in right_text
    )


def _has_supported_n_acetyl_l_product(text: str) -> bool:
    """Return true when product text names an N-acetyl-L-amino-acid product."""
    return any(marker in text for marker in SUPPORTED_N_ACETYL_L_PRODUCT_MARKERS)


def _has_rejected_product_context(text: str) -> bool:
    """Return true for acetylation products outside GO:0140085."""
    return any(marker in text for marker in REJECTED_PRODUCT_MARKERS)


def _side_text(participants: list[Participant], label: str, label_side: str) -> str:
    """Return participant text plus the matching side of a reaction label."""
    return " ".join(
        [_participant_text(participants), _label_side_text(label, label_side)]
    ).lower()


def _participant_text(participants: list[Participant]) -> str:
    """Return normalized participant names."""
    return " ".join(participant.name or "" for participant in participants).lower()


def _label_side_text(label: str, side: str) -> str:
    """Return one side of a reaction label."""
    if "=" not in label:
        return label
    left, _, right = label.partition("=")
    return left if side == "left" else right
