"""RNA methyltransferase activity."""

import re
from collections.abc import Callable

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_SAH, CHEBI_SAM
from autarch.ontology.biochemical_context_utils import is_rna_like
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.rrna_small_subunit_pseudouridine_methyltransferase_nep1 import (
    RRNASmallSubunitPseudouridineMethyltransferaseNep1,
)
from autarch.ontology.trna_cytidine_5_methyltransferase import TRNACytidine5Methyltransferase

_METHYL_TOKEN_PATTERN = re.compile(r"(?:mono|di|tri|tetra)?methyl")
_METHYL_TOKEN_COUNTS = {
    "methyl": 1,
    "monomethyl": 1,
    "dimethyl": 2,
    "trimethyl": 3,
    "tetramethyl": 4,
}
_RNA_O_METHYL_MARKERS = (
    "methoxy",
    "methyl ester",
    "monomethyl ester",
)
_RNA_THIOMETHYL_MARKERS = (
    "methylsulfanyl",
    "methylthio",
)


class RNAMethyltransferase(ReactionClass):
    """RNA methyltransferase activity."""

    GO_ID = "GO:0008173"
    CHILD_CLASSES = (
        TRNACytidine5Methyltransferase,
        RRNASmallSubunitPseudouridineMethyltransferaseNep1,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "RNA methyltransferase",
        )
        if child_result.is_member:
            return child_result

        if has_rna_methyltransferase_context(reaction, is_rna_like):
            return ClassificationResult(
                is_member=True,
                explanation="RNA methyltransferase: RNA methylation context",
            )

        return child_result


def has_rna_methyltransferase_context(
    reaction: Reaction,
    rna_predicate: Callable[[Participant], bool],
) -> bool:
    """Return True for RNA-context methyl transfer without position enumeration."""
    if not any(rna_predicate(participant) for participant in reaction.all_participants()):
        return False

    forward_sam = (
        _has_participant(reaction.left_participants, _is_sam)
        and _has_participant(reaction.right_participants, _is_sah)
        and _has_new_methylated_rna(
            reaction.right_participants,
            reaction.left_participants,
            rna_predicate,
        )
    )
    reverse_sam = (
        _has_participant(reaction.right_participants, _is_sam)
        and _has_participant(reaction.left_participants, _is_sah)
        and _has_new_methylated_rna(
            reaction.left_participants,
            reaction.right_participants,
            rna_predicate,
        )
    )
    if forward_sam or reverse_sam:
        return True

    return _has_folate_methyl_context(reaction) and _has_new_methylated_rna(
        reaction.right_participants,
        reaction.left_participants,
        rna_predicate,
    )


def _has_participant(
    participants: list[Participant],
    predicate: Callable[[Participant], bool],
) -> bool:
    return any(predicate(participant) for participant in participants)


def _is_sam(participant: Participant) -> bool:
    return (
        participant.chebi_id == CHEBI_SAM
        or "s-adenosyl-l-methionine" in (participant.name or "").lower()
    )


def _is_sah(participant: Participant) -> bool:
    return (
        participant.chebi_id == CHEBI_SAH
        or "s-adenosyl-l-homocysteine" in (participant.name or "").lower()
    )


def _has_new_methylated_rna(
    product_participants: list[Participant],
    substrate_participants: list[Participant],
    rna_predicate: Callable[[Participant], bool],
) -> bool:
    product_markers = _rna_methyl_marker_counts(product_participants, rna_predicate)
    substrate_markers = _rna_methyl_marker_counts(substrate_participants, rna_predicate)
    return any(
        count > substrate_markers.get(marker, 0)
        for marker, count in product_markers.items()
    )


def _rna_methyl_marker_counts(
    participants: list[Participant],
    rna_predicate: Callable[[Participant], bool],
) -> dict[str, int]:
    counts: dict[str, int] = {}
    for participant in participants:
        if not rna_predicate(participant):
            continue
        name = _without_thiomethyl_markers((participant.name or "").lower())
        for marker in _RNA_O_METHYL_MARKERS:
            if marker in name:
                counts[marker] = counts.get(marker, 0) + name.count(marker)
        methyl_count = sum(
            _METHYL_TOKEN_COUNTS[match.group(0)]
            for match in _METHYL_TOKEN_PATTERN.finditer(name)
        )
        if methyl_count:
            counts["methyl"] = counts.get("methyl", 0) + methyl_count
    return counts


def _without_thiomethyl_markers(name: str) -> str:
    for marker in _RNA_THIOMETHYL_MARKERS:
        name = name.replace(marker, "")
    return name


def _has_folate_methyl_context(reaction: Reaction) -> bool:
    participant_names = " ".join(
        participant.name or "" for participant in reaction.all_participants()
    ).lower()
    return "methylene" in participant_names and "tetrahydrofolate" in participant_names
