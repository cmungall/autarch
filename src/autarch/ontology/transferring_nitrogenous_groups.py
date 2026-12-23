"""transferring nitrogenous groups."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.aromatic_amino_acid_transaminase import (
    AromaticAminoAcidTransaminase,
)
from autarch.ontology.transaminase import Transaminase


METHYLATION_LABEL_MARKERS = (
    "s-adenosyl-l-methionine",
    "s-adenosyl-l-homocysteine",
    "methyloxime",
)

NUCLEOTIDE_ACTIVATION_LABEL_MARKERS = (
    "atp",
    "adp",
    "amp",
    "gtp",
    "gdp",
    "gmp",
    "ctp",
    "utp",
    "diphosphate",
)

PYRIDOXINE_PHOSPHATE_SYNTHASE_LEFT_MARKERS = (
    "3-amino-2-oxopropyl phosphate",
    "1-deoxy-d-xylulose 5-phosphate",
)
PYRIDOXINE_PHOSPHATE_SYNTHASE_PRODUCT_MARKER = "pyridoxine 5'-phosphate"


class TransferringNitrogenousGroups(ExplicitEcAggregate):
    """transferring nitrogenous groups."""

    EC_NUMBER_PREFIX = "2.6.-.-"
    CHILD_CLASSES = (
        AromaticAminoAcidTransaminase,
        Transaminase,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check EC 2.6 membership via children plus simple parent contexts."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_oxime_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Transferase transferring nitrogenous groups: oxime/hydroxyimino "
                    "group transfer between carbonyl acceptors"
                ),
            )

        if _has_glutamine_amide_n_parent_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Transferase transferring nitrogenous groups: glutamine amide nitrogen "
                    "is transferred to a non-nucleotide acceptor with glutamate coproduct"
                ),
            )

        if _has_pyridoxine_phosphate_synthase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Transferase transferring nitrogenous groups: aminoketone phosphate "
                    "nitrogen incorporated into pyridoxine phosphate"
                ),
            )

        return child_result


def _has_oxime_transfer(reaction: Reaction) -> bool:
    left_text, right_text = _label_sides(reaction.label)
    label_text = left_text + right_text
    if not left_text or _contains_marker(label_text, METHYLATION_LABEL_MARKERS):
        return False

    if (
        _side_label_core_count_without_water(left_text) != 2
        or _side_label_core_count_without_water(right_text) != 2
    ):
        return False

    return _contains_marker(left_text, ("oxime", "hydroxyimino")) and _contains_marker(
        right_text, ("oxime", "hydroxyimino")
    )


def _has_glutamine_amide_n_parent_transfer(reaction: Reaction) -> bool:
    left_text, right_text = _label_sides(reaction.label)
    if not left_text:
        return False

    if "glutamine" not in left_text or "glutamate" not in right_text:
        return False

    if (
        _side_label_core_count_without_water(left_text) != 2
        or _side_label_core_count_without_water(right_text) != 2
    ):
        return False

    if _contains_marker(left_text + right_text, NUCLEOTIDE_ACTIVATION_LABEL_MARKERS):
        return False

    return _contains_marker(right_text, ("amino", "glucosamine", "archaeosine"))


def _has_pyridoxine_phosphate_synthase_context(reaction: Reaction) -> bool:
    left_text, right_text = _label_sides(reaction.label)
    if not left_text:
        return False

    if (
        _side_label_core_count_without_water(left_text) != 2
        or _side_label_core_count_without_water(right_text) != 2
    ):
        return False

    return _contains_marker(
        left_text,
        PYRIDOXINE_PHOSPHATE_SYNTHASE_LEFT_MARKERS,
    ) and _contains_marker(right_text, (PYRIDOXINE_PHOSPHATE_SYNTHASE_PRODUCT_MARKER,))


def _label_sides(label: str | None) -> tuple[str, str]:
    if not label or "=" not in label:
        return "", ""
    left_text, right_text = label.split("=", 1)
    return left_text.lower(), right_text.lower()


def _contains_marker(text: str, markers: tuple[str, ...]) -> bool:
    return any(marker in text for marker in markers)


def _side_label_core_count_without_water(side_text: str) -> int:
    parts = [part.strip() for part in side_text.split(" + ")]
    return sum(
        1
        for part in parts
        if part and _strip_label_stoichiometry(part) not in {"h(+)", "h2o"}
    )


def _strip_label_stoichiometry(part: str) -> str:
    tokens = part.split(maxsplit=1)
    if len(tokens) == 2 and tokens[0].isdigit():
        return tokens[1]
    return part
