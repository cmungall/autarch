"""O-methyltransferase activity."""

from __future__ import annotations

import re

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_SAH, CHEBI_SAM
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.gibberellin_a4_carboxyl_methyltransferase import (
    GibberellinA4CarboxylMethyltransferase,
)
from autarch.ontology.gibberellin_a9_o_methyltransferase import (
    GibberellinA9OMethyltransferase,
)
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.ten_hydroxydihydrosanguinarine_10_o_methyltransferase import (
    TenHydroxydihydrosanguinarine10OMethyltransferase,
)
from autarch.ontology.tocopherol_c_methyltransferase import TocopherolCMethyltransferase

_O_METHYL_SMARTS = Chem.MolFromSmarts("[OX2][CH3]")
_O_METHYL_PATTERN = re.compile(r"\bo(?:\([^)]*\)|[,'\-\s])*methyl")
_O_METHYL_NAME_MARKERS = (
    "methoxy",
    "methyl ester",
    "monomethyl ester",
)


class OMethyltransferase(ReactionClass):
    """O-methyltransferase activity."""

    GO_ID = "GO:0008171"
    CHILD_CLASSES = (
        TocopherolCMethyltransferase,
        TenHydroxydihydrosanguinarine10OMethyltransferase,
        GibberellinA9OMethyltransferase,
        GibberellinA4CarboxylMethyltransferase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(
            reaction, cls.CHILD_CLASSES
        ) or _has_sam_sah_pair(reaction)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "O-methyltransferase",
        )
        if child_result.is_member:
            return child_result

        if _has_sam(reaction.left_participants) and _has_sah(
            reaction.right_participants
        ):
            if _has_new_o_methyl_product(
                reaction.right_participants, reaction.left_participants
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation="O-methyltransferase: SAM-dependent formation of a new O-methyl product",
                )

        if _has_sam(reaction.right_participants) and _has_sah(
            reaction.left_participants
        ):
            if _has_new_o_methyl_product(
                reaction.left_participants, reaction.right_participants
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation="O-methyltransferase: SAM-dependent formation of a new O-methyl product (reverse reaction orientation)",
                )

        return child_result


def _has_sam_sah_pair(reaction: Reaction) -> bool:
    return (
        _has_sam(reaction.left_participants) and _has_sah(reaction.right_participants)
    ) or (
        _has_sam(reaction.right_participants) and _has_sah(reaction.left_participants)
    )


def _has_sam(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id == CHEBI_SAM
        or "s-adenosyl-l-methionine" in (participant.name or "").lower()
        for participant in participants
    )


def _has_sah(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id == CHEBI_SAH
        or "s-adenosyl-l-homocysteine" in (participant.name or "").lower()
        for participant in participants
    )


def _has_new_o_methyl_product(
    product_participants: list[Participant],
    substrate_participants: list[Participant],
) -> bool:
    product_count = _o_methyl_structural_count(product_participants)
    substrate_count = _o_methyl_structural_count(substrate_participants)
    if product_count > substrate_count:
        return True

    substrate_markers = set(_o_methyl_name_markers(substrate_participants))
    return any(
        marker not in substrate_markers
        for marker in _o_methyl_name_markers(product_participants)
    )


def _o_methyl_structural_count(participants: list[Participant]) -> int:
    count = 0
    for participant in participants:
        if participant.chebi_id in {CHEBI_SAM, CHEBI_SAH}:
            continue
        mol = participant.get_mol()
        if mol is None or _O_METHYL_SMARTS is None:
            continue
        count += len(mol.GetSubstructMatches(_O_METHYL_SMARTS))
    return count


def _o_methyl_name_markers(participants: list[Participant]) -> list[str]:
    markers: list[str] = []
    for participant in participants:
        name = (participant.name or "").lower()
        markers.extend(_O_METHYL_PATTERN.findall(name))
        markers.extend(marker for marker in _O_METHYL_NAME_MARKERS if marker in name)
    return markers
