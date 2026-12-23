"""deacetylase activity.

Catalysis of the hydrolytic removal of an acetyl group with acetate release.
"""

from __future__ import annotations

import re

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_CO2,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_PHOSPHATE,
    CHEBI_SAH,
    CHEBI_SAM,
)
from autarch.ontology.lipid_utils import carbon_count
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

ACETATE_IDS = {"CHEBI:30089", "CHEBI:40480"}
_ACETYL_ACYL_PATTERN = Chem.MolFromSmarts("[CH3][CX3](=[OX1])[OX2,NX3,SX2]")


class DeacetylaseActivity(ReactionClass):
    """deacetylase activity.

    Catalysis of the hydrolytic removal of an acetyl group with acetate
    release.
    """

    GO_ID = "GO:0019213"
    EC_BROAD_XREFS = ["3.5.1.-", "3.1.1.-", "2.3.1.-"]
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

    @staticmethod
    def _check_direction(
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        if not any(
            participant.chebi_id == CHEBI_H2O for participant in left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Requires water as a hydrolytic substrate",
            )
        if not any(
            participant.chebi_id in ACETATE_IDS for participant in right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Requires acetate release",
            )
        if _has_excluded_context(left_participants, right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Acetate release occurs with non-deacetylase side chemistry",
            )

        left_core = [
            participant
            for participant in left_participants
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in right_participants
            if participant.chebi_id not in ACETATE_IDS | {CHEBI_H_PLUS}
        ]
        if not left_core or not right_core:
            return ClassificationResult(
                is_member=False,
                explanation="Requires a conserved non-acetate substrate/product branch",
            )
        if not any(
            _is_substantive_deacetylated_product(participant)
            for participant in right_core
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No substantive deacetylated product detected",
            )
        if not _has_deacetylation_context(left_core, right_core):
            return ClassificationResult(
                is_member=False,
                explanation="No acetylated substrate or deacetylated product context detected",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Deacetylase activity: hydrolytic acetate release from an acetylated substrate",
        )


def _has_excluded_context(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> bool:
    all_ids = {
        participant.chebi_id
        for participant in left_participants + right_participants
        if participant.chebi_id
    }
    if CHEBI_COA in all_ids:
        return True
    if CHEBI_NAD_PLUS in all_ids and CHEBI_NADH in all_ids:
        return True
    if CHEBI_NADP_PLUS in all_ids and CHEBI_NADPH in all_ids:
        return True
    if CHEBI_SAM in all_ids and CHEBI_SAH in all_ids:
        return True
    return any(
        participant.chebi_id in {CHEBI_CO2, CHEBI_NH3, CHEBI_NH4, CHEBI_PHOSPHATE}
        for participant in right_participants
    )


def _is_substantive_deacetylated_product(participant: Participant) -> bool:
    name = _participant_name(participant)
    return (
        carbon_count(participant) >= 2
        or name == "chitosan"
        or "deacetyl" in name
        or participant.polymer_type is not None
        or participant.polymer_index is not None
    )


def _has_deacetylation_context(
    left_core: list[Participant],
    right_core: list[Participant],
) -> bool:
    return (
        any(
            _has_acetyl_marker(_participant_context(participant))
            for participant in left_core
        )
        or any(
            _has_deacetyl_marker(_participant_context(participant))
            for participant in right_core
        )
        or _pattern_count(left_core, _ACETYL_ACYL_PATTERN)
        > _pattern_count(right_core, _ACETYL_ACYL_PATTERN)
    )


def _has_acetyl_marker(text: str) -> bool:
    text = text.lower()
    return (
        any(
            marker in text
            for marker in (
                "acetyl",
                "acetamido",
                "acetoxy",
            )
        )
        or re.search(r"\bacetate\b", text) is not None
    )


def _has_deacetyl_marker(text: str) -> bool:
    text = text.lower()
    return "deacetyl" in text or "chitosan" in text


def _participant_context(participant: Participant) -> str:
    return " ".join(
        text
        for text in (participant.name, participant.monomer, participant.linkage)
        if text
    )


def _participant_name(participant: Participant) -> str:
    return (participant.name or "").lower()


def _pattern_count(
    participants: list[Participant],
    pattern: Chem.Mol | None,
) -> int:
    return sum(
        _participant_pattern_count(participant, pattern) for participant in participants
    )


def _participant_pattern_count(
    participant: Participant,
    pattern: Chem.Mol | None,
) -> int:
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))
