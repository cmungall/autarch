"""S-methyltransferase activity."""

from __future__ import annotations

import re

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_SAH, CHEBI_SAM
from autarch.ontology.five_methyltetrahydropteroyltriglutamate_homocysteine_s_methyltransferase import (
    FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.methionine_s_methyltransferase import MethionineSMethyltransferase

CHEBI_HOMOCYSTEINE = "CHEBI:58199"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_5_METHYL_THF = "CHEBI:18608"
_S_METHYL_SMARTS = Chem.MolFromSmarts("[#16][CH3]")
_S_METHYL_PATTERN = re.compile(r"\bs(?:\([^)]*\)|[,'\-\s])*methyl")
_S_METHYL_NAME_MARKERS = (
    "methyl thioether",
    "methylsulfanyl",
    "trimethylsulfonium",
)


class SMethyltransferase(ExplicitGoAggregate):
    """S-methyltransferase activity."""

    GO_ID = "GO:0008172"
    CONCEPT_PHRASE = "S-methyltransferase activity"
    CHILD_CLASSES = (
        MethionineSMethyltransferase,
        FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return (
            super().supports_evaluation(reaction)
            or _has_sam_sah_pair(reaction)
            or _has_homocysteine_to_methionine(
                reaction.left_participants, reaction.right_participants
            )
            or _has_homocysteine_to_methionine(
                reaction.right_participants, reaction.left_participants
            )
            or _has_methylated_nucleic_acid_repair_context(
                reaction.left_participants, reaction.right_participants
            )
            or _has_methylated_nucleic_acid_repair_context(
                reaction.right_participants, reaction.left_participants
            )
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_sulfur_carrier_thiomethylation(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="S-methyltransferase activity: sulfur-carrier thiolation is outside this methyltransferase boundary",
            )

        if _has_sam(reaction.left_participants) and _has_sah(
            reaction.right_participants
        ):
            if _has_new_s_methyl_product(
                reaction.right_participants, reaction.left_participants
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation="S-methyltransferase activity: SAM-dependent formation of a new sulfur-methyl product",
                )

        if _has_sam(reaction.right_participants) and _has_sah(
            reaction.left_participants
        ):
            if _has_new_s_methyl_product(
                reaction.left_participants, reaction.right_participants
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation="S-methyltransferase activity: SAM-dependent formation of a new sulfur-methyl product (reverse reaction orientation)",
                )

        if _has_homocysteine_to_methionine(
            reaction.left_participants, reaction.right_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="S-methyltransferase activity: methyl transfer to homocysteine forming methionine",
            )

        if _has_homocysteine_to_methionine(
            reaction.right_participants, reaction.left_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="S-methyltransferase activity: methyl transfer to homocysteine forming methionine (reverse reaction orientation)",
            )

        if _has_methylated_nucleic_acid_repair_context(
            reaction.left_participants, reaction.right_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="S-methyltransferase activity: methylated nucleic-acid repair transfers methyl to protein cysteine",
            )

        if _has_methylated_nucleic_acid_repair_context(
            reaction.right_participants, reaction.left_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="S-methyltransferase activity: methylated nucleic-acid repair transfers methyl to protein cysteine (reverse reaction orientation)",
            )

        return child_result


def _has_sam_sah_pair(reaction: Reaction) -> bool:
    return (
        _has_sam(reaction.left_participants) and _has_sah(reaction.right_participants)
    ) or (
        _has_sam(reaction.right_participants) and _has_sah(reaction.left_participants)
    )


def _has_sulfur_carrier_thiomethylation(reaction: Reaction) -> bool:
    text = " ".join(
        [getattr(reaction, "label", "") or ""]
        + [participant.name or "" for participant in reaction.all_participants()]
    ).casefold()
    return "sulfur carrier" in text and (
        "methylsulfanyl" in text or "methylthio" in text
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


def _has_new_s_methyl_product(
    product_participants: list[Participant],
    substrate_participants: list[Participant],
) -> bool:
    product_count = _s_methyl_structural_count(product_participants)
    substrate_count = _s_methyl_structural_count(substrate_participants)
    if product_count > substrate_count:
        return True

    substrate_markers = set(_s_methyl_name_markers(substrate_participants))
    return any(
        marker not in substrate_markers
        for marker in _s_methyl_name_markers(product_participants)
    )


def _s_methyl_structural_count(participants: list[Participant]) -> int:
    count = 0
    for participant in participants:
        if _ignore_for_s_methyl_count(participant):
            continue
        mol = participant.get_mol()
        if mol is None or _S_METHYL_SMARTS is None:
            continue
        count += len(mol.GetSubstructMatches(_S_METHYL_SMARTS))
    return count


def _s_methyl_name_markers(participants: list[Participant]) -> list[str]:
    markers: list[str] = []
    for participant in participants:
        name = (participant.name or "").lower()
        markers.extend(_S_METHYL_PATTERN.findall(name))
        markers.extend(marker for marker in _S_METHYL_NAME_MARKERS if marker in name)
    return markers


def _has_homocysteine_to_methionine(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    return (
        _has_participant(substrate_participants, CHEBI_HOMOCYSTEINE, "homocysteine")
        and _has_participant(product_participants, CHEBI_METHIONINE, "methionine")
        and (
            _has_sam(substrate_participants)
            or _has_methyl_donor_context(substrate_participants)
        )
    )


def _has_methyl_donor_context(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id == CHEBI_5_METHYL_THF
        or (
            "s-adenosyl-l-" not in (participant.name or "").lower()
            and "methyl" in (participant.name or "").lower()
        )
        or (
            "s-adenosyl-l-" not in (participant.name or "").lower()
            and "betaine" in (participant.name or "").lower()
        )
        or _s_methyl_structural_count([participant]) > 0
        for participant in participants
        if participant.chebi_id not in {CHEBI_SAM, CHEBI_SAH}
    )


def _has_participant(
    participants: list[Participant], chebi_id: str, name_fragment: str
) -> bool:
    return any(
        participant.chebi_id == chebi_id
        or (
            participant.chebi_id not in {CHEBI_SAM, CHEBI_SAH}
            and "s-adenosyl-l-" not in (participant.name or "").lower()
            and name_fragment in (participant.name or "").lower()
        )
        for participant in participants
    )


def _has_methylated_nucleic_acid_repair_context(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    substrate_text = _participant_text(substrate_participants)
    product_text = _participant_text(product_participants)
    return (
        "methyl" in substrate_text
        and ("dna" in substrate_text or "rna" in substrate_text)
        and "s-methyl" in product_text
        and ("cysteinyl" in product_text or "protein" in product_text)
    )


def _participant_text(participants: list[Participant]) -> str:
    return " ".join(participant.name or "" for participant in participants).lower()


def _ignore_for_s_methyl_count(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return (
        participant.chebi_id in {CHEBI_SAM, CHEBI_SAH, CHEBI_METHIONINE}
        or name in {"l-methionine", "l-methionine zwitterion"}
    )
