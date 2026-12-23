"""disulfide oxidoreductase activity.

Catalysis of the reaction: substrate with reduced sulfide groups = substrate
with oxidized disulfide bonds.
"""

from __future__ import annotations

from collections import Counter
from typing import ClassVar

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_COA_DISULFIDE = "CHEBI:62209"
CHEBI_CYSTEINYL_PROTEIN = "CHEBI:29950"
CHEBI_DEHYDROASCORBATE = "CHEBI:58539"
CHEBI_GENERIC_DISULFIDE = "CHEBI:17412"
CHEBI_GENERIC_THIOL = "CHEBI:16520"
CHEBI_GLUTATHIONE = "CHEBI:131728"
CHEBI_GLUTATHIONE_DISULFIDE = "CHEBI:58297"
CHEBI_GLUTATHIOSELENOL = "CHEBI:71265"
CHEBI_L_ASCORBATE = "CHEBI:38290"
CHEBI_PROTEIN_DISULFIDE = "CHEBI:50058"
CHEBI_SELENODIGLUTATHIONE = "CHEBI:71259"
CHEBI_TRYPANOTHIONE = "CHEBI:58290"
CHEBI_TRYPANOTHIONE_DISULFIDE = "CHEBI:58661"


class DisulfideOxidoreductaseActivity(ReactionClass):
    """disulfide oxidoreductase activity.

    Catalysis of the reaction: substrate with reduced sulfide groups =
    substrate with oxidized disulfide bonds.
    """

    GO_ID = "GO:0015036"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    THIOL_PATTERN = Chem.MolFromSmarts("[S;X2H1,X1-;!$(S(=O));!$(SS)]")
    DISULFIDE_PATTERN = Chem.MolFromSmarts("[S;X2][S;X2]")

    NICOTINAMIDE_THIOL_DISULFIDE_PAIRS: ClassVar[
        tuple[tuple[dict[str, int], dict[str, int]], ...]
    ] = (
        ({CHEBI_GLUTATHIONE: 2}, {CHEBI_GLUTATHIONE_DISULFIDE: 1}),
        ({CHEBI_COA: 2}, {CHEBI_COA_DISULFIDE: 1}),
        ({CHEBI_TRYPANOTHIONE: 1}, {CHEBI_TRYPANOTHIONE_DISULFIDE: 1}),
        ({CHEBI_CYSTEINYL_PROTEIN: 2}, {CHEBI_PROTEIN_DISULFIDE: 1}),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for supported thiol/disulfide oxidoreductase contexts."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not disulfide oxidoreductase chemistry",
            )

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

        return ClassificationResult(
            is_member=False,
            explanation="No supported disulfide oxidoreductase context detected",
        )

    def _check_direction(
        self,
        left: list[Participant],
        right: list[Participant],
    ) -> ClassificationResult:
        if self._has_nicotinamide_thiol_disulfide_direction(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Disulfide oxidoreductase: supported NAD(P)-linked "
                    "thiol/disulfide pair"
                ),
            )

        if self._has_protein_glutathione_disulfide_direction(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Disulfide oxidoreductase: glutathione reduces a protein "
                    "disulfide as glutathione disulfide forms"
                ),
            )

        if self._has_dehydroascorbate_glutathione_direction(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Disulfide oxidoreductase: glutathione disulfide formation "
                    "coupled to dehydroascorbate reduction"
                ),
            )

        if self._has_oxygen_thiol_oxidase_direction(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Disulfide oxidoreductase: oxygen-dependent thiol oxidation "
                    "to a disulfide"
                ),
            )

        if self._has_selenodiglutathione_reductase_direction(left, right):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Disulfide oxidoreductase: NADPH-linked reduction of "
                    "selenodiglutathione"
                ),
            )

        return ClassificationResult(
            is_member=False,
            explanation="No supported disulfide oxidoreductase context detected",
        )

    @classmethod
    def _has_nicotinamide_thiol_disulfide_direction(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        if not cls._has_oxidized_to_reduced_nicotinamide(left, right):
            return False

        left_counts = cls._chebi_counts(left)
        right_counts = cls._chebi_counts(right)
        return any(
            cls._has_counts(left_counts, reduced)
            and cls._has_counts(right_counts, oxidized)
            for reduced, oxidized in cls.NICOTINAMIDE_THIOL_DISULFIDE_PAIRS
        )

    @classmethod
    def _has_oxidized_to_reduced_nicotinamide(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        left_counts = cls._chebi_counts(left)
        right_counts = cls._chebi_counts(right)
        has_pair = (
            left_counts[CHEBI_NAD_PLUS] >= 1 and right_counts[CHEBI_NADH] >= 1
        ) or (left_counts[CHEBI_NADP_PLUS] >= 1 and right_counts[CHEBI_NADPH] >= 1)
        return (
            has_pair
            and left_counts[CHEBI_NADH] == 0
            and left_counts[CHEBI_NADPH] == 0
            and right_counts[CHEBI_NAD_PLUS] == 0
            and right_counts[CHEBI_NADP_PLUS] == 0
        )

    @classmethod
    def _has_protein_glutathione_disulfide_direction(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        left_counts = cls._chebi_counts(left)
        right_counts = cls._chebi_counts(right)
        return (
            left_counts[CHEBI_PROTEIN_DISULFIDE] >= 1
            and left_counts[CHEBI_GLUTATHIONE] >= 2
            and right_counts[CHEBI_CYSTEINYL_PROTEIN] >= 2
            and right_counts[CHEBI_GLUTATHIONE_DISULFIDE] >= 1
        )

    @classmethod
    def _has_dehydroascorbate_glutathione_direction(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        left_counts = cls._chebi_counts(left)
        right_counts = cls._chebi_counts(right)
        return (
            left_counts[CHEBI_DEHYDROASCORBATE] >= 1
            and left_counts[CHEBI_GLUTATHIONE] >= 2
            and right_counts[CHEBI_L_ASCORBATE] >= 1
            and right_counts[CHEBI_GLUTATHIONE_DISULFIDE] >= 1
        )

    @classmethod
    def _has_oxygen_thiol_oxidase_direction(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        left_counts = cls._chebi_counts(left)
        right_counts = cls._chebi_counts(right)
        if left_counts[CHEBI_O2] < 1 or right_counts[CHEBI_H2O2] < 1:
            return False

        left_reactive = cls._non_spectator_participants(left, {CHEBI_O2})
        right_reactive = cls._non_spectator_participants(right, {CHEBI_H2O2})
        if (
            left_counts[CHEBI_GENERIC_THIOL] >= 1
            and right_counts[CHEBI_GENERIC_DISULFIDE] >= 1
        ):
            return True
        return (
            cls._pattern_count(left_reactive, cls.THIOL_PATTERN) >= 2
            and cls._pattern_count(right_reactive, cls.DISULFIDE_PATTERN) >= 1
            and right_counts[CHEBI_GLUTATHIONE_DISULFIDE] == 0
        )

    @classmethod
    def _has_selenodiglutathione_reductase_direction(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        left_counts = cls._chebi_counts(left)
        right_counts = cls._chebi_counts(right)
        return (
            left_counts[CHEBI_SELENODIGLUTATHIONE] >= 1
            and left_counts[CHEBI_NADPH] >= 1
            and right_counts[CHEBI_GLUTATHIOSELENOL] >= 1
            and right_counts[CHEBI_GLUTATHIONE] >= 1
            and right_counts[CHEBI_NADP_PLUS] >= 1
        )

    @staticmethod
    def _chebi_counts(participants: list[Participant]) -> Counter[str]:
        counts: Counter[str] = Counter()
        for participant in participants:
            if participant.chebi_id is None:
                continue
            counts[participant.chebi_id] += max(participant.count, 1)
        return counts

    @staticmethod
    def _has_counts(counts: Counter[str], required: dict[str, int]) -> bool:
        return all(
            counts[chebi_id] >= minimum for chebi_id, minimum in required.items()
        )

    @staticmethod
    def _non_spectator_participants(
        participants: list[Participant],
        extra_spectators: set[str],
    ) -> list[Participant]:
        spectators = {CHEBI_H2O, CHEBI_H_PLUS} | extra_spectators
        return [
            participant
            for participant in participants
            if participant.chebi_id not in spectators
        ]

    @staticmethod
    def _pattern_count(
        participants: list[Participant], pattern: Chem.Mol | None
    ) -> int:
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None or pattern is None:
                continue
            total += len(mol.GetSubstructMatches(pattern)) * max(participant.count, 1)
        return total
