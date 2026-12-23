"""Sulfur oxidoreductase reaction classification.

EC 1.8: Oxidoreductases acting on a sulfur group of donors.

The parent class is intentionally a union of the supported, more specific
sulfur-redox branches. That keeps broad disulfide and sulfite label contexts
from leaking in as false positives while still letting the curated child rules
cover their structural chemistry.
"""

from __future__ import annotations

from collections import Counter

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.ontology.reaction import ReactionClass

CHEBI_COENZYME_B = "CHEBI:58596"
CHEBI_COENZYME_M = "CHEBI:58319"
CHEBI_COM_COB_HETERODISULFIDE = "CHEBI:58411"
CHEBI_DIHYDROMETHANOPHENAZINE = "CHEBI:50375"
CHEBI_FE_II = "CHEBI:29033"
CHEBI_FE_III = "CHEBI:29034"
CHEBI_FERREDOXIN_OXIDIZED = "CHEBI:33737"
CHEBI_FERREDOXIN_REDUCED = "CHEBI:33738"
CHEBI_HYDROSULFIDE = "CHEBI:29919"
CHEBI_METHANOPHENAZINE = "CHEBI:29118"
CHEBI_SULFATE = "CHEBI:16189"
CHEBI_SULFITE = "CHEBI:17359"
CHEBI_SULFUR = "CHEBI:16136"
CHEBI_TETRATHIONATE = "CHEBI:15226"
CHEBI_THIOSULFATE = "CHEBI:33542"


class OxidoreductaseActingOnASulfurGroupOfDonors(Oxidoreductase):
    """oxidoreductase acting on a sulfur group of donors.

    EC 1.8.x.x includes nicotinamide-linked sulfur redox, oxygen-accepting
    sulfur redox, disulfide-acceptor sulfur redox, and supported disulfide
    oxidoreductase contexts.
    """

    GO_ID = "GO:0016667"  # oxidoreductase activity, acting on a sulfur group
    EC_NUMBER_PREFIX = "1.8.-.-"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for sulfur-group oxidoreductase chemistry via curated children."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not sulfur-group oxidoreductase chemistry",
            )

        for child in self._child_classifiers():
            child_result = child.check_membership(reaction)
            if child_result.is_member:
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        f"Sulfur-group oxidoreductase parent via "
                        f"{child.__class__.__name__}: {child_result.explanation}"
                    ),
                )

        residual_context = self._supported_residual_context(reaction)
        if residual_context is not None:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Sulfur-group oxidoreductase parent: "
                    f"{residual_context}"
                ),
            )

        return ClassificationResult(
            is_member=False,
            explanation="No supported sulfur-group oxidoreductase child context matched",
        )

    @classmethod
    def _supported_residual_context(cls, reaction: Reaction) -> str | None:
        """Return a supported parent-level inorganic sulfur redox context."""
        left_counts = cls._chebi_counts(reaction.left_participants)
        right_counts = cls._chebi_counts(reaction.right_participants)

        if (
            left_counts[CHEBI_THIOSULFATE] >= 2
            and right_counts[CHEBI_TETRATHIONATE] >= 1
            and (
                cls._has_cytochrome_reduction(reaction)
                or cls._has_quinone_reduction(reaction)
            )
        ):
            return "thiosulfate oxidation to tetrathionate with cytochrome or quinone reduction"

        if (
            left_counts[CHEBI_SULFITE] >= 1
            and right_counts[CHEBI_SULFATE] >= 1
            and cls._has_cytochrome_reduction(reaction)
        ):
            return "sulfite oxidation to sulfate with cytochrome reduction"

        if (
            cls._has_sulfide(reaction.left_participants)
            and right_counts[CHEBI_SULFITE] >= 1
            and cls._has_ferredoxin_reduction(reaction)
        ):
            return "hydrogen sulfide oxidation to sulfite with ferredoxin reduction"

        if (
            cls._has_sulfide(reaction.left_participants)
            and right_counts[CHEBI_SULFUR] >= 1
            and cls._has_cytochrome_reduction(reaction)
        ):
            return "hydrogen sulfide oxidation to sulfur with cytochrome reduction"

        if (
            cls._has_sulfide(reaction.left_participants)
            and cls._side_contains(reaction.right_participants, "polysulfur")
            and cls._has_quinone_reduction(reaction)
        ):
            return "hydrogen sulfide oxidation to polysulfur with quinone reduction"

        if (
            left_counts[CHEBI_METHANOPHENAZINE] >= 1
            and left_counts[CHEBI_COENZYME_B] >= 1
            and left_counts[CHEBI_COENZYME_M] >= 1
            and right_counts[CHEBI_DIHYDROMETHANOPHENAZINE] >= 1
            and right_counts[CHEBI_COM_COB_HETERODISULFIDE] >= 1
        ):
            return "coenzyme M/coenzyme B heterodisulfide formation with methanophenazine reduction"

        return None

    @classmethod
    def _has_cytochrome_reduction(cls, reaction: Reaction) -> bool:
        if "cytochrome" not in (reaction.label or "").lower():
            return False
        left_counts = cls._chebi_counts(reaction.left_participants)
        right_counts = cls._chebi_counts(reaction.right_participants)
        return left_counts[CHEBI_FE_III] >= 1 and right_counts[CHEBI_FE_II] >= 1

    @classmethod
    def _has_ferredoxin_reduction(cls, reaction: Reaction) -> bool:
        left_counts = cls._chebi_counts(reaction.left_participants)
        right_counts = cls._chebi_counts(reaction.right_participants)
        return (
            left_counts[CHEBI_FERREDOXIN_OXIDIZED] >= 1
            and right_counts[CHEBI_FERREDOXIN_REDUCED] >= 1
        )

    @classmethod
    def _has_quinone_reduction(cls, reaction: Reaction) -> bool:
        return cls._side_contains(
            reaction.left_participants,
            "quinone",
        ) and cls._side_contains(reaction.right_participants, "quinol")

    @staticmethod
    def _has_sulfide(participants: list[Participant]) -> bool:
        return any(
            participant.chebi_id == CHEBI_HYDROSULFIDE
            or "hydrogen sulfide" in (participant.name or "").lower()
            or "hydrosulfide" in (participant.name or "").lower()
            for participant in participants
        )

    @staticmethod
    def _side_contains(participants: list[Participant], marker: str) -> bool:
        return any(marker in (participant.name or "").lower() for participant in participants)

    @staticmethod
    def _chebi_counts(participants: list[Participant]) -> Counter[str]:
        counts: Counter[str] = Counter()
        for participant in participants:
            if participant.chebi_id is not None:
                counts[participant.chebi_id] += max(participant.count, 1)
        return counts

    @staticmethod
    def _child_classifiers() -> tuple[ReactionClass, ...]:
        """Return child classifiers lazily to avoid import cycles with subclasses."""
        from autarch.ontology.disulfide_oxidoreductase_activity import (
            DisulfideOxidoreductaseActivity,
        )
        from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors_disulfide_as_acceptor import (
            OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor,
        )
        from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors_nad_p_as_acceptor import (
            OxidoreductaseActingOnASulfurGroupOfDonorsNADPAsAcceptor,
        )
        from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors_oxygen_as_acceptor import (
            OxidoreductaseActingOnASulfurGroupOfDonorsOxygenAsAcceptor,
        )
        from autarch.ontology.protein_specific_residual_activities import (
            SulfiredoxinActivity,
        )

        return (
            OxidoreductaseActingOnASulfurGroupOfDonorsDisulfideAsAcceptor(),
            OxidoreductaseActingOnASulfurGroupOfDonorsOxygenAsAcceptor(),
            OxidoreductaseActingOnASulfurGroupOfDonorsNADPAsAcceptor(),
            DisulfideOxidoreductaseActivity(),
            SulfiredoxinActivity(),
        )
