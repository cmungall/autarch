"""oxidoreductase acting on single donors with incorporation of molecular
oxygen incorporation of two atoms of oxygen.

Catalysis of an oxidation-reduction (redox) reaction in which hydrogen or
electrons are transferred from one donor, and two oxygen atoms is incorporated
into a donor.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_FMN,
    CHEBI_FMNH2,
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
)
from autarch.ontology.arachidonate_5_lipoxygenase_activity import (
    Arachidonate5LipoxygenaseActivity,
)
from autarch.ontology.oxidoreductase import Oxidoreductase

CHEBI_FERREDOXIN_OXIDIZED = "CHEBI:33737"
CHEBI_FERREDOXIN_REDUCED = "CHEBI:33738"
CHEBI_FOURFE_FOURS_OXIDIZED = "CHEBI:33722"
CHEBI_FOURFE_FOURS_REDUCED = "CHEBI:33723"
CHEBI_2_OXOGLUTARATE = "CHEBI:16810"
CHEBI_SUCCINATE = "CHEBI:30031"
CHEBI_SULFITE = "CHEBI:17359"
CHEBI_CHLORIDE = "CHEBI:17996"
CHEBI_CHLORITE = "CHEBI:17441"


class OxidoreductaseActingOnSingleDonorsWithIncorporationOfMolecularOxygenIncorporationOfTwoAtomsOfOxygen(
    Oxidoreductase
):
    """oxidoreductase acting on single donors with incorporation of molecular
    oxygen incorporation of two atoms of oxygen.

    Catalysis of an oxidation-reduction (redox) reaction in which hydrogen or
    electrons are transferred from one donor, and two oxygen atoms is
    incorporated into a donor.
    """

    GO_ID = "GO:0016702"
    EC_NUMBER_PREFIX = "1.13.11.-"
    REDOX_CHEBIS = {
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
        CHEBI_FERREDOXIN_OXIDIZED,
        CHEBI_FERREDOXIN_REDUCED,
        CHEBI_FOURFE_FOURS_OXIDIZED,
        CHEBI_FOURFE_FOURS_REDUCED,
    }
    LEFT_SPECTATOR_CHEBIS = {CHEBI_O2, CHEBI_H_PLUS, CHEBI_H2O}
    RIGHT_SPECTATOR_CHEBIS = {CHEBI_H_PLUS, CHEBI_H2O, CHEBI_H2O2, CHEBI_CO2}
    INORGANIC_OXYANION_PRODUCTS = {CHEBI_SULFITE, CHEBI_CHLORITE}
    INORGANIC_CONTEXT_EXCLUDED_CHEBIS = REDOX_CHEBIS | {
        CHEBI_FMN,
        CHEBI_FMNH2,
        CHEBI_2_OXOGLUTARATE,
        CHEBI_SUCCINATE,
    }
    INORGANIC_CONTEXT_SPECTATORS = {CHEBI_O2, CHEBI_H2O, CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for dioxygenase chemistry that incorporates both oxygen atoms."""
        arachidonate_result = Arachidonate5LipoxygenaseActivity().check_membership(
            reaction
        )
        if arachidonate_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Single-donor two-atom oxygenase via "
                    "Arachidonate5LipoxygenaseActivity: "
                    f"{arachidonate_result.explanation}"
                ),
            )

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        forward_result = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            reaction.label,
        )
        if forward_result.is_member:
            return forward_result

        reverse_result = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            reaction.label,
        )
        if reverse_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse_result.explanation} (reverse reaction orientation)",
            )

        return forward_result

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
        label: str,
    ) -> ClassificationResult:
        """Evaluate one reaction orientation."""
        if not any(
            participant.chebi_id == CHEBI_O2 for participant in left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No dioxygen substrate in this reaction orientation",
            )

        if any(
            participant.chebi_id in self.REDOX_CHEBIS
            for participant in left_participants + right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="NAD(P) chemistry indicates paired-donor oxygenation, not single-donor dioxygenation",
            )

        if any(
            participant.chebi_id == CHEBI_H2O2 for participant in right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrogen peroxide product indicates oxidase chemistry, not incorporation of two oxygen atoms",
            )

        if self._has_inorganic_or_sulfur_dioxygenation_context(
            left_participants,
            right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Inorganic/sulfur dioxygenase: dioxygen forms sulfite or "
                    "chlorite without external reductant co-chemistry"
                ),
            )

        left_organic = [
            participant
            for participant in left_participants
            if self._is_carbon_containing(participant, self.LEFT_SPECTATOR_CHEBIS)
        ]
        if len(left_organic) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Single-donor dioxygenases should have exactly one substantive organic donor in one reaction orientation",
            )

        right_organic = [
            participant
            for participant in right_participants
            if self._is_carbon_containing(participant, self.RIGHT_SPECTATOR_CHEBIS)
        ]
        if not right_organic:
            return ClassificationResult(
                is_member=False,
                explanation="No substantive organic oxygenated products detected",
            )

        oxygen_delta = self._oxygen_count(right_organic) - self._oxygen_count(
            left_organic
        )
        if oxygen_delta != 2:
            co2_products = [
                participant
                for participant in right_participants
                if participant.chebi_id == CHEBI_CO2
            ]
            co2_adjusted_delta = self._oxygen_count(
                right_organic + co2_products
            ) - self._oxygen_count(left_organic)
            if (
                co2_products
                and co2_adjusted_delta == 2
                and not self._has_photon_product(label)
                and not self._has_free_ammonia_product(right_participants)
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        "Decarboxylating dioxygenase: O2-dependent oxidation "
                        "incorporates oxygen into organic product and CO2"
                    ),
                )

            return ClassificationResult(
                is_member=False,
                explanation="Organic products do not gain two oxygen atoms",
            )

        return ClassificationResult(
            is_member=True,
            explanation=(
                "Oxidoreductase acting on single donors with incorporation of molecular oxygen, "
                "incorporation of two atoms of oxygen"
            ),
        )

    @staticmethod
    def _is_carbon_containing(
        participant: Participant, excluded_chebis: set[str]
    ) -> bool:
        """Check if a participant is a substantive carbon-containing species."""
        if participant.chebi_id in excluded_chebis:
            return False
        mol = participant.get_mol()
        if mol is None:
            return False
        return any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())

    @classmethod
    def _has_inorganic_or_sulfur_dioxygenation_context(
        cls,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> bool:
        """Detect sulfur/chloride single-donor oxygenations to oxyanions."""
        chebis = {
            participant.chebi_id
            for participant in left_participants + right_participants
            if participant.chebi_id
        }
        if chebis & cls.INORGANIC_CONTEXT_EXCLUDED_CHEBIS:
            return False
        if not any(
            participant.chebi_id in cls.INORGANIC_OXYANION_PRODUCTS
            for participant in right_participants
        ):
            return False

        if any(
            participant.chebi_id == CHEBI_CHLORIDE for participant in left_participants
        ) and any(
            participant.chebi_id == CHEBI_CHLORITE for participant in right_participants
        ):
            return True

        if any(
            participant.chebi_id == CHEBI_SULFITE for participant in left_participants
        ):
            return False
        if not any(
            participant.chebi_id == CHEBI_SULFITE for participant in right_participants
        ):
            return False

        donors = [
            participant
            for participant in left_participants
            if participant.chebi_id not in cls.INORGANIC_CONTEXT_SPECTATORS
        ]
        return any(cls._atom_count(participant, 16) > 0 for participant in donors)

    @staticmethod
    def _atom_count(participant: Participant, atomic_number: int) -> int:
        """Count atoms of one element in a participant."""
        mol = participant.get_mol()
        if mol is None:
            return 0
        return sum(
            1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number
        ) * max(participant.count, 1)

    @staticmethod
    def _oxygen_count(participants: list[Participant]) -> int:
        """Count oxygen atoms across participants."""
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            oxygen_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 8)
            total += oxygen_count * max(participant.count, 1)
        return total

    @staticmethod
    def _has_free_ammonia_product(participants: list[Participant]) -> bool:
        """Return true when products include free ammonia or ammonium."""
        return any(
            participant.chebi_id in {CHEBI_NH3, CHEBI_NH4}
            for participant in participants
        )

    @staticmethod
    def _has_photon_product(label: str) -> bool:
        """Return true for light-producing reactions represented with hnu."""
        return "hnu" in label.lower()
