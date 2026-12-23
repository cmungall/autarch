"""Phosphoric triester hydrolase activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE


class PhosphoricTriesterHydrolase(Hydrolase):
    """phosphoric triester hydrolase activity."""

    GO_ID = "GO:0016795"
    EC_NUMBER_PREFIX = "3.1.8.-"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for water-dependent cleavage of one phosphotriester P-O-C bond."""
        if not any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Phosphoric triester hydrolases require water",
            )

        left_profiles = self._link_profiles(reaction.left_participants)
        right_profiles = self._link_profiles(reaction.right_participants)
        if not left_profiles:
            return ClassificationResult(
                is_member=False,
                explanation="No phosphoric triester substrate detected",
            )

        left_total = sum(total for total, _ in left_profiles)
        right_total = sum(total for total, _ in right_profiles)
        left_has_triester = any(max_links == 3 for _, max_links in left_profiles)
        if not left_has_triester:
            return ClassificationResult(
                is_member=False,
                explanation="Substrate phosphorus is not a phosphoric triester",
            )

        if right_total != left_total - 1:
            return ClassificationResult(
                is_member=False,
                explanation="Hydrolysis does not remove exactly one phosphotriester P-O-C bond",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Phosphoric triester hydrolase: water cleaves one phosphotriester P-O-C bond",
        )

    def _link_profiles(self, participants: list[Participant]) -> list[tuple[int, int]]:
        """Return nonzero phosphate O-C/R link profiles, de-duplicating products."""
        profiles: list[tuple[int, int]] = []
        seen: set[str] = set()
        for participant in participants:
            if participant.chebi_id in {CHEBI_H2O, CHEBI_H_PLUS}:
                continue
            profile = self._phosphate_oxygen_carbon_link_profile(participant)
            if profile == (0, 0):
                continue
            key = participant.chebi_id or participant.smiles or participant.inchi
            if key is not None:
                if key in seen:
                    continue
                seen.add(key)
            profiles.append(profile)
        return profiles

    @classmethod
    def _phosphate_oxygen_carbon_link_profile(
        cls,
        participant: Participant,
    ) -> tuple[int, int]:
        """Return total P-O-C/R links and the maximum on one phosphorus."""
        mol = participant.get_mol()
        if mol is None:
            return 0, 0

        total = 0
        max_links_on_single_phosphorus = 0
        for phosphorus in mol.GetAtoms():
            if phosphorus.GetAtomicNum() != 15:
                continue
            phosphorus_link_count = 0
            for oxygen in phosphorus.GetNeighbors():
                if oxygen.GetAtomicNum() != 8:
                    continue
                if any(
                    neighbor.GetAtomicNum() == 0
                    or (
                        neighbor.GetAtomicNum() == 6
                        and not cls._is_carbonyl_carbon(neighbor)
                    )
                    for neighbor in oxygen.GetNeighbors()
                    if neighbor.GetIdx() != phosphorus.GetIdx()
                ):
                    phosphorus_link_count += 1
            total += phosphorus_link_count
            max_links_on_single_phosphorus = max(
                max_links_on_single_phosphorus,
                phosphorus_link_count,
            )
        return total, max_links_on_single_phosphorus

    @staticmethod
    def _is_carbonyl_carbon(atom) -> bool:
        if atom.GetAtomicNum() != 6:
            return False
        return any(
            bond.GetBondTypeAsDouble() == 2.0
            and bond.GetOtherAtom(atom).GetAtomicNum() == 8
            for bond in atom.GetBonds()
        )
