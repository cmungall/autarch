"""hydrolase acting on acid anhydrides.

Catalysis of the hydrolysis of any acid anhydride.
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.atp_diphosphatase import ATPDiphosphatase
from autarch.ontology.atp_hydrolysis import ATPHydrolysis
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.helicase import Helicase
from autarch.ontology.hydrolase_acting_on_acid_anhydrides_in_phosphorus_containing_anhydrides import (
    HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides,
)
from autarch.ontology.nucleotide_diphosphatase import NucleotideDiphosphatase
from autarch.ontology.pyrophosphatase import Pyrophosphatase
from autarch.ontology.reaction import ReactionClass
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS


class HydrolaseActingOnAcidAnhydrides(ReactionClass):
    """hydrolase acting on acid anhydrides.

    Catalysis of the hydrolysis of any acid anhydride.
    """

    GO_ID = "GO:0016817"
    EC_NUMBER_PREFIX = "3.6.-.-"
    PHOSPHOSULFATE_ANHYDRIDE_PATTERN = Chem.MolFromSmarts("[PX4][OX2][SX4]")
    CHILD_CLASSES = (
        HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides,
        NucleotideDiphosphatase,
        ATPDiphosphatase,
        Pyrophosphatase,
        ATPHydrolysis,
        Helicase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction):
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Hydrolase acting on acid anhydrides",
        )
        if child_result.is_member:
            return child_result

        if HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides._has_nucleotide_base_hydrolysis(
            reaction.label
        ):
            return ClassificationResult(
                is_member=False,
                explanation=(
                    "Nucleotide base hydrolysis or deamination accompanies the "
                    "acid-anhydride cleavage"
                ),
            )

        if self._has_direct_acid_anhydride_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Hydrolase acting on acid anhydrides: water-mediated cleavage "
                    "reduces phosphorus-containing acid anhydride bonds"
                ),
            )

        if _has_generic_ntp_to_nmp_diphosphate_hydrolysis_label(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Hydrolase acting on acid anhydrides: generic nucleoside "
                    "triphosphate hydrolysis to monophosphate and two phosphates"
                ),
            )

        if _has_generic_polyphosphate_chain_hydrolysis_label(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Hydrolase acting on acid anhydrides: generic polyphosphate "
                    "chain hydrolysis to phosphate"
                ),
            )

        return child_result

    @classmethod
    def _has_direct_acid_anhydride_hydrolysis(cls, reaction: Reaction) -> bool:
        """Return True for direct hydrolysis of a phosphorus acid anhydride."""
        if reaction.is_transport_reaction():
            return False

        return cls._check_direction(
            reaction.left_participants,
            reaction.right_participants,
        ) or cls._check_direction(
            reaction.right_participants,
            reaction.left_participants,
        )

    @classmethod
    def _check_direction(
        cls,
        left: list[Participant],
        right: list[Participant],
    ) -> bool:
        """Evaluate one possible hydrolytic direction."""
        if not any(participant.chebi_id == CHEBI_H2O for participant in left):
            return False

        left_reactive = cls._dedupe_organic_participants(
            [
                participant
                for participant in left
                if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
                and participant.get_mol() is not None
            ]
        )
        right_reactive = cls._dedupe_organic_participants(
            [
                participant
                for participant in right
                if participant.chebi_id != CHEBI_H_PLUS
                and participant.get_mol() is not None
            ]
        )
        if not left_reactive or not right_reactive:
            return False

        left_anhydrides = cls._acid_anhydride_count(left_reactive)
        right_anhydrides = cls._acid_anhydride_count(right_reactive)
        if left_anhydrides == 0 or right_anhydrides >= left_anhydrides:
            return False

        if len(left_reactive) > 1 and not all(
            cls._acid_anhydride_count([participant]) > 0
            for participant in left_reactive
        ):
            return False

        left_phosphorus = sum(
            HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides._phosphorus_count(
                participant
            )
            for participant in left_reactive
        )
        right_phosphorus = sum(
            HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides._phosphorus_count(
                participant
            )
            for participant in right_reactive
        )
        return left_phosphorus > 0 and left_phosphorus == right_phosphorus

    @classmethod
    def _acid_anhydride_count(cls, participants: list[Participant]) -> int:
        """Count phosphorus-containing acid anhydrides in participants."""
        total = HydrolaseActingOnAcidAnhydridesInPhosphorusContainingAnhydrides._anhydride_count(
            participants
        )
        if cls.PHOSPHOSULFATE_ANHYDRIDE_PATTERN is None:
            return total

        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            total += len(mol.GetSubstructMatches(cls.PHOSPHOSULFATE_ANHYDRIDE_PATTERN))
        return total

    @staticmethod
    def _dedupe_organic_participants(
        participants: list[Participant],
    ) -> list[Participant]:
        """Collapse duplicated organic CHEBI participants introduced by cache fallback."""
        seen: set[tuple[str, str]] = set()
        deduped: list[Participant] = []
        for participant in participants:
            key = _organic_participant_key(participant)
            if key is not None:
                if key in seen:
                    continue
                seen.add(key)
            deduped.append(participant)
        return deduped


def _organic_participant_key(participant: Participant) -> tuple[str, str] | None:
    """Return a de-duplication key for structured organic CHEBI participants."""
    if participant.chebi_id is None:
        return None

    mol = participant.get_mol()
    if mol is None:
        return None
    if not any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()):
        return None
    return participant.chebi_id, Chem.MolToSmiles(mol, isomericSmiles=True)


def _has_generic_ntp_to_nmp_diphosphate_hydrolysis_label(
    reaction: Reaction,
) -> bool:
    """Recognize generic NTP hydrolysis when cache participant IDs are ambiguous."""
    label = (reaction.label or "").casefold()
    if "=" not in label:
        return False

    left_label, right_label = label.split("=", maxsplit=1)
    return (
        _has_generic_triphosphate_label(left_label)
        and "2 h2o" in left_label
        and _has_generic_monophosphate_label(right_label)
        and "2 phosphate" in right_label
    )


def _has_generic_polyphosphate_chain_hydrolysis_label(reaction: Reaction) -> bool:
    """Recognize generic polyphosphate hydrolysis when no structure is available."""
    label = (reaction.label or "").casefold()
    if "=" not in label:
        return False

    left_label, right_label = label.split("=", maxsplit=1)
    return (
        "[phosphate](n+1)" in left_label
        and "n h2o" in left_label
        and "(n+1) phosphate" in right_label
        and "n h(+)" in right_label
    )


def _has_generic_triphosphate_label(text: str) -> bool:
    return (
        "ribonucleoside 5'-triphosphate" in text
        or "deoxyribonucleoside 5'-triphosphate" in text
    )


def _has_generic_monophosphate_label(text: str) -> bool:
    return (
        "ribonucleoside 5'-phosphate" in text
        or "deoxyribonucleoside 5'-phosphate" in text
    )
