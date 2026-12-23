"""sugar transmembrane transporter activity."""

from typing import ClassVar

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import Moiety
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.transport_utils import (
    atom_count,
    is_carbohydrate_or_derivative,
    reactive_transported_pairs,
)

CARBONYL_PATTERN = Chem.MolFromSmarts("[CX3]=[OX1]")
CARBOXYL_PATTERN = Chem.MolFromSmarts("[C;X3](=[O;X1])[O;H1,X1-]")


class SugarTransmembraneTransporterActivity(ReactionClass):
    """sugar transmembrane transporter activity."""

    GO_ID = "GO:0051119"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    SUPPORTED_GROUP_TRANSLOCATION_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (
            ("keto-l-sorbose", "phospho-l-histidyl"),
            ("l-sorbose 1-phosphate", "l-histidyl"),
            "sorbose phosphotransferase transport",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        transported = reactive_transported_pairs(reaction)
        if transported:
            if not all(
                _is_small_sugar_transport_substrate(left_participant)
                for left_participant, _ in transported
            ):
                return ClassificationResult(
                    is_member=False,
                    explanation="Transported substrate is not a supported sugar",
                )

            return ClassificationResult(
                is_member=True,
                explanation="Sugar transmembrane transporter activity",
            )

        group_translocation = self._group_translocation_context(reaction)
        if group_translocation is not None:
            return ClassificationResult(
                is_member=True,
                explanation=f"Sugar group translocation: {group_translocation}",
            )

        if not reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="No transported substrate between locations",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No transported substrate beyond coupling spectators",
        )

    def _group_translocation_context(self, reaction: Reaction) -> str | None:
        """Return a supported sugar phosphotransferase context from labels."""
        substrate_str, product_str = _reaction_text_sides(reaction)
        for substrates, products, explanation in self.SUPPORTED_GROUP_TRANSLOCATION_CONTEXTS:
            if all(substrate in substrate_str for substrate in substrates) and all(
                product in product_str for product in products
            ):
                return explanation
        return None


def _is_small_sugar_transport_substrate(participant: Participant) -> bool:
    """Return True for monosaccharide-like transported sugar substrates."""
    if participant.polymer_type is not None:
        return False

    carbon_count = atom_count(participant, 6)
    if carbon_count < 3 or carbon_count > 7:
        return False

    if any(atom_count(participant, atomic_number) for atomic_number in (7, 15, 16)):
        return False

    if is_carbohydrate_or_derivative(participant):
        return True

    oxygen_count = atom_count(participant, 8)
    if oxygen_count < 4 or not participant.has_moiety(Moiety.HYDROXYL):
        return False

    mol = participant.get_mol()
    if _count_pattern(mol, CARBOXYL_PATTERN) > 1:
        return False

    return (
        mol is not None
        and CARBONYL_PATTERN is not None
        and mol.HasSubstructMatch(CARBONYL_PATTERN)
    )


def _count_pattern(mol: Chem.Mol | None, pattern: Chem.Mol | None) -> int:
    """Count SMARTS matches in a molecule."""
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern))


def _reaction_text_sides(reaction: Reaction) -> tuple[str, str]:
    """Return lower-cased substrate and product text from label or participant names."""
    label = reaction.label.casefold()
    if "=" in label:
        substrate_text, product_text = label.split("=", 1)
        return substrate_text.strip(), product_text.strip()

    return (
        " ".join(participant.name or "" for participant in reaction.left_participants).casefold(),
        " ".join(participant.name or "" for participant in reaction.right_participants).casefold(),
    )
