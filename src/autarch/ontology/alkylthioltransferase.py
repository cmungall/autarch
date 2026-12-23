"""alkylthioltransferase activity."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_SAH, CHEBI_SAM
from autarch.ontology.transferase import Transferase

CHEBI_ARSENATE = "CHEBI:48597"
CHEBI_METHANE = "CHEBI:16183"


class Alkylthioltransferase(Transferase):
    """alkylthioltransferase activity.

    Catalysis of the transfer of an alkylthio group from one compound to
    another.
    """

    GO_ID = "GO:0050497"
    EC_NUMBER_PREFIX = "2.8.4.-"
    DISULFIDE_PATTERN = Chem.MolFromSmarts("[#16]-[#16]")
    METHYL_THIOETHER_PATTERN = Chem.MolFromSmarts("[CH3][#16][#6]")
    ORGANIC_THIOL_PATTERN = Chem.MolFromSmarts("[#6][#16H,#16-]")
    THIOARSENATE_PATTERN = Chem.MolFromSmarts("[#16]-[#33]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for alkylthio-group transfer motifs."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not alkylthiol transfer",
            )

        if self._is_methylthio_sulfur_carrier_reaction(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Alkylthioltransferase: sulfur-carrier/SAM methylthio transfer to a macromolecular acceptor",
            )

        if self._is_thioarsenate_conjugation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Alkylthioltransferase: organic thiol conjugated to arsenate",
            )

        if self._is_heterodisulfide_methane_formation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Alkylthioltransferase: methyl thioether and thiol form methane plus a heterodisulfide",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No alkylthio-group transfer context detected",
        )

    @classmethod
    def _is_methylthio_sulfur_carrier_reaction(cls, reaction: Reaction) -> bool:
        text = cls._reaction_text(reaction)
        chebis = cls._chebi_ids(reaction)
        return (
            ("methylsulfanyl" in text or "methylthio" in text)
            and "sulfur carrier" in text
            and (CHEBI_SAM in chebis or "s-adenosyl-l-methionine" in text)
            and (CHEBI_SAH in chebis or "s-adenosyl-l-homocysteine" in text)
        )

    @classmethod
    def _is_thioarsenate_conjugation(cls, reaction: Reaction) -> bool:
        chebis = cls._chebi_ids(reaction)
        if CHEBI_ARSENATE not in chebis or CHEBI_H2O not in chebis:
            return False
        return any(
            cls._has_pattern(participant, cls.ORGANIC_THIOL_PATTERN)
            for participant in reaction.left_participants + reaction.right_participants
        ) and any(
            cls._has_pattern(participant, cls.THIOARSENATE_PATTERN)
            for participant in reaction.left_participants + reaction.right_participants
        )

    @classmethod
    def _is_heterodisulfide_methane_formation(cls, reaction: Reaction) -> bool:
        chebis = cls._chebi_ids(reaction)
        if CHEBI_METHANE not in chebis:
            return False
        participants = reaction.left_participants + reaction.right_participants
        return (
            any(
                cls._has_pattern(participant, cls.METHYL_THIOETHER_PATTERN)
                for participant in participants
            )
            and any(
                cls._has_pattern(participant, cls.ORGANIC_THIOL_PATTERN)
                for participant in participants
            )
            and any(
                cls._has_pattern(participant, cls.DISULFIDE_PATTERN)
                for participant in participants
            )
        )

    @staticmethod
    def _chebi_ids(reaction: Reaction) -> set[str]:
        return {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }

    @staticmethod
    def _has_pattern(participant: Participant, pattern: Chem.Mol | None) -> bool:
        mol = participant.get_mol()
        return (
            pattern is not None and mol is not None and mol.HasSubstructMatch(pattern)
        )

    @staticmethod
    def _reaction_text(reaction: Reaction) -> str:
        parts = [reaction.label or ""]
        parts.extend(
            participant.name or ""
            for participant in reaction.left_participants + reaction.right_participants
        )
        return " ".join(parts).lower()
