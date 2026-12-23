"""oxidoreductase acting on the aldehyde or oxo group of donors.

Catalysis of an oxidation-reduction (redox) reaction in which an aldehyde or
ketone (oxo) group acts as a hydrogen or electron donor and reduces a hydrogen
or electron acceptor.
"""

from collections import Counter

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_CO2, CHEBI_H2O
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors_iron_sulfur_protein_as_acceptor import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsIronSulfurProteinAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsOxygenAsAcceptor,
)
from autarch.ontology.reaction import ReactionClass

CHEBI_FE_II = "CHEBI:29033"
CHEBI_FE_III = "CHEBI:29034"
CHEBI_FORMATE = "CHEBI:15740"
CHEBI_FORMALDEHYDE = "CHEBI:16842"
CHEBI_METHANOL = "CHEBI:17790"

ALPHA_KETO_CARBOXYLATE_PATTERN = Chem.MolFromSmarts("[CX3](=O)[CX3](=O)[O;H1,X1-]")
DISULFIDE_PATTERN = Chem.MolFromSmarts("[S]-[S]")
THIOESTER_PATTERN = Chem.MolFromSmarts("[CX3](=O)[S]")


class OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors(ReactionClass):
    """oxidoreductase acting on the aldehyde or oxo group of donors.

    Catalysis of an oxidation-reduction (redox) reaction in which an aldehyde
    or ketone (oxo) group acts as a hydrogen or electron donor and reduces a
    hydrogen or electron acceptor.
    """

    GO_ID = "GO:0016903"
    EC_NUMBER_PREFIX = "1.2.-.-"
    CHILD_CLASSES = (
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor,
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsOxygenAsAcceptor,
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsIronSulfurProteinAsAcceptor,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)

    def check_membership_impl(self, reaction: Reaction):
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Oxidoreductase acting on the aldehyde or oxo group of donors",
        )
        if child_result.is_member:
            return child_result

        residual_context = self._supported_residual_context(reaction)
        if residual_context is not None:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Oxidoreductase acting on the aldehyde or oxo group of "
                    f"donors: {residual_context}"
                ),
            )

        return child_result

    @classmethod
    def _supported_residual_context(cls, reaction: Reaction) -> str | None:
        """Return supported EC 1.2 parent contexts outside modeled children."""
        if reaction.is_transport_reaction():
            return None

        if cls._has_formate_cytochrome_oxidation(reaction):
            return "formate oxidation to CO2 with cytochrome reduction"

        if cls._has_lipoyl_oxoacid_decarboxylation(reaction):
            return "lipoyl-protein 2-oxoacid oxidative decarboxylation"

        if cls._has_formaldehyde_disproportionation(reaction):
            return "formaldehyde disproportionation to methanol and formate"

        return None

    @classmethod
    def _has_formate_cytochrome_oxidation(cls, reaction: Reaction) -> bool:
        """Recognize formate dehydrogenases that use cytochrome acceptors."""
        if "cytochrome" not in (reaction.label or "").lower():
            return False

        left_counts = cls._chebi_counts(reaction.left_participants)
        right_counts = cls._chebi_counts(reaction.right_participants)
        return (
            left_counts[CHEBI_FORMATE] >= 1
            and left_counts[CHEBI_FE_III] >= 1
            and right_counts[CHEBI_FE_II] >= 1
            and right_counts[CHEBI_CO2] >= 1
        )

    @classmethod
    def _has_lipoyl_oxoacid_decarboxylation(cls, reaction: Reaction) -> bool:
        """Recognize 2-oxoacid oxidation coupled to lipoyl-protein acylation."""
        label = (reaction.label or "").lower()
        if "lipoyl" not in label or "dihydrolipoyl" not in label:
            return False

        return (
            any(participant.chebi_id == CHEBI_CO2 for participant in reaction.right_participants)
            and any(
                cls._has_pattern(participant, DISULFIDE_PATTERN)
                and "protein" in (participant.name or "").lower()
                for participant in reaction.left_participants
            )
            and any(
                cls._has_pattern(participant, ALPHA_KETO_CARBOXYLATE_PATTERN)
                for participant in reaction.left_participants
            )
            and any(
                cls._has_pattern(participant, THIOESTER_PATTERN)
                and "protein" in (participant.name or "").lower()
                for participant in reaction.right_participants
            )
        )

    @classmethod
    def _has_formaldehyde_disproportionation(cls, reaction: Reaction) -> bool:
        """Recognize formaldehyde dismutation without an external acceptor."""
        left_counts = cls._chebi_counts(reaction.left_participants)
        right_counts = cls._chebi_counts(reaction.right_participants)
        return (
            left_counts[CHEBI_FORMALDEHYDE] >= 2
            and left_counts[CHEBI_H2O] >= 1
            and right_counts[CHEBI_METHANOL] >= 1
            and right_counts[CHEBI_FORMATE] >= 1
        )

    @staticmethod
    def _has_pattern(participant: Participant, pattern: Chem.Mol | None) -> bool:
        if pattern is None:
            return False
        mol = participant.get_mol()
        return mol is not None and mol.HasSubstructMatch(pattern)

    @staticmethod
    def _chebi_counts(participants: list[Participant]) -> Counter[str]:
        counts: Counter[str] = Counter()
        for participant in participants:
            if participant.chebi_id is not None:
                counts[participant.chebi_id] += max(participant.count, 1)
        return counts
