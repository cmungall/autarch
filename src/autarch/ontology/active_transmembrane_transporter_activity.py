"""active transmembrane transporter activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_ADP, CHEBI_ATP
from autarch.ontology.abc_type_carbohydrate_transporter import (
    ABCTypeCarbohydrateTransporter,
)
from autarch.ontology.abc_type_polar_amino_acid_transporter import (
    ABCTypePolarAminoAcidTransporter,
)
from autarch.ontology.atpase_coupled_transmembrane_transporter import (
    ATPaseCoupledTransmembraneTransporter,
)
from autarch.ontology.carbohydrate_transmembrane_transporter_activity import (
    CarbohydrateTransmembraneTransporterActivity,
)
from autarch.ontology.cytochrome_c_oxidase import CytochromeCOxidase
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.primary_active_transmembrane_transporter import (
    PrimaryActiveTransmembraneTransporter,
)
from autarch.ontology.secondary_active_transmembrane_transporter_activity import (
    SecondaryActiveTransmembraneTransporterActivity,
)
from autarch.ontology.translocase_linked_to_decarboxylation import (
    TranslocaseLinkedToDecarboxylation,
)
from autarch.ontology.translocase_linked_to_hydrolysis import (
    TranslocaseLinkedToHydrolysis,
)
from autarch.ontology.translocation_of_amino_acids_and_peptides_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import (
    TranslocationOfAminoAcidsAndPeptidesLinkedToTheHydrolysisOfANucleosideTriphosphate,
)
from autarch.ontology.translocation_of_hydrons import TranslocationOfHydrons
from autarch.ontology.translocation_of_inorganic_anions_and_their_chelates_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import (
    TranslocationOfInorganicAnionsAndTheirChelatesLinkedToTheHydrolysisOfANucleosideTriphosphate,
)
from autarch.ontology.translocation_of_inorganic_cations_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import (
    TranslocationOfInorganicCationsLinkedToTheHydrolysisOfANucleosideTriphosphate,
)

ATP_ADP_EXCHANGE_IDS = {CHEBI_ADP, CHEBI_ATP}


class ActiveTransmembraneTransporterActivity(ExplicitGoAggregate):
    """active transmembrane transporter activity."""

    GO_ID = "GO:0022804"
    CONCEPT_PHRASE = "active transmembrane transporter activity"
    CHILD_CLASSES = (
        SecondaryActiveTransmembraneTransporterActivity,
        ATPaseCoupledTransmembraneTransporter,
        ABCTypeCarbohydrateTransporter,
        ABCTypePolarAminoAcidTransporter,
        PrimaryActiveTransmembraneTransporter,
        TranslocaseLinkedToHydrolysis,
        TranslocaseLinkedToDecarboxylation,
        TranslocationOfHydrons,
        TranslocationOfInorganicCationsLinkedToTheHydrolysisOfANucleosideTriphosphate,
        TranslocationOfInorganicAnionsAndTheirChelatesLinkedToTheHydrolysisOfANucleosideTriphosphate,
        TranslocationOfAminoAcidsAndPeptidesLinkedToTheHydrolysisOfANucleosideTriphosphate,
        CytochromeCOxidase,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_atp_adp_exchange(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Active transmembrane transporter activity: ATP/ADP exchange",
            )

        group_translocation = (
            CarbohydrateTransmembraneTransporterActivity.group_translocation_context(
                reaction
            )
        )
        if group_translocation is not None:
            return ClassificationResult(
                is_member=True,
                explanation=f"Active carbohydrate group translocation: {group_translocation}",
            )

        return child_result


def _has_atp_adp_exchange(reaction: Reaction) -> bool:
    """Return True for direct ATP/ADP transmembrane exchange without hydrolysis."""
    if not reaction.is_transport_reaction():
        return False

    participant_ids = {
        participant.chebi_id
        for participant in reaction.all_participants()
        if participant.chebi_id is not None
    }
    if participant_ids != ATP_ADP_EXCHANGE_IDS:
        return False

    transported_ids = {
        molecule_id for molecule_id, _, _ in reaction.get_transported_molecules()
    }
    return transported_ids == ATP_ADP_EXCHANGE_IDS
