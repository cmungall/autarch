"""monoatomic ion transmembrane transporter activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.cytochrome_c_oxidase import CytochromeCOxidase
from autarch.ontology.monoatomic_cation_transmembrane_transporter_activity import MonoatomicCationTransmembraneTransporterActivity
from autarch.ontology.proton_transmembrane_transporter_activity import ProtonTransmembraneTransporterActivity
from autarch.ontology.translocation_of_hydrons import TranslocationOfHydrons
from autarch.ontology.translocation_of_inorganic_cations_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import TranslocationOfInorganicCationsLinkedToTheHydrolysisOfANucleosideTriphosphate
from autarch.ontology.transport_utils import coupled_transported_pairs, is_monoatomic_anion


class MonoatomicIonTransmembraneTransporterActivity(ExplicitGoAggregate):
    """monoatomic ion transmembrane transporter activity."""

    GO_ID = "GO:0015075"
    CONCEPT_PHRASE = "monoatomic ion transmembrane transporter activity"
    CHILD_CLASSES = (
        MonoatomicCationTransmembraneTransporterActivity,
        ProtonTransmembraneTransporterActivity,
        CytochromeCOxidase,
        TranslocationOfHydrons,
        TranslocationOfInorganicCationsLinkedToTheHydrolysisOfANucleosideTriphosphate,
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if any(
            is_monoatomic_anion(left_participant)
            for left_participant, _ in coupled_transported_pairs(reaction)
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Monoatomic anion is transported between membrane locations",
            )
        return super().check_membership_impl(reaction)
