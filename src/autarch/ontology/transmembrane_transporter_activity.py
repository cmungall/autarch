"""transmembrane transporter activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.abc_type_carbohydrate_transporter import ABCTypeCarbohydrateTransporter
from autarch.ontology.abc_type_polar_amino_acid_transporter import ABCTypePolarAminoAcidTransporter
from autarch.ontology.atpase_coupled_transmembrane_transporter import ATPaseCoupledTransmembraneTransporter
from autarch.ontology.carbohydrate_transmembrane_transporter_activity import CarbohydrateTransmembraneTransporterActivity
from autarch.ontology.cytochrome_c_oxidase import CytochromeCOxidase
from autarch.ontology.monoatomic_ion_transmembrane_transporter_activity import MonoatomicIonTransmembraneTransporterActivity
from autarch.ontology.proton_transmembrane_transporter_activity import ProtonTransmembraneTransporterActivity
from autarch.ontology.primary_active_transmembrane_transporter import PrimaryActiveTransmembraneTransporter
from autarch.ontology.translocase_linked_to_hydrolysis import TranslocaseLinkedToHydrolysis
from autarch.ontology.translocation_of_amino_acids_and_peptides_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import TranslocationOfAminoAcidsAndPeptidesLinkedToTheHydrolysisOfANucleosideTriphosphate
from autarch.ontology.translocation_of_hydrons import TranslocationOfHydrons
from autarch.ontology.translocation_of_inorganic_anions_and_their_chelates_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import TranslocationOfInorganicAnionsAndTheirChelatesLinkedToTheHydrolysisOfANucleosideTriphosphate
from autarch.ontology.translocation_of_inorganic_cations_linked_to_the_hydrolysis_of_a_nucleoside_triphosphate import TranslocationOfInorganicCationsLinkedToTheHydrolysisOfANucleosideTriphosphate
from autarch.ontology.transport_utils import transported_pair_descriptions, transported_pairs


class TransmembraneTransporterActivity(ExplicitGoAggregate):
    """transmembrane transporter activity."""

    GO_ID = "GO:0022857"
    CONCEPT_PHRASE = "transmembrane transporter activity"
    CHILD_CLASSES = (MonoatomicIonTransmembraneTransporterActivity, CarbohydrateTransmembraneTransporterActivity, ProtonTransmembraneTransporterActivity, ATPaseCoupledTransmembraneTransporter, ABCTypeCarbohydrateTransporter, ABCTypePolarAminoAcidTransporter, PrimaryActiveTransmembraneTransporter, TranslocaseLinkedToHydrolysis, TranslocationOfHydrons, TranslocationOfInorganicCationsLinkedToTheHydrolysisOfANucleosideTriphosphate, TranslocationOfInorganicAnionsAndTheirChelatesLinkedToTheHydrolysisOfANucleosideTriphosphate, TranslocationOfAminoAcidsAndPeptidesLinkedToTheHydrolysisOfANucleosideTriphosphate, CytochromeCOxidase,)

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(reaction) or bool(transported_pairs(reaction))

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        direct_transport = transported_pairs(reaction)
        if direct_transport:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Participant is transported between membrane locations: "
                    f"{', '.join(transported_pair_descriptions(direct_transport))}"
                ),
            )

        return child_result
