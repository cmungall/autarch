"""proton transmembrane transporter activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.cytochrome_c_oxidase import CytochromeCOxidase
from autarch.ontology.translocation_of_hydrons import TranslocationOfHydrons
from autarch.ontology.transport_utils import has_hydron_translocation


class ProtonTransmembraneTransporterActivity(ExplicitGoAggregate):
    """proton transmembrane transporter activity."""

    GO_ID = "GO:0015078"
    CONCEPT_PHRASE = "proton transmembrane transporter activity"
    CHILD_CLASSES = (CytochromeCOxidase, TranslocationOfHydrons,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if has_hydron_translocation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Hydron is transported between membrane locations",
            )
        return super().check_membership_impl(reaction)
