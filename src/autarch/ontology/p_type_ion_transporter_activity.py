"""P-type ion transporter activity.

Enables ATP-driven ion transport via a phosphorylated Asp transporter
intermediate.
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.atpase_coupled_monoatomic_cation_transmembrane_transporter_activity import (
    ATPaseCoupledMonoatomicCationTransmembraneTransporterActivity,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.p_type_transport_utils import check_p_type_cation_transport


class PTypeIonTransporterActivity(ExplicitGoAggregate):
    """P-type ion transporter activity.

    Enables ATP-driven ion transport via a phosphorylated Asp transporter
    intermediate.
    """

    GO_ID = "GO:0015662"
    CONCEPT_PHRASE = "P-type ion transporter activity"
    CHILD_CLASSES = (ATPaseCoupledMonoatomicCationTransmembraneTransporterActivity,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for ATPase cation transport matching known P-type directions."""
        return check_p_type_cation_transport(reaction, type(self).concept_phrase())
