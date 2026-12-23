"""transferring hydroxy groups."""

from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.hydroxyaminobenzene_mutase_activity import (
    HydroxyaminobenzeneMutaseActivity,
)
from autarch.ontology.isochorismate_synthase_activity import (
    IsochorismateSynthaseActivity,
)
from autarch.ontology.octadecadienoate_8_hydroperoxide_isomerase_activity import (
    Octadecadienoate8HydroperoxideIsomeraseActivity,
)
from autarch.ontology.three_hydroxyaminophenol_mutase_activity import (
    ThreeHydroxyaminophenolMutaseActivity,
)


class TransferringHydroxyGroups(ExplicitEcAggregate):
    """transferring hydroxy groups."""

    EC_NUMBER_PREFIX = "5.4.4.-"
    CHILD_CLASSES = (
        HydroxyaminobenzeneMutaseActivity,
        IsochorismateSynthaseActivity,
        Octadecadienoate8HydroperoxideIsomeraseActivity,
        ThreeHydroxyaminophenolMutaseActivity,
    )
