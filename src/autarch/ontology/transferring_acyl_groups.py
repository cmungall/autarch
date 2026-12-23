"""transferring acyl groups."""

from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.lysolecithin_acylmutase_activity import (
    LysolecithinAcylmutaseActivity,
)


class TransferringAcylGroups(ExplicitEcAggregate):
    """transferring acyl groups."""

    EC_NUMBER_PREFIX = "5.4.1.-"
    CHILD_CLASSES = (LysolecithinAcylmutaseActivity,)
