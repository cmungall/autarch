"""mannosyltransferase activity."""

from autarch.molecules import CHEBI_GDP, CHEBI_UDP
from autarch.ontology.specific_hexosyltransferase_activity import (
    SpecificHexosyltransferaseActivity,
)

CHEBI_GDP_MANNOSE = "CHEBI:57527"
CHEBI_UDP_N_ACETYL_ALPHA_D_MANNOSAMINOURONATE = "CHEBI:70731"


class MannosyltransferaseActivity(SpecificHexosyltransferaseActivity):
    """mannosyltransferase activity."""

    GO_ID = "GO:0000030"
    CONCEPT_PHRASE = "mannosyltransferase activity"
    DONOR_IDS = frozenset(
        {
            CHEBI_GDP_MANNOSE,
            CHEBI_UDP_N_ACETYL_ALPHA_D_MANNOSAMINOURONATE,
        }
    )
    PRODUCT_IDS = frozenset({CHEBI_GDP, CHEBI_UDP})
    DONOR_PRODUCT_IDS = {
        CHEBI_GDP_MANNOSE: frozenset({CHEBI_GDP}),
        CHEBI_UDP_N_ACETYL_ALPHA_D_MANNOSAMINOURONATE: frozenset({CHEBI_UDP}),
    }
