"""transferring other groups."""

from autarch.ontology.acyl_coa_mutase_activity import AcylCoAMutaseActivity
from autarch.ontology.carboxyaminoimidazole_ribonucleotide_mutase_activity import (
    CarboxyaminoimidazoleRibonucleotideMutaseActivity,
)
from autarch.ontology.chorismate_mutase_activity import ChorismateMutaseActivity
from autarch.ontology.cobalt_precorrin_8_methylmutase_activity import (
    CobaltPrecorrin8MethylmutaseActivity,
)
from autarch.ontology.d_ribose_pyranase_activity import DRibosePyranaseActivity
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.four_carboxymethyl_four_methylbutenolide_mutase_activity import (
    FourCarboxymethylFourMethylbutenolideMutaseActivity,
)
from autarch.ontology.isomaltulose_synthase_activity import IsomaltuloseSynthaseActivity
from autarch.ontology.maltose_alpha_d_glucosyltransferase_activity import (
    MaltoseAlphaDGlucosyltransferaseActivity,
)
from autarch.ontology.methylaspartate_mutase_activity import MethylaspartateMutaseActivity
from autarch.ontology.oxidosqualene_cyclase_activity import OxidosqualeneCyclaseActivity
from autarch.ontology.precorrin_8x_methylmutase_activity import (
    Precorrin8XMethylmutaseActivity,
)
from autarch.ontology.pseudouridine_synthase_activity import (
    PseudouridineSynthaseActivity,
)
from autarch.ontology.squalene_hopene_cyclase_activity import (
    SqualeneHopeneCyclaseActivity,
)
from autarch.ontology.two_acetolactate_mutase_activity import (
    TwoAcetolactateMutaseActivity,
)
from autarch.ontology.two_methyleneglutarate_mutase_activity import (
    TwoMethyleneglutarateMutaseActivity,
)
from autarch.ontology.udp_arabinopyranose_mutase_activity import (
    UDPArabinopyranoseMutaseActivity,
)
from autarch.ontology.udp_galactopyranose_mutase_activity import (
    UDPGalactopyranoseMutaseActivity,
)


class TransferringOtherGroups(ExplicitEcAggregate):
    """transferring other groups."""

    EC_NUMBER_PREFIX = "5.4.99.-"
    CHILD_CLASSES = (
        AcylCoAMutaseActivity,
        CarboxyaminoimidazoleRibonucleotideMutaseActivity,
        ChorismateMutaseActivity,
        CobaltPrecorrin8MethylmutaseActivity,
        DRibosePyranaseActivity,
        FourCarboxymethylFourMethylbutenolideMutaseActivity,
        IsomaltuloseSynthaseActivity,
        MaltoseAlphaDGlucosyltransferaseActivity,
        MethylaspartateMutaseActivity,
        Precorrin8XMethylmutaseActivity,
        PseudouridineSynthaseActivity,
        OxidosqualeneCyclaseActivity,
        SqualeneHopeneCyclaseActivity,
        TwoAcetolactateMutaseActivity,
        TwoMethyleneglutarateMutaseActivity,
        UDPArabinopyranoseMutaseActivity,
        UDPGalactopyranoseMutaseActivity,
    )
