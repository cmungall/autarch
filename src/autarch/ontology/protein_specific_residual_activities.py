"""Small exact protein-modification activities for protein-wrapper residuals."""

from __future__ import annotations

from collections import Counter

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_O2,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_CACHE_PHOSPHATE = "CHEBI:16838"

CHEBI_DEOXYHYPUSINE_PROTEIN = "CHEBI:82657"
CHEBI_HYPUSINE_PROTEIN = "CHEBI:13193"

CHEBI_ARGINYL_PROTEIN = "CHEBI:29965"
CHEBI_GLUTAMINYL_PROTEIN = "CHEBI:30011"
CHEBI_ADP_RIBOSYL_ARGINYL_PROTEIN = "CHEBI:142554"
CHEBI_NICOTINAMIDE = "CHEBI:17154"
CHEBI_AMMONIUM = "CHEBI:28938"

CHEBI_PEPTIDYL_AMIDOGLYCOLATE = "CHEBI:142768"
CHEBI_PEPTIDE_C_TERMINAL_AMIDE = "CHEBI:137001"
CHEBI_GLYOXYLATE = "CHEBI:36655"

CHEBI_METHIONYL_PROTEIN = "CHEBI:16044"
CHEBI_METHIONYL_S_OXIDE_PROTEIN = "CHEBI:44120"
CHEBI_METHIONYL_R_OXIDE_PROTEIN = "CHEBI:45764"
CHEBI_THIOREDOXIN_DISULFIDE = "CHEBI:50058"
CHEBI_CYSTEINYL_PROTEIN = "CHEBI:29950"
CHEBI_GLUTATHIONE = "CHEBI:131728"
CHEBI_GLUTATHIONE_DISULFIDE = "CHEBI:58297"
CHEBI_PEROXIREDOXIN_S_OXY_CYSTEINYL = "CHEBI:61974"
CHEBI_PEROXIREDOXIN_S_HYDROXY_CYSTEINYL = "CHEBI:61973"

CHEBI_GLUCOSYL_GALACTOSYL_HYDROXYLYSYL_PROTEIN = "CHEBI:133452"
CHEBI_GALACTOSYL_HYDROXYLYSYL_PROTEIN = "CHEBI:133443"
CHEBI_GLUCOSE = "CHEBI:4167"

CHEBI_DETYROSINATED_TUBULIN = "CHEBI:149555"
CHEBI_TYROSINATED_TUBULIN = "CHEBI:149554"
CHEBI_TYROSINE = "CHEBI:58315"

CHEBI_HOLOCYTOCHROME_C = "CHEBI:83739"
CHEBI_FERROHEME_B = "CHEBI:60344"

CHEBI_OCTANOYL_ACP = "CHEBI:78463"
CHEBI_LYSYL_PROTEIN = "CHEBI:29969"
CHEBI_OCTANOYL_LYSYL_PROTEIN = "CHEBI:78809"
CHEBI_HOLO_ACP = "CHEBI:64479"
CHEBI_APO_ACP = "CHEBI:29999"
CHEBI_PHOSPHOPANTETHEINE = "CHEBI:61723"

CHEBI_S_ACETYLPHOSPHOPANTETHEINE = "CHEBI:58555"
CHEBI_HOLO_CITRATE_LYASE_ACP = "CHEBI:82683"
CHEBI_ACETYL_CITRATE_LYASE_ACP = "CHEBI:137976"

CHEBI_GLUTARYL_COA = "CHEBI:57378"
CHEBI_GLUTARYL_LYSYL_PROTEIN = "CHEBI:87828"
CHEBI_GLUTAMYL_PROTEIN = "CHEBI:29973"

CHEBI_HEXADECANOYL_CYSTEINYL_PROTEIN = "CHEBI:74151"
CHEBI_HEXADECANOATE = "CHEBI:7896"
CHEBI_PALMITOYL_COA = "CHEBI:57379"

CHEBI_GLUTAMATE_METHYL_ESTER_PROTEIN = "CHEBI:82795"
CHEBI_METHANOL = "CHEBI:17790"

CHEBI_ACETYL_LYSYL_PROTEIN = "CHEBI:61930"
CHEBI_ACETYL_ADP_RIBOSE = "CHEBI:83767"
CHEBI_PROPANOYL_LYSYL_PROTEIN = "CHEBI:138019"
CHEBI_PROPANOYL_ADP_RIBOSE = "CHEBI:145015"

CHEBI_ALLYSYL_PROTEIN = "CHEBI:131803"
CHEBI_H2O2 = "CHEBI:16240"

CHEBI_FARNESYLCYSTEINE_METHYL_ESTER = "CHEBI:90511"
CHEBI_FARNESYLCYSTEINE = "CHEBI:90510"
CHEBI_PP2A_LEUCINE_METHYL_ESTER = "CHEBI:90517"
CHEBI_PP2A_LEUCINE = "CHEBI:90516"

CHEBI_LIPOATE = "CHEBI:83088"
CHEBI_LIPOYL_LYSYL_PROTEIN = "CHEBI:83099"
CHEBI_AMP = "CHEBI:456215"
CHEBI_DIPHOSPHATE = "CHEBI:33019"

CHEBI_ISOGLUTAMYL_LYSYL_PROTEIN = "CHEBI:138370"
CHEBI_N_TERMINAL_GLUTAMINYL_PEPTIDE = "CHEBI:64722"
CHEBI_N_TERMINAL_PYROGLUTAMYL_PEPTIDE = "CHEBI:87215"

CHEBI_DIACYL_PHOSPHATIDYLGLYCEROL = "CHEBI:64716"
CHEBI_DIACYLGLYCERYL_CYSTEINYL_PROLIPOPROTEIN = "CHEBI:140658"
CHEBI_SN_GLYCEROL_1_PHOSPHATE = "CHEBI:57685"

CHEBI_GLC1P_MANNOSE_DERIVATIVE = "CHEBI:138011"
CHEBI_MANNOSE_DERIVATIVE = "CHEBI:27535"
CHEBI_GLC1P = "CHEBI:58601"


class DeoxyhypusineMonooxygenaseActivity(ReactionClass):
    """deoxyhypusine monooxygenase activity."""

    GO_ID = "GO:0019135"
    EC_NUMBER_PREFIX = "1.14.99.29"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for deoxyhypusine protein hydroxylation."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_DEOXYHYPUSINE_PROTEIN, CHEBI_O2},
            right_required={CHEBI_HYPUSINE_PROTEIN, CHEBI_H2O},
            explanation=(
                "Deoxyhypusine monooxygenase activity: O2-dependent conversion "
                "of deoxyhypusine protein to hypusine protein"
            ),
        )


class PeptideMethionineSOxideReductaseActivity(ReactionClass):
    """peptide-methionine (S)-S-oxide reductase activity."""

    GO_ID = "GO:0008113"
    EC_NUMBER_PREFIX = "1.8.4.11"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for methionyl protein and methionine sulfoxide protein interconversion."""
        return _check_exact_reaction(
            reaction,
            left_required={
                CHEBI_METHIONYL_PROTEIN,
                CHEBI_THIOREDOXIN_DISULFIDE,
                CHEBI_H2O,
            },
            right_required={
                CHEBI_METHIONYL_S_OXIDE_PROTEIN,
                CHEBI_CYSTEINYL_PROTEIN,
            },
            explanation=(
                "Peptide-methionine (S)-S-oxide reductase activity: "
                "thioredoxin-coupled methionyl protein sulfoxide interconversion"
            ),
        )


class PeptideMethionineROxideReductaseActivity(ReactionClass):
    """peptide-methionine (R)-S-oxide reductase activity."""

    GO_ID = "GO:0033743"
    EC_NUMBER_PREFIX = "1.8.4.12"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for methionyl protein and R-methionine sulfoxide interconversion."""
        return _check_exact_reaction(
            reaction,
            left_required={
                CHEBI_METHIONYL_PROTEIN,
                CHEBI_THIOREDOXIN_DISULFIDE,
                CHEBI_H2O,
            },
            right_required={
                CHEBI_METHIONYL_R_OXIDE_PROTEIN,
                CHEBI_CYSTEINYL_PROTEIN,
            },
            explanation=(
                "Peptide-methionine (R)-S-oxide reductase activity: "
                "thioredoxin-coupled methionyl protein sulfoxide interconversion"
            ),
        )


class ProteinDisulfideReductaseNADOrNADPActivity(ReactionClass):
    """protein-disulfide reductase [NAD(P)H] activity."""

    GO_ID = "GO:0047134"
    EC_NUMBER_PREFIX = "1.8.1.8"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for protein dithiol/disulfide redox coupled to NAD(P)."""
        if _has_nicotinamide_protein_disulfide_direction(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Protein-disulfide reductase [NAD(P)H] activity: "
                    "protein dithiol oxidized to protein disulfide as NAD(P)+ "
                    "is reduced"
                ),
            )
        if _has_nicotinamide_protein_disulfide_direction(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Protein-disulfide reductase [NAD(P)H] activity detected "
                    "in the reverse reaction orientation"
                ),
            )
        return ClassificationResult(
            is_member=False,
            explanation="Required protein dithiol/disulfide and NAD(P) pair not detected",
        )


class ProteinDisulfideReductaseGlutathioneActivity(ReactionClass):
    """protein-disulfide reductase (glutathione) activity."""

    GO_ID = "GO:0019153"
    EC_NUMBER_PREFIX = "1.8.4.2"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for glutathione-coupled protein disulfide reduction."""
        if _has_glutathione_protein_disulfide_direction(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Protein-disulfide reductase (glutathione) activity: "
                    "glutathione reduces a protein disulfide to protein dithiol"
                ),
            )
        if _has_glutathione_protein_disulfide_direction(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Protein-disulfide reductase (glutathione) activity "
                    "detected in the reverse reaction orientation"
                ),
            )
        return ClassificationResult(
            is_member=False,
            explanation=(
                "Required glutathione and protein disulfide/dithiol pair not detected"
            ),
        )


class SulfiredoxinActivity(ReactionClass):
    """sulfiredoxin activity."""

    GO_ID = "GO:0032542"
    EC_NUMBER_PREFIX = "1.8.98.2"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for ATP-dependent peroxiredoxin sulfinic acid reduction."""
        if _has_sulfiredoxin_direction(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Sulfiredoxin activity: ATP-dependent reduction of "
                    "S-hydroxy-S-oxy peroxiredoxin with dithiol oxidation"
                ),
            )
        if _has_sulfiredoxin_direction(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Sulfiredoxin activity detected in the reverse reaction orientation"
                ),
            )
        return ClassificationResult(
            is_member=False,
            explanation="Required ATP-coupled peroxiredoxin/dithiol repair participants not detected",
        )


class PeptidylamidoglycolateLyaseActivity(ReactionClass):
    """peptidylamidoglycolate lyase activity."""

    GO_ID = "GO:0004598"
    EC_NUMBER_PREFIX = "4.3.2.5"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for peptidylamidoglycolate cleavage to peptide amide."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_PEPTIDYL_AMIDOGLYCOLATE},
            right_required={CHEBI_PEPTIDE_C_TERMINAL_AMIDE, CHEBI_GLYOXYLATE},
            explanation=(
                "Peptidylamidoglycolate lyase activity: peptidylamidoglycolate "
                "cleaves to a C-terminal peptide amide and glyoxylate"
            ),
        )


class ProteinArginineADPRibosyltransferaseActivity(ReactionClass):
    """NAD+-protein-arginine ADP-ribosyltransferase activity."""

    GO_ID = "GO:0106274"
    EC_NUMBER_PREFIX = "2.4.2.31"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for NAD-dependent ADP-ribosylation of arginyl protein."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_ARGINYL_PROTEIN, CHEBI_NAD_PLUS},
            right_required={CHEBI_ADP_RIBOSYL_ARGINYL_PROTEIN, CHEBI_NICOTINAMIDE},
            explanation=(
                "NAD+-protein-arginine ADP-ribosyltransferase activity: "
                "NAD transfers ADP-ribose to an arginyl protein residue"
            ),
        )


class HolocytochromeCSynthaseActivity(ReactionClass):
    """holocytochrome-c synthase activity."""

    GO_ID = "GO:0004408"
    EC_NUMBER_PREFIX = "4.4.1.17"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for holo-cytochrome c cleavage to apocytochrome and heme."""
        if _has_holocytochrome_c_direction(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Holocytochrome-c synthase activity: holo-cytochrome c "
                    "yields apocytochrome cysteinyl residues and heme"
                ),
            )
        if _has_holocytochrome_c_direction(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Holocytochrome-c synthase activity detected in the reverse "
                    "reaction orientation"
                ),
            )
        return ClassificationResult(
            is_member=False,
            explanation="Required holo-cytochrome c/apocytochrome heme pair not detected",
        )


class ProteinGlucosylgalactosylhydroxylysineGlucosidaseActivity(ReactionClass):
    """protein-glucosylgalactosylhydroxylysine glucosidase activity."""

    GO_ID = "GO:0047402"
    EC_NUMBER_PREFIX = "3.2.1.107"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for glucose removal from glucosyl-galactosyl-hydroxylysyl collagen."""
        return _check_exact_reaction(
            reaction,
            left_required={
                CHEBI_GLUCOSYL_GALACTOSYL_HYDROXYLYSYL_PROTEIN,
                CHEBI_H2O,
            },
            right_required={
                CHEBI_GALACTOSYL_HYDROXYLYSYL_PROTEIN,
                CHEBI_GLUCOSE,
            },
            explanation=(
                "Protein-glucosylgalactosylhydroxylysine glucosidase activity: "
                "hydrolytic glucose removal from collagen hydroxylysine glycan"
            ),
        )


class TubulinTyrosineLigaseActivity(ReactionClass):
    """tubulin-tyrosine ligase activity."""

    GO_ID = "GO:0004835"
    EC_NUMBER_PREFIX = "6.3.2.25"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for ATP-dependent tyrosine ligation to tubulin C termini."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_DETYROSINATED_TUBULIN, CHEBI_TYROSINE, CHEBI_ATP},
            right_required={
                CHEBI_TYROSINATED_TUBULIN,
                CHEBI_ADP,
                CHEBI_CACHE_PHOSPHATE,
            },
            explanation=(
                "Tubulin-tyrosine ligase activity: ATP-dependent ligation "
                "of tyrosine to a tubulin C terminus"
            ),
        )


class ProteinLysine6OxidaseActivity(ReactionClass):
    """protein-lysine 6-oxidase activity."""

    GO_ID = "GO:0004720"
    EC_NUMBER_PREFIX = "1.4.3.13"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for O2-dependent oxidation of lysyl protein to allysyl protein."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_LYSYL_PROTEIN, CHEBI_O2, CHEBI_H2O},
            right_required={CHEBI_ALLYSYL_PROTEIN, CHEBI_H2O2, CHEBI_AMMONIUM},
            explanation=(
                "Protein-lysine 6-oxidase activity: O2-dependent oxidation of "
                "lysyl protein to allysyl protein"
            ),
        )


class LipoylOctanoylTransferaseActivity(ReactionClass):
    """lipoyl(octanoyl) transferase activity."""

    GO_ID = "GO:0033819"
    EC_NUMBER_PREFIX = "2.3.1.181"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for octanoyl transfer from ACP to a lysyl protein residue."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_OCTANOYL_ACP, CHEBI_LYSYL_PROTEIN},
            right_required={CHEBI_OCTANOYL_LYSYL_PROTEIN, CHEBI_HOLO_ACP},
            explanation=(
                "Lipoyl(octanoyl) transferase activity: octanoyl transfer "
                "from ACP to a lysyl protein residue"
            ),
        )


class LipoateProteinLigaseActivity(ReactionClass):
    """lipoate-protein ligase activity."""

    GO_ID = "GO:0016979"
    EC_NUMBER_PREFIX = "6.3.1.20"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for ATP-dependent lipoate ligation to lysyl protein."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_LYSYL_PROTEIN, CHEBI_LIPOATE, CHEBI_ATP},
            right_required={
                CHEBI_LIPOYL_LYSYL_PROTEIN,
                CHEBI_AMP,
                CHEBI_DIPHOSPHATE,
            },
            explanation=(
                "Lipoate-protein ligase activity: ATP-dependent lipoate ligation "
                "to lysyl lipoyl-carrier protein"
            ),
        )


class AcylCarrierProteinPhosphodiesteraseActivity(ReactionClass):
    """[acyl-carrier-protein] phosphodiesterase activity."""

    GO_ID = "GO:0008770"
    EC_NUMBER_PREFIX = "3.1.4.14"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of holo-ACP to apo-ACP plus phosphopantetheine."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_HOLO_ACP, CHEBI_H2O},
            right_required={CHEBI_APO_ACP, CHEBI_PHOSPHOPANTETHEINE},
            explanation=(
                "[Acyl-carrier-protein] phosphodiesterase activity: hydrolysis "
                "of holo-ACP releases apo-ACP and phosphopantetheine"
            ),
        )


class CitrateLyaseACPAcetyltransferaseActivity(ReactionClass):
    """deacetyl-[citrate-(pro-3S)-lyase] S-acetyltransferase activity."""

    GO_ID = "GO:0047187"
    EC_NUMBER_PREFIX = "2.3.1.49"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for acetyl transfer from phosphopantetheine to citrate lyase ACP."""
        return _check_exact_reaction(
            reaction,
            left_required={
                CHEBI_S_ACETYLPHOSPHOPANTETHEINE,
                CHEBI_HOLO_CITRATE_LYASE_ACP,
            },
            right_required={
                CHEBI_ACETYL_CITRATE_LYASE_ACP,
                CHEBI_PHOSPHOPANTETHEINE,
            },
            explanation=(
                "Citrate lyase ACP acetyltransferase activity: "
                "S-acetylphosphopantetheine acetylates citrate lyase ACP"
            ),
        )


class PeptideGlutaryltransferaseActivity(ReactionClass):
    """peptide glutaryltransferase activity."""

    GO_ID = "GO:0106228"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for glutaryl-CoA transfer to a lysyl protein residue."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_GLUTARYL_COA, CHEBI_LYSYL_PROTEIN},
            right_required={CHEBI_GLUTARYL_LYSYL_PROTEIN, CHEBI_COA},
            explanation=(
                "Peptide glutaryltransferase activity: glutaryl-CoA acylates "
                "a lysyl protein residue"
            ),
        )


class ProteinPalmitoylThioesteraseActivity(ReactionClass):
    """palmitoyl-(protein) hydrolase activity."""

    GO_ID = "GO:0008474"
    EC_NUMBER_PREFIX = "3.1.2.22"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of palmitoyl-cysteinyl protein."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_HEXADECANOYL_CYSTEINYL_PROTEIN, CHEBI_H2O},
            right_required={CHEBI_CYSTEINYL_PROTEIN, CHEBI_HEXADECANOATE},
            explanation=(
                "Palmitoyl-(protein) hydrolase activity: water removes "
                "hexadecanoyl from cysteinyl protein"
            ),
        )


class ProteinCysteinePalmitoyltransferaseActivity(ReactionClass):
    """protein-cysteine S-palmitoyltransferase activity."""

    GO_ID = "GO:0019706"
    EC_NUMBER_PREFIX = "2.3.1.225"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for palmitoyl-CoA transfer to cysteinyl protein."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_CYSTEINYL_PROTEIN, CHEBI_PALMITOYL_COA},
            right_required={CHEBI_HEXADECANOYL_CYSTEINYL_PROTEIN, CHEBI_COA},
            explanation=(
                "Protein-cysteine S-palmitoyltransferase activity: "
                "palmitoyl-CoA acylates a cysteinyl protein residue"
            ),
        )


class ProteinGlutamateMethylesteraseActivity(ReactionClass):
    """protein-glutamate methylesterase activity."""

    GO_ID = "GO:0008984"
    EC_NUMBER_PREFIX = "3.1.1.61"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of protein glutamate methyl ester."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_GLUTAMATE_METHYL_ESTER_PROTEIN, CHEBI_H2O},
            right_required={CHEBI_GLUTAMYL_PROTEIN, CHEBI_METHANOL},
            explanation=(
                "Protein-glutamate methylesterase activity: water hydrolyzes "
                "protein glutamate methyl ester to glutamyl protein and methanol"
            ),
        )


class NADDependentProteinLysineDeacylaseActivity(ReactionClass):
    """NAD-dependent protein lysine deacylase activity."""

    GO_ID = "GO:0141218"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    ACYL_PAIRS = (
        (CHEBI_ACETYL_LYSYL_PROTEIN, CHEBI_ACETYL_ADP_RIBOSE),
        (CHEBI_PROPANOYL_LYSYL_PROTEIN, CHEBI_PROPANOYL_ADP_RIBOSE),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for NAD-dependent lysine deacylation to acyl-ADP-ribose."""
        if _has_nad_deacylase_direction(
            reaction.left_participants,
            reaction.right_participants,
            self.ACYL_PAIRS,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "NAD-dependent protein lysine deacylase activity: NAD and "
                    "water remove an acyl group from lysyl protein"
                ),
            )
        if _has_nad_deacylase_direction(
            reaction.right_participants,
            reaction.left_participants,
            self.ACYL_PAIRS,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "NAD-dependent protein lysine deacylase activity detected "
                    "in the reverse reaction orientation"
                ),
            )
        return ClassificationResult(
            is_member=False,
            explanation="Required NAD-dependent lysine deacylase participants not detected",
        )


class ProteinMethylesteraseActivity(ReactionClass):
    """protein methylesterase activity."""

    GO_ID = "GO:0051723"
    EC_NUMBER_PREFIX = "3.1.1.89"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    METHYL_ESTER_PAIRS = (
        (CHEBI_GLUTAMATE_METHYL_ESTER_PROTEIN, CHEBI_GLUTAMYL_PROTEIN),
        (CHEBI_FARNESYLCYSTEINE_METHYL_ESTER, CHEBI_FARNESYLCYSTEINE),
        (CHEBI_PP2A_LEUCINE_METHYL_ESTER, CHEBI_PP2A_LEUCINE),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of protein amino-acid methyl esters."""
        if _has_methylesterase_direction(
            reaction.left_participants,
            reaction.right_participants,
            self.METHYL_ESTER_PAIRS,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Protein methylesterase activity: water hydrolyzes a protein "
                    "amino-acid methyl ester to methanol and protein residue"
                ),
            )
        if _has_methylesterase_direction(
            reaction.right_participants,
            reaction.left_participants,
            self.METHYL_ESTER_PAIRS,
        ):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Protein methylesterase activity detected in the reverse "
                    "reaction orientation"
                ),
            )
        return ClassificationResult(
            is_member=False,
            explanation="Required protein methyl ester hydrolysis participants not detected",
        )


class ProteinGlutamineGammaGlutamyltransferaseActivity(ReactionClass):
    """protein-glutamine gamma-glutamyltransferase activity."""

    GO_ID = "GO:0003810"
    EC_NUMBER_PREFIX = "2.3.2.13"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for protein glutaminyl to lysyl cross-link transfer."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_GLUTAMINYL_PROTEIN, CHEBI_LYSYL_PROTEIN},
            right_required={CHEBI_ISOGLUTAMYL_LYSYL_PROTEIN, CHEBI_AMMONIUM},
            explanation=(
                "Protein-glutamine gamma-glutamyltransferase activity: "
                "glutaminyl and lysyl protein residues form an isopeptide link"
            ),
        )


class GlutaminylPeptideCyclotransferaseActivity(ReactionClass):
    """glutaminyl-peptide cyclotransferase activity."""

    GO_ID = "GO:0016603"
    EC_NUMBER_PREFIX = "2.3.2.5"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for N-terminal glutaminyl peptide cyclization."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_N_TERMINAL_GLUTAMINYL_PEPTIDE},
            right_required={CHEBI_N_TERMINAL_PYROGLUTAMYL_PEPTIDE, CHEBI_AMMONIUM},
            explanation=(
                "Glutaminyl-peptide cyclotransferase activity: N-terminal "
                "glutaminyl peptide cyclizes to pyroglutamyl peptide"
            ),
        )


class ProlipoproteinDiacylglycerylTransferaseActivity(ReactionClass):
    """phosphatidylglycerol-prolipoprotein diacylglyceryl transferase activity."""

    GO_ID = "GO:0008961"
    EC_NUMBER_PREFIX = "2.5.1.145"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for diacylglyceryl transfer to prolipoprotein cysteine."""
        return _check_exact_reaction(
            reaction,
            left_required={
                CHEBI_CYSTEINYL_PROTEIN,
                CHEBI_DIACYL_PHOSPHATIDYLGLYCEROL,
            },
            right_required={
                CHEBI_DIACYLGLYCERYL_CYSTEINYL_PROLIPOPROTEIN,
                CHEBI_SN_GLYCEROL_1_PHOSPHATE,
            },
            explanation=(
                "Phosphatidylglycerol-prolipoprotein diacylglyceryl "
                "transferase activity: diacylglyceryl transfer to a "
                "prolipoprotein cysteine"
            ),
        )


class Glucose1PhosphoDMannosylglycoproteinPhosphodiesteraseActivity(ReactionClass):
    """glucose-1-phospho-D-mannosylglycoprotein phosphodiesterase activity."""

    GO_ID = "GO:0047399"
    EC_NUMBER_PREFIX = "3.1.4.51"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for mannose-linked glucose-1-phosphate phosphodiester hydrolysis."""
        return _check_exact_reaction(
            reaction,
            left_required={CHEBI_GLC1P_MANNOSE_DERIVATIVE, CHEBI_H2O},
            right_required={CHEBI_MANNOSE_DERIVATIVE, CHEBI_GLC1P},
            explanation=(
                "Glucose-1-phospho-D-mannosylglycoprotein phosphodiesterase "
                "activity: hydrolysis releases glucose 1-phosphate from a "
                "mannosyl glycoprotein derivative"
            ),
        )


def _check_exact_reaction(
    reaction: Reaction,
    *,
    left_required: set[str],
    right_required: set[str],
    explanation: str,
) -> ClassificationResult:
    """Check exact participant sets in either reaction orientation."""
    if _has_required(reaction.left_participants, left_required) and _has_required(
        reaction.right_participants,
        right_required,
    ):
        return ClassificationResult(is_member=True, explanation=explanation)
    if _has_required(reaction.right_participants, left_required) and _has_required(
        reaction.left_participants,
        right_required,
    ):
        return ClassificationResult(
            is_member=True,
            explanation=f"{explanation} (reverse reaction orientation)",
        )
    return ClassificationResult(
        is_member=False,
        explanation="Required protein-modification participants were not detected",
    )


def _has_required(participants: list[Participant], required: set[str]) -> bool:
    chebi_ids = {
        participant.chebi_id for participant in participants if participant.chebi_id
    }
    return required <= chebi_ids


def _has_nicotinamide_protein_disulfide_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_counts = _chebi_counts(left)
    right_counts = _chebi_counts(right)
    has_nad_pair = (
        left_counts[CHEBI_NAD_PLUS] >= 1 and right_counts[CHEBI_NADH] >= 1
    ) or (
        left_counts[CHEBI_NADP_PLUS] >= 1 and right_counts[CHEBI_NADPH] >= 1
    )
    return (
        has_nad_pair
        and left_counts[CHEBI_CYSTEINYL_PROTEIN] >= 2
        and right_counts[CHEBI_THIOREDOXIN_DISULFIDE] >= 1
    )


def _has_glutathione_protein_disulfide_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_counts = _chebi_counts(left)
    right_counts = _chebi_counts(right)
    return (
        left_counts[CHEBI_THIOREDOXIN_DISULFIDE] >= 1
        and left_counts[CHEBI_GLUTATHIONE] >= 2
        and right_counts[CHEBI_CYSTEINYL_PROTEIN] >= 2
        and right_counts[CHEBI_GLUTATHIONE_DISULFIDE] >= 1
    )


def _has_sulfiredoxin_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_counts = _chebi_counts(left)
    right_counts = _chebi_counts(right)
    return (
        left_counts[CHEBI_PEROXIREDOXIN_S_OXY_CYSTEINYL] >= 1
        and left_counts[CHEBI_CYSTEINYL_PROTEIN] >= 2
        and left_counts[CHEBI_ATP] >= 1
        and right_counts[CHEBI_PEROXIREDOXIN_S_HYDROXY_CYSTEINYL] >= 1
        and right_counts[CHEBI_THIOREDOXIN_DISULFIDE] >= 1
        and right_counts[CHEBI_ADP] >= 1
        and right_counts[CHEBI_CACHE_PHOSPHATE] >= 1
    )


def _has_nad_deacylase_direction(
    left: list[Participant],
    right: list[Participant],
    acyl_pairs: tuple[tuple[str, str], ...],
) -> bool:
    left_counts = _chebi_counts(left)
    right_counts = _chebi_counts(right)
    if not (
        left_counts[CHEBI_NAD_PLUS] >= 1
        and left_counts[CHEBI_H2O] >= 1
        and right_counts[CHEBI_NICOTINAMIDE] >= 1
        and right_counts[CHEBI_LYSYL_PROTEIN] >= 1
    ):
        return False
    return any(
        left_counts[acyl_protein] >= 1 and right_counts[acyl_adp_ribose] >= 1
        for acyl_protein, acyl_adp_ribose in acyl_pairs
    )


def _has_methylesterase_direction(
    left: list[Participant],
    right: list[Participant],
    methyl_ester_pairs: tuple[tuple[str, str], ...],
) -> bool:
    left_counts = _chebi_counts(left)
    right_counts = _chebi_counts(right)
    if not (
        left_counts[CHEBI_H2O] >= 1
        and right_counts[CHEBI_METHANOL] >= 1
    ):
        return False
    return any(
        left_counts[methyl_ester] >= 1 and right_counts[protein_product] >= 1
        for methyl_ester, protein_product in methyl_ester_pairs
    )


def _has_holocytochrome_c_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_counts = _chebi_counts(left)
    right_counts = _chebi_counts(right)
    return (
        left_counts[CHEBI_HOLOCYTOCHROME_C] >= 1
        and right_counts[CHEBI_CYSTEINYL_PROTEIN] >= 2
        and right_counts[CHEBI_FERROHEME_B] >= 1
    )


def _chebi_counts(participants: list[Participant]) -> Counter[str]:
    counts: Counter[str] = Counter()
    for participant in participants:
        if participant.chebi_id is None:
            continue
        counts[participant.chebi_id] += max(participant.count, 1)
    return counts
