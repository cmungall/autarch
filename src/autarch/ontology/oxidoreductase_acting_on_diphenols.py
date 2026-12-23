"""Oxidoreductase acting on diphenols and related substances as donors.

EC 1.10: Oxidoreductases acting on diphenols and related substances.

These enzymes use quinol/diphenol substrates as electron donors:
- Laccase: diphenol + O2 → quinone + H2O
- Catechol oxidase: catechol + O2 → o-quinone + H2O
- Quinol oxidase: ubiquinol + O2 → ubiquinone + H2O
- Cytochrome bc1 complex: ubiquinol + cytochrome c
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
)
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.ontology.oxidoreductase_acting_on_diphenols_and_related_substances_as_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnDiphenolsAndRelatedSubstancesAsDonorsOxygenAsAcceptor,
)

# Quinol/quinone pairs (EC 1.10 substrates)
CHEBI_UBIQUINOL = "CHEBI:17976"       # reduced ubiquinone (QH2)
CHEBI_UBIQUINONE = "CHEBI:16389"      # oxidized ubiquinone (Q)
CHEBI_PLASTOQUINOL = "CHEBI:28108"    # reduced plastoquinone (PQH2)
CHEBI_PLASTOQUINONE = "CHEBI:27594"   # oxidized plastoquinone (PQ)
CHEBI_MENAQUINOL = "CHEBI:18151"      # reduced menaquinone
CHEBI_MENAQUINONE = "CHEBI:16374"     # menaquinone (vitamin K2)


class OxidoreductaseActingOnDiphenols(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which a diphenol or related substance acts as a hydrogen or electron donor and reduces a hydrogen or electron acceptor.

    EC 1.10.x.x includes:
    - Laccase: 4 benzenediol + O2 = 4 benzosemiquinone + 2 H2O
    - Catechol oxidase: 2 catechol + O2 = 2 o-quinone + 2 H2O
    - Ubiquinol-cytochrome c reductase (Complex III)
    - Plastoquinol-plastocyanin reductase
    - Ascorbate oxidase

    Examples:
    - ubiquinol + 2 ferricytochrome c = ubiquinone + 2 ferrocytochrome c + 2 H+
    - 2 catechol + O2 = 2 1,2-benzoquinone + 2 H2O
    - 2 L-ascorbate + O2 = 2 dehydroascorbate + 2 H2O
    """

    GO_ID = "GO:0016679"  # oxidoreductase activity, acting on diphenols and related substances as donors
    EC_NUMBER_PREFIX = "1.10.-.-"
    NICOTINAMIDE_OXIDIZED = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
    NICOTINAMIDE_REDUCED = {CHEBI_NADH, CHEBI_NADPH}
    QUINOL_QUINONE_LABEL_PAIRS = (
        ("ubiquinol", "ubiquinone"),
        ("plastoquinol", "plastoquinone"),
        ("menaquinol", "menaquinone"),
    )
    QUINOL_QUINONE_CHEBI_PAIRS = (
        (CHEBI_UBIQUINOL, CHEBI_UBIQUINONE),
        (CHEBI_PLASTOQUINOL, CHEBI_PLASTOQUINONE),
        (CHEBI_MENAQUINOL, CHEBI_MENAQUINONE),
    )
    QUINOL_ACCEPTOR_LABELS = ("cytochrome", "plastocyanin")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an oxidoreductase acting on diphenols.

        Strategy:
        1. Must be an oxidoreductase (parent class check)
        2. Delegate oxygen-acceptor diphenol chemistry to the EC 1.10.3 child.
        3. Keep narrow non-oxygen branches for labeled acenaphthene diol/dione
           and quinol/cytochrome or plastocyanin electron-transfer pairs.
        """
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not diphenol oxidoreductase",
            )

        oxygen_acceptor = (
            OxidoreductaseActingOnDiphenolsAndRelatedSubstancesAsDonorsOxygenAsAcceptor()
            .check_membership_impl(reaction)
        )
        if oxygen_acceptor.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"Diphenol oxidoreductase: {oxygen_acceptor.explanation}",
            )

        if self._has_acenaphthene_diol_dehydrogenation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Diphenol oxidoreductase: acenaphthene diol oxidized to dione with NAD(P)+ acceptor",
            )

        if self._has_quinol_acceptor_branch(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Diphenol oxidoreductase: quinol donor paired with cytochrome/plastocyanin acceptor",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No diphenol/quinol donor species detected"
        )

    def _has_acenaphthene_diol_dehydrogenation(self, reaction: Reaction) -> bool:
        return self._has_acenaphthene_diol_direction(
            reaction.left_participants,
            reaction.right_participants,
        ) or self._has_acenaphthene_diol_direction(
            reaction.right_participants,
            reaction.left_participants,
        )

    def _has_acenaphthene_diol_direction(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
    ) -> bool:
        if not any(participant.chebi_id in self.NICOTINAMIDE_OXIDIZED for participant in donor_side):
            return False
        if not any(participant.chebi_id in self.NICOTINAMIDE_REDUCED for participant in product_side):
            return False

        donor_text = self._participants_text(donor_side)
        product_text = self._participants_text(product_side)
        return (
            "acenaphthene" in donor_text
            and "diol" in donor_text
            and ("acenaphthene" in product_text or "acenaphtho" in product_text)
            and ("dione" in product_text or "quinone" in product_text)
        )

    def _has_quinol_acceptor_branch(self, reaction: Reaction) -> bool:
        label_lower = reaction.label.lower() if reaction.label else ""
        if not any(marker in label_lower for marker in self.QUINOL_ACCEPTOR_LABELS):
            return False
        return self._has_quinol_direction(
            reaction.left_participants,
            reaction.right_participants,
        ) or self._has_quinol_direction(
            reaction.right_participants,
            reaction.left_participants,
        )

    def _has_quinol_direction(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
    ) -> bool:
        donor_text = self._participants_text(donor_side)
        product_text = self._participants_text(product_side)
        for reduced, oxidized in self.QUINOL_QUINONE_CHEBI_PAIRS:
            if self._has_chebi(donor_side, reduced) and self._has_chebi(product_side, oxidized):
                return True
        for reduced_label, oxidized_label in self.QUINOL_QUINONE_LABEL_PAIRS:
            if reduced_label in donor_text and oxidized_label in product_text:
                return True
        return False

    @staticmethod
    def _has_chebi(participants: list[Participant], chebi_id: str) -> bool:
        return any(participant.chebi_id == chebi_id for participant in participants)

    @staticmethod
    def _participants_text(participants: list[Participant]) -> str:
        return " ".join(participant.name or "" for participant in participants).lower()
