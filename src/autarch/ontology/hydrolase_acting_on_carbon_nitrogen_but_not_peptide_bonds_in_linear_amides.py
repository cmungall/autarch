"""Catalysis of the hydrolysis of any non-peptide carbon-nitrogen bond in a linear amide."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_FAD,
    CHEBI_FADH2,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
)
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.protein_deglycase import ProteinDeglycase

ACETATE_IDS = {"CHEBI:30089", "CHEBI:40480"}


class HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides(Hydrolase):
    """hydrolase acting on carbon-nitrogen but not peptide bonds in linear amides

    Catalysis of the hydrolysis of any non-peptide carbon-nitrogen bond in a linear amide.
    """

    GO_ID = "GO:0016811"
    EC_NUMBER_PREFIX = "3.5.1.-"
    EXCLUDED_CHEBIS = {
        CHEBI_ATP,
        CHEBI_COA,
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
        CHEBI_FAD,
        CHEBI_FADH2,
        CHEBI_O2,
    }
    LINEAR_AMIDE_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[NX3;!R]")
    PEPTIDE_PATTERN = Chem.MolFromSmarts(
        "[N;X3,X4+][C;H1,H2][CX3](=[OX1])[N;X3,X4+][C;H1,H2]"
    )
    FREE_AMINE_PATTERN = Chem.MolFromSmarts("[N;X3,X4+;H1,H2,H3+;!$(N[C,S,P]=O)]")
    CARBOXYL_PATTERN = Chem.MolFromSmarts("[CX3](=[OX1])[O;H1,X1-]")

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for hydrolysis of linear amides."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not linear amide hydrolysis",
            )

        protein_deglycase_result = ProteinDeglycase().check_membership(reaction)
        if protein_deglycase_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Linear amide hydrolase: matched protein deglycase child "
                    f"context; {protein_deglycase_result.explanation}"
                ),
            )

        label_deamidation = self._label_supported_side_chain_deamidation(reaction)
        if label_deamidation is not None:
            return label_deamidation

        chitin_deacetylation = self._label_supported_chitin_deacetylation(reaction)
        if chitin_deacetylation is not None:
            return chitin_deacetylation

        if not any(participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Linear amide hydrolases require water as a reactant",
            )

        if self._has_excluded_cofactor(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Cofactor-driven chemistry indicates a different reaction class",
            )

        left_reactive = [
            participant for participant in reaction.left_participants if participant.chebi_id != CHEBI_H2O
        ]
        right_reactive = reaction.right_participants
        if any(participant.get_mol() is None for participant in left_reactive + right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Missing structural information for substantive participants",
            )

        left_amides = self._pattern_count(left_reactive, self.LINEAR_AMIDE_PATTERN)
        right_amides = self._pattern_count(right_reactive, self.LINEAR_AMIDE_PATTERN)
        if left_amides <= right_amides:
            return ClassificationResult(
                is_member=False,
                explanation="Linear amide count does not decrease across the reaction",
            )

        has_ammonia_product = self._has_ammonia_product(right_reactive)
        left_peptide_count = self._pattern_count(left_reactive, self.PEPTIDE_PATTERN)
        right_peptide_count = self._pattern_count(right_reactive, self.PEPTIDE_PATTERN)
        if (
            left_peptide_count > right_peptide_count
            and right_peptide_count == 0
            and not has_ammonia_product
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Peptide-bond hydrolysis is excluded from the linear-amide subclass",
            )

        if has_ammonia_product:
            return ClassificationResult(
                is_member=True,
                explanation="Linear amide hydrolase: water-dependent amide cleavage with ammonia release",
            )

        reaction_text = self._reaction_text(reaction)
        if "ureidopropanoate" in reaction_text and "malonate" in reaction_text and "urea" in reaction_text:
            return ClassificationResult(
                is_member=True,
                explanation="Linear amide hydrolase: ureido amide cleavage to urea and malonate",
            )

        if (
            "benzyloxycarbonyl" in reaction_text
            and "benzyl alcohol" in reaction_text
            and ("co2" in reaction_text or "carbon dioxide" in reaction_text)
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Linear amide hydrolase: N-benzyloxycarbonyl carbamate hydrolysis",
            )

        left_amines = self._pattern_count(left_reactive, self.FREE_AMINE_PATTERN)
        right_amines = self._pattern_count(right_reactive, self.FREE_AMINE_PATTERN)
        left_carboxyls = self._pattern_count(left_reactive, self.CARBOXYL_PATTERN)
        right_carboxyls = self._pattern_count(right_reactive, self.CARBOXYL_PATTERN)
        if right_amines > left_amines and right_carboxyls > left_carboxyls:
            return ClassificationResult(
                is_member=True,
                explanation="Linear amide hydrolase: deacylation exposes a free amine and carboxylate product",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No linear-amide hydrolysis signature detected",
        )

    @classmethod
    def _reaction_text(cls, reaction: Reaction) -> str:
        """Return lower-cased label and participant names for simple vocabulary fallbacks."""
        parts = [reaction.label or ""]
        parts.extend(participant.name or "" for participant in reaction.all_participants())
        return " ".join(parts).lower()

    @classmethod
    def _label_sides(cls, reaction: Reaction) -> tuple[str, str]:
        """Return lower-cased left and right label sides when the RHEA label is available."""
        label = (reaction.label or "").lower()
        if "=" not in label:
            return "", ""
        left, right = label.split("=", 1)
        return left, right

    @classmethod
    def _label_supported_side_chain_deamidation(cls, reaction: Reaction) -> ClassificationResult | None:
        """Recognize classic glutamine/asparagine deamidation from a reliable RHEA label."""
        left, right = cls._label_sides(reaction)
        if not left or "h2o" not in left:
            return None

        has_ammonia_product = any(term in right for term in ["nh4", "ammonia", "ammonium"])
        glutamine_to_glutamate = (
            any(term in left for term in ["glutaminyl", "glutamine"])
            and any(term in right for term in ["glutamyl", "glutamate"])
        )
        asparagine_to_aspartate = (
            any(term in left for term in ["asparaginyl", "asparagine"])
            and any(term in right for term in ["aspartyl", "aspartate"])
        )

        if has_ammonia_product and (glutamine_to_glutamate or asparagine_to_aspartate):
            return ClassificationResult(
                is_member=True,
                explanation="Linear amide hydrolase: label-supported side-chain deamidation",
            )
        return None

    @classmethod
    def _label_supported_chitin_deacetylation(cls, reaction: Reaction) -> ClassificationResult | None:
        """Recognize chitin N-deacetylation to chitosan plus acetate."""
        left_label, right_label = cls._label_sides(reaction)
        left_text = " ".join(
            [left_label]
            + [participant.name or "" for participant in reaction.left_participants]
        ).lower()
        right_text = " ".join(
            [right_label]
            + [participant.name or "" for participant in reaction.right_participants]
        ).lower()
        if "h2o" not in left_text and not any(
            participant.chebi_id == CHEBI_H2O
            for participant in reaction.left_participants
        ):
            return None
        has_n_acetyl_glucosaminyl_polymer = (
            "n-acetyl" in left_text
            and "glucosaminyl" in left_text
            and ("(n)" in left_text or "polymer" in left_text)
        )
        has_chitosan_product = "chitosan" in right_text
        has_acetate_product = "acetate" in right_text or any(
            participant.chebi_id in ACETATE_IDS
            for participant in reaction.right_participants
        )
        if (
            has_n_acetyl_glucosaminyl_polymer
            and has_chitosan_product
            and has_acetate_product
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Linear amide hydrolase: chitin N-deacetylation to chitosan and acetate",
            )
        return None

    @classmethod
    def _has_ammonia_product(cls, participants: list[Participant]) -> bool:
        """Detect ammonia or ammonium release."""
        for participant in participants:
            if participant.chebi_id in {CHEBI_NH3, CHEBI_NH4}:
                return True
            mol = participant.get_mol()
            if mol is None:
                continue
            carbon_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 6)
            nitrogen_count = sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 7)
            if carbon_count == 0 and nitrogen_count == 1:
                return True
        return False

    @classmethod
    def _pattern_count(cls, participants: list[Participant], pattern: Chem.Mol | None) -> int:
        """Count SMARTS matches across a participant list."""
        if pattern is None:
            return 0
        total = 0
        for participant in participants:
            mol = participant.get_mol()
            if mol is None:
                continue
            total += len(mol.GetSubstructMatches(pattern)) * max(participant.count, 1)
        return total

    @classmethod
    def _has_excluded_cofactor(cls, reaction: Reaction) -> bool:
        """Reject obvious non-hydrolase cofactors."""
        chebis = {
            participant.chebi_id
            for participant in reaction.left_participants + reaction.right_participants
            if participant.chebi_id
        }
        return bool(chebis & cls.EXCLUDED_CHEBIS)
