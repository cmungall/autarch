"""Hydrolase acting on halide bonds (GO:0016824, EC 3.8.-.-).

Catalysis of the hydrolysis of any halide bond, i.e. C-halogen bonds.
These are dehalogenase reactions where a halogen substituent (F, Cl, Br, I)
is removed from a substrate via hydrolysis, releasing a halide ion.
"""

import re

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.hydrolase_acting_on_halide_bonds_in_c_halide_compounds import (
    HydrolaseActingOnHalideBondsInCHalideCompounds,
)
from autarch.ontology.reaction_diff import ReactionDiff


# ChEBI IDs for halide ions
HALIDE_CHEBI_IDS = {
    "CHEBI:17996",  # chloride
    "CHEBI:17051",  # fluoride
    "CHEBI:24061",  # fluoride
    "CHEBI:15858",  # bromide
    "CHEBI:29227",  # bromide
    "CHEBI:16382",  # iodide
    "CHEBI:16788",  # iodide
}

HALIDE_ATOMIC_NUMS_BY_CHEBI = {
    "CHEBI:17051": 9,
    "CHEBI:24061": 9,
    "CHEBI:17996": 17,
    "CHEBI:15858": 35,
    "CHEBI:29227": 35,
    "CHEBI:16382": 53,
    "CHEBI:16788": 53,
}
HALIDE_ATOMIC_NUMS_BY_NAME = {
    "fluoride": 9,
    "chloride": 17,
    "bromide": 35,
    "iodide": 53,
}

# Halogen element symbols
HALOGEN_ELEMENTS = {"F", "Cl", "Br", "I"}
PHOSPHORUS_HALIDE_PATTERN = Chem.MolFromSmarts("[P][F,Cl,Br,I]")

# Name patterns indicating halide bond hydrolysis
HALIDE_NAME_PATTERNS = [
    "dehalogenase",
    "chloro",
    "bromo",
    "fluoro",
    "iodo",
    "halide",
    "halogenase",  # some reverse reactions named this way
    "dechlorin",
    "debrom",
    "defluorin",
    "deiodin",
]


class HydrolaseActingOnHalideBonds(Hydrolase):
    """Catalysis of the hydrolysis of any halide bond.

    Dehalogenases cleave C-X bonds (where X is F, Cl, Br, or I)
    using water, releasing a halide ion as product.

    Examples include:
    - Haloalkane dehalogenases
    - Haloacetate dehalogenases
    - Atrazine chlorohydrolase
    """

    GO_ID = "GO:0016824"  # hydrolase activity, acting on halide bonds
    EC_NUMBER_PREFIX = "3.8.-.-"  # EC prefix for halide bond hydrolases

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is hydrolysis of a halide bond.

        Strategy:
        1. Must show water-driven chemistry or a supported halide-hydrolysis child
        2. Check for halide ions in products (Cl-, Br-, F-, I-)
        3. Check for halogen-bearing reactants, including P-halide substrates
        4. Check reaction/participant names for dehalogenase patterns
        """
        c_halide_result = (
            HydrolaseActingOnHalideBondsInCHalideCompounds().check_membership_impl(
                reaction
            )
        )
        if c_halide_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"Halide bond hydrolysis via C-halide child: {c_halide_result.explanation}",
            )

        if self._has_phosphorus_halide_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Halide bond hydrolysis: phosphorus-halide bond hydrolyzed with halide release",
            )

        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a hydrolase reaction: {parent_result.explanation}",
            )

        # Check for halide ion products by ChEBI ID
        has_halide_product = self._has_halide_product(reaction.right_participants)

        # Check for halogen elements in reactants
        diff = ReactionDiff(reaction)
        has_halogen_in_reactants = bool(HALOGEN_ELEMENTS & diff.reactant_elements)

        # Check names for dehalogenase patterns
        has_halide_name = False
        all_names = []
        for p in reaction.left_participants + reaction.right_participants:
            if p.name:
                all_names.append(p.name.lower())

        for name in all_names:
            for pattern in HALIDE_NAME_PATTERNS:
                if re.search(pattern, name):
                    has_halide_name = True
                    break
            if has_halide_name:
                break

        # Positive if we have structural evidence (halide product + halogen reactant)
        # or strong name-based evidence
        if has_halide_product and has_halogen_in_reactants:
            return ClassificationResult(
                is_member=True,
                explanation="Halide bond hydrolysis: halogen in reactant, halide ion in product",
            )

        if has_halide_name and has_halide_product:
            return ClassificationResult(
                is_member=True,
                explanation="Halide bond hydrolysis: dehalogenase-related name pattern",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No evidence of halide bond hydrolysis",
        )

    @classmethod
    def _has_phosphorus_halide_hydrolysis(cls, reaction: Reaction) -> bool:
        if not cls._has_water_reactant(reaction.left_participants):
            return False

        halide_products = cls._halide_product_atomic_nums(reaction.right_participants)
        if not halide_products:
            return False

        p_halides = set()
        for participant in reaction.left_participants:
            mol = participant.get_mol()
            if mol is None or PHOSPHORUS_HALIDE_PATTERN is None:
                continue
            for phosphorus_idx, halogen_idx in mol.GetSubstructMatches(
                PHOSPHORUS_HALIDE_PATTERN
            ):
                phosphorus = mol.GetAtomWithIdx(phosphorus_idx)
                halogen = mol.GetAtomWithIdx(halogen_idx)
                if phosphorus.GetAtomicNum() == 15 and halogen.GetAtomicNum() in {
                    9,
                    17,
                    35,
                    53,
                }:
                    p_halides.add(halogen.GetAtomicNum())

        return bool(p_halides & halide_products)

    @staticmethod
    def _has_water_reactant(participants: list[Participant]) -> bool:
        return any(
            participant.chebi_id == CHEBI_H2O
            or participant.smiles in {"O", "[H]O[H]", "[OH2]", "O([H])[H]"}
            for participant in participants
        )

    @classmethod
    def _has_halide_product(cls, participants: list[Participant]) -> bool:
        return bool(cls._halide_product_atomic_nums(participants))

    @staticmethod
    def _halide_product_atomic_nums(participants: list[Participant]) -> set[int]:
        halides: set[int] = set()
        for participant in participants:
            if participant.chebi_id in HALIDE_ATOMIC_NUMS_BY_CHEBI:
                halides.add(HALIDE_ATOMIC_NUMS_BY_CHEBI[participant.chebi_id])
                continue
            name = (participant.name or "").lower()
            if name in HALIDE_ATOMIC_NUMS_BY_NAME:
                halides.add(HALIDE_ATOMIC_NUMS_BY_NAME[name])
        return halides
