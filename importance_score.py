
"""Assign a coarse importance score (0, 1, or 2) to every reaction.

The goal of this module is *not* to be perfectly biochemical, but to give a
simple, configurable notion of "importance" that can be used to thin the
reaction network:

    score = 2  → core steps of major textbook pathways
    score = 1  → side branches that directly connect into those cores
    score = 0  → more peripheral / fine‑detail steps

Usage
-----
Typical usage from ``build_network.py`` or other scripts::

    from importance_score import IMPORTANCE_SCORES, get_reaction_importance

    if IMPORTANCE_SCORES[reaction_code] >= min_score:
        # keep this reaction in the graph

The scoring currently focuses on central carbon metabolism (Ch14, Ch16, Ch20)
but is computed for **all** reactions discovered by ``nodes.ReactionRepository``.
You can extend or tweak the behaviour by editing the constant sets at the top
of this file (``FORCE_SCORE_2``, ``MANUAL_OVERRIDES``, etc.).
"""

from __future__ import annotations

from collections import defaultdict
from typing import DefaultDict, Dict, Iterable, Mapping, MutableMapping, Set

from nodes import get_reaction_repository
from pathway import REACTION_TO_PATHWAYS


# ---------------------------------------------------------------------------
# Configuration / small knowledge base
# ---------------------------------------------------------------------------

# Metabolites that appear everywhere and should not by themselves make a
# reaction "central".
CURRENCY_METABOLITES: Set[str] = {
    "ATP", "ADP", "AMP",
    "Pi", "PPi",
    "H+", "H2O", "water",
    "CO2", "O2",
    "NAD+", "NADH", "NADP+", "NADPH",
    "FAD", "FADH2",
    "GTP", "GDP",
}

# Reactions that should *always* be treated as highly important (score = 2),
# even if they are not part of the narrowed PATHWAYS mapping.
FORCE_SCORE_2: Set[str] = {
    "PDH-00",        # Pyruvate dehydrogenase overall reaction
}

# Side‑pathway labels (from the dataset "pathways" field) that are *branches*
# off central carbohydrate metabolism. Reactions in these pathways can be
# promoted to score = 1 when they directly touch core metabolites.
CARB_BRANCH_PATHS: Set[str] = {
    "Glycogen breakdown",
    "Glycogen synthesis",
    "Sucrose synthesis",
    "Ethanol fermentation",
    "Pentose phosphate pathway",
    "glycolate pathway",              # photorespiration branch
    "Rubisco's oxygenase activity",   # photorespiration branch
}

# Hard overrides for specific reactions where we want a known score,
# independent of the generic heuristics.
MANUAL_OVERRIDES: Dict[str, int] = {
    # Examples explicitly requested:
    "PDH-00": 2,                      # 2-scored reaction outside narrowed TCA
    "CHOL-07": 0,                     # Squalene epoxidation → 2,3-oxidosqualene
    "PUR-10": 1,                      # IMP cyclohydrolase reaction

    # Bridges that should at least show up at score >= 1:
    "Pyruvate carboxylation": 1,      # anaplerotic / gluconeogenic bridge (Ch16)
    "Lactic acid fermentation": 1,    # pyruvate ↔ lactate central branch
}


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

def _extract_molecules(payload: Mapping[str, object]) -> Set[str]:
    """Return reactants+products, excluding currency metabolites."""
    molecules: Set[str] = set()
    for field in ("reactants", "products"):
        value = payload.get(field)
        if isinstance(value, Iterable) and not isinstance(value, (str, bytes)):
            for m in value:
                if isinstance(m, str) and m not in CURRENCY_METABOLITES:
                    molecules.add(m)
    return molecules


def _build_importance_scores() -> Dict[str, int]:
    """Compute importance scores for every reaction in the repository."""
    repo = get_reaction_repository()
    reactions: MutableMapping[str, dict] = repo.reactions

    # ------------------------------------------------------------------
    # 1. Initial scores: 2 for narrowed core pathways + forced 2s
    # ------------------------------------------------------------------
    scores: Dict[str, int] = {}
    for code in reactions:
        score = 0
        if code in REACTION_TO_PATHWAYS:
            score = 2
        if code in FORCE_SCORE_2:
            score = 2
        scores[code] = score

    # ------------------------------------------------------------------
    # 2. Identify "central" molecules used by score‑2 reactions
    # ------------------------------------------------------------------
    central_molecules: Set[str] = set()
    for code, score in scores.items():
        if score == 2:
            payload = reactions.get(code)
            if payload:
                central_molecules |= _extract_molecules(payload)

    def uses_central_molecule(payload: Mapping[str, object]) -> bool:
        return bool(_extract_molecules(payload) & central_molecules)

    # Map dataset-level pathways → reactions
    reactions_by_dataset_pathway: DefaultDict[str, Set[str]] = defaultdict(set)
    for code, payload in reactions.items():
        path_list = payload.get("pathways") or []
        if isinstance(path_list, str):
            path_list = [path_list]
        if isinstance(path_list, Iterable):
            for p in path_list:
                if isinstance(p, str):
                    reactions_by_dataset_pathway[p].add(code)

    # ------------------------------------------------------------------
    # 3. Promote carbohydrate side-branches that directly touch cores
    # ------------------------------------------------------------------
    for code, payload in reactions.items():
        if scores[code] == 2:
            continue  # already maximally important

        path_list = payload.get("pathways") or []
        if isinstance(path_list, str):
            path_list = [path_list]
        commitment = str(payload.get("commitment") or "").lower()

        # Lowercased for substring checks.
        path_names_lower = [p.lower() for p in path_list if isinstance(p, str)]

        is_ppp = any("pentose phosphate pathway" in p for p in path_names_lower)
        is_carb_branch = (
            any(p in CARB_BRANCH_PATHS for p in path_list)
            or code == "Lactic acid fermentation"
        )

        # Oxidative PPP overall step: rate‑limiting NADPH source.
        if (
            is_ppp
            and "rate-limiting" in commitment
            and uses_central_molecule(payload)
        ):
            scores[code] = 2
        # Generic carbohydrate branches that touch core metabolites
        elif uses_central_molecule(payload) and (is_carb_branch or is_ppp):
            scores[code] = max(scores[code], 1)

    # ------------------------------------------------------------------
    # 4. Propagate score = 1 within the same carbohydrate side-pathway
    # ------------------------------------------------------------------
    for p_name in CARB_BRANCH_PATHS:
        codes = reactions_by_dataset_pathway.get(p_name, set())
        if not codes:
            continue
        if any(scores[c] >= 1 for c in codes):
            for c in codes:
                scores[c] = max(scores[c], 1)

    # ------------------------------------------------------------------
    # 5. Apply manual overrides (last, so they always win)
    # ------------------------------------------------------------------
    for code, forced in MANUAL_OVERRIDES.items():
        if code in reactions:
            scores[code] = forced

    return scores


# Build the global lookup on import so other modules can just import and use it.
IMPORTANCE_SCORES: Dict[str, int] = _build_importance_scores()


# ---------------------------------------------------------------------------
# Public helper functions
# ---------------------------------------------------------------------------

def get_reaction_importance(reaction_code: str) -> int:
    """Return the importance score (0, 1, or 2) for a given reaction code."""
    return IMPORTANCE_SCORES.get(reaction_code, 0)


def filter_reactions_by_score(
    reaction_codes: Iterable[str], min_score: int
) -> list[str]:
    """Return only those reaction codes whose importance >= ``min_score``.

    This is handy for quickly thinning a reaction list before building a graph:

        visible_reactions = filter_reactions_by_score(all_codes, min_score=1)
    """
    return [code for code in reaction_codes if get_reaction_importance(code) >= min_score]
