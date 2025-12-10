"""Summary of key metabolic pathways used for colouring and layout."""

from __future__ import annotations

from typing import Dict, List, Tuple

# Each entry maps a pathway name to (list_of_reaction_codes, is_cycle).
PATHWAYS: Dict[str, Tuple[List[str], bool]] = {
    'Glycolysis': (
        [
            'GLY-01',
            'GLY-02',
            'GLY-03',
            'GLY-04',
            'GLY-05',
            'GLY-06',
            'GLY-07',
            'GLY-08',
            'GLY-09',
            'GLY-10',
        ],
        False,
    ),
    'Gluconeogenesis': (
        [
            'GNG-01',
            'GNG-02',
            'GNG-03',
            'GNG-04',
            'GNG-05',
            'GNG-06',
            'GNG-07',
            'GNG-08',
            'GNG-09',
            'GNG-10',
            'GNG-11',
        ],
        False,
    ),
    'Tricarboxylic acid cycle': (
        [
            'TCA-01',
            'TCA-02',
            'TCA-03',
            'TCA-04',
            'TCA-05',
            'TCA-06',
            'TCA-07',
            'TCA-08',
        ],
        True,
    ),
    'Glyoxylate cycle': (
        [
            'GCA-01',
            'GCA-02',
            'GCA-03',
            'GCA-04',
            'GCA-05',
        ],
        True,
    ),
    'Calvin cycle': (
        [
            'Calvin-stage1',
            'Calvin-stage2',
            'Calvin-stage3',
        ],
        True,
    ),
    'β-oxidation of fatty acids': (
        [
            'FAOX-01',
            'FAOX-02',
            'FAOX-03',
            'FAOX-04',
        ],
        False,
    ),
    'Fatty acid synthesis': (
        [
            'ACC-01',
            'FAS-LOAD-01',
            'FAS-STEP-01',
            'FAS-STEP-02',
            'FAS-STEP-03',
            'FAS-STEP-04',
            'FAS-TERM-01',
        ],
        False,
    ),
    'Urea cycle': (
        [
            'UREA-CYCLE-01',
            'UREA-CYCLE-02',
            'UREA-CYCLE-03',
            'UREA-CYCLE-04',
        ],
        True,
    ),
    'Oxidative phosphorylation': (
        [
            'OXPHOS-01',
            'OXPHOS-02',
            'OXPHOS-03',
            'OXPHOS-04',
            'OXPHOS-05',
        ],
        False,
    ),
}

# Simple colour palette used in the SVG to distinguish pathways.
PATHWAY_COLORS: Dict[str, str] = {
    'Glycolysis': '#d62728',
    'Gluconeogenesis': '#1f77b4',
    'Tricarboxylic acid cycle': '#2ca02c',
    'Glyoxylate cycle': '#ff7f0e',
    'Calvin cycle': '#9467bd',
    'Pentose phosphate pathway (oxidative)': '#8c564b',
    'Pentose phosphate pathway (non-oxidative)': '#e377c2',
    'β-oxidation of fatty acids': '#17becf',
    'Fatty acid synthesis': '#bcbd22',
    'Urea cycle': '#ff9896',
    'Oxidative phosphorylation': '#000000',
}

# Convenience mapping: reaction code -> list of pathway names
REACTION_TO_PATHWAYS: Dict[str, List[str]] = {}
for _pname, (_rxns, _is_cycle) in PATHWAYS.items():
    for _code in _rxns:
        REACTION_TO_PATHWAYS.setdefault(_code, []).append(_pname)
