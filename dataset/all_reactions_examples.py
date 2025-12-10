"""
Example metabolic reaction dictionary for the project.

This file defines:
- All_Reactions: a dictionary of representative metabolic reactions
- Groups: optional grouping of related reactions
"""

All_Reactions: dict[str, dict] = {}

# 5.1 Hexokinase (GLY-01, Glycolysis)
All_Reactions["GLY-01"] = {
    "name": "Hexokinase reaction",
    "enzyme": "hexokinase",
    "organisms": ["mammal (human; liver; muscle)"],
    "venues": ["cytosol"],
    "reactants": ["glucose"],
    "products": ["glucose 6-phosphate"],
    "allosteric_activators": [],
    "allosteric_inhibitors": ["glucose 6-phosphate"],
    "hormonal_activators": ["insulin"],
    "hormonal_inhibitors": [],
    "cofactors": ["Mg2+"],
    "consumption": [
        {"NAD+": 0, "NADP+": 0, "FAD": 0, "ATP": 1, "GTP": 0}
    ],
    "reversibility": "irreversible",
    "pathways": ["Glycolysis"],
    "commitment": "Rate-limiting (tissue-dependent); not the committed step",
    "proton_movements": 0,
    "remarks": (
        "First priming phosphorylation of glucose; product feedback inhibits "
        "hexokinase, especially in muscle."
    ),
}

# 5.2 PFK-1 (GLY-03, committed step of glycolysis)
All_Reactions["GLY-03"] = {
    "name": "Phosphofructokinase-1 reaction",
    "enzyme": "phosphofructokinase-1 (PFK-1)",
    "organisms": ["mammal (human; liver; muscle)"],
    "venues": ["cytosol"],
    "reactants": ["fructose 6-phosphate"],
    "products": ["fructose 1,6-bisphosphate"],
    "allosteric_activators": ["AMP", "fructose 2,6-bisphosphate"],
    "allosteric_inhibitors": ["ATP", "citrate"],
    "hormonal_activators": ["insulin"],
    "hormonal_inhibitors": ["glucagon"],
    "cofactors": ["Mg2+"],
    "consumption": [
        {"NAD+": 0, "NADP+": 0, "FAD": 0, "ATP": 1, "GTP": 0}
    ],
    "reversibility": "irreversible",
    "pathways": ["Glycolysis"],
    "commitment": "Committed step; Rate-limiting step (Glycolysis)",
    "proton_movements": 0,
    "remarks": (
        "Major control point of glycolysis; integrates energy status (ATP/AMP) and "
        "hormonal control via fructose 2,6-bisphosphate."
    ),
}

# 5.3 Citrate synthase (TCA-01)
All_Reactions["TCA-01"] = {
    "name": "Citrate synthase reaction",
    "enzyme": "citrate synthase",
    "organisms": ["mammal (human; liver; muscle)"],
    "venues": ["mitochondrial matrix"],
    "reactants": ["oxaloacetate", "acetyl-CoA", "H2O"],
    "products": ["citrate", "CoA-SH"],
    "allosteric_activators": [],
    "allosteric_inhibitors": ["NADH", "succinyl-CoA"],
    "hormonal_activators": [],
    "hormonal_inhibitors": [],
    "cofactors": [],
    "consumption": [
        {"NAD+": 0, "NADP+": 0, "FAD": 0, "ATP": 0, "GTP": 0}
    ],
    "reversibility": "irreversible",
    "pathways": ["Tricarboxylic acid cycle"],
    "commitment": "None (but important entry step of acetyl-CoA into TCA)",
    "proton_movements": 0,
    "remarks": (
        "Condensation of acetyl-CoA with oxaloacetate; inhibited when energy charge "
        "is high via NADH and succinyl-CoA."
    ),
}

# 5.4 Acyl-CoA dehydrogenase (FAOX-01, β-oxidation)
All_Reactions["FAOX-01"] = {
    "name": "Acyl-CoA dehydrogenase reaction",
    "enzyme": "acyl-CoA dehydrogenase",
    "organisms": ["mammal (human; liver; muscle)"],
    "venues": ["mitochondrial matrix"],
    "reactants": ["acyl-CoA"],
    "products": ["trans-Δ2-enoyl-CoA"],
    "allosteric_activators": [],
    "allosteric_inhibitors": [],
    "hormonal_activators": [],
    "hormonal_inhibitors": [],
    "cofactors": [],
    "consumption": [
        {"NAD+": 0, "NADP+": 0, "FAD": 1, "ATP": 0, "GTP": 0}
    ],
    "reversibility": "reversible",
    "pathways": ["β-oxidation of fatty acids"],
    "commitment": "None (early step in β-oxidation spiral)",
    "proton_movements": 0,
    "remarks": (
        "First dehydrogenation step of each β-oxidation cycle; electrons transferred "
        "to electron transfer flavoprotein and then to the ETC."
    ),
}

# 5.5 Overall oxidative PPP reaction (PPP-ox-01)
All_Reactions["PPP-ox-01"] = {
    "name": "Oxidative phase of pentose phosphate pathway (overall)",
    "enzyme": "glucose 6-phosphate dehydrogenase and associated enzymes",
    "organisms": ["mammal (human; liver)"],
    "venues": ["cytosol"],
    "reactants": ["glucose 6-phosphate", "H2O"],
    "products": ["ribulose 5-phosphate", "CO2"],
    "allosteric_activators": [],
    "allosteric_inhibitors": ["NADPH"],
    "hormonal_activators": ["insulin"],
    "hormonal_inhibitors": [],
    "cofactors": [],
    "consumption": [
        {"NAD+": 0, "NADP+": 2, "FAD": 0, "ATP": 0, "GTP": 0}
    ],
    "reversibility": "irreversible",
    "pathways": ["Pentose phosphate pathway"],
    "commitment": "Rate-limiting step for PPP NADPH production",
    "proton_movements": 0,
    "remarks": (
        "Oxidative PPP summarized as: glucose 6-phosphate + 2 NADP+ + H2O → "
        "ribulose 5-phosphate + 2 NADPH + 2 H+ + CO2. Supplies NADPH for "
        "reductive biosynthesis and ribose 5-phosphate for nucleotide synthesis."
    ),
}

# 5.6 Glutamate dehydrogenase with NADH/NADPH flexibility (GLU-SYN-00)
All_Reactions["GLU-SYN-00"] = {
    "name": "Glutamate dehydrogenase (overall)",
    "enzyme": "glutamate dehydrogenase",
    "organisms": ["universal (bacteria; plant; mammal)"],
    "venues": ["mitochondrial matrix"],
    "reactants": ["α-ketoglutarate", "NH4+", "H+"],
    "products": ["glutamate"],
    "allosteric_activators": [],
    "allosteric_inhibitors": [],
    "hormonal_activators": [],
    "hormonal_inhibitors": [],
    "cofactors": [],
    "consumption": [
        {"NAD+": 1, "NADP+": 0, "FAD": 0, "ATP": 0, "GTP": 0},
        {"NAD+": 0, "NADP+": 1, "FAD": 0, "ATP": 0, "GTP": 0},
    ],
    "reversibility": "reversible",
    "pathways": [
        "Amino acid catabolism – glutamate",
        "Amino acid biosynthesis – glutamate",
    ],
    "commitment": "None",
    "proton_movements": 0,
    "remarks": (
        "Overall view: α-ketoglutarate + NH4+ + reductant → glutamate. "
        "Some isoforms/organisms use NADH, others use NADPH; both cofactor "
        "patterns are listed as variants in 'consumption'."
    ),
}

# 6. PDH example of grouping overall vs subreactions (only overall reaction here)
All_Reactions["PDH-00"] = {
    "name": "Pyruvate dehydrogenase (overall)",
    "enzyme": "pyruvate dehydrogenase complex (PDH)",
    "organisms": ["mammal (human; liver; muscle)"],
    "venues": ["mitochondrial matrix"],
    "reactants": ["pyruvate", "CoA-SH"],
    "products": ["acetyl-CoA", "CO2"],
    "allosteric_activators": ["ADP", "pyruvate"],
    "allosteric_inhibitors": ["ATP", "NADH", "acetyl-CoA"],
    "hormonal_activators": ["insulin (via dephosphorylation in liver)"],
    "hormonal_inhibitors": [],
    "cofactors": [
        "thiamine pyrophosphate (TPP)",
        "lipoamide",
        "FAD",
        "Mg2+",
        "NAD+",
    ],
    "consumption": [
        {"NAD+": 1, "NADP+": 0, "FAD": 0, "ATP": 0, "GTP": 0}
    ],
    "reversibility": "irreversible",
    "pathways": ["Pyruvate oxidation", "Tricarboxylic acid cycle"],
    "commitment": "Committed step for carbon entry into TCA via acetyl-CoA",
    "proton_movements": 0,
    "remarks": (
        "Overall PDH reaction; substeps can be split into PDH-01, PDH-02, PDH-03 "
        "if desired."
    ),
}

# Optional groups dictionary illustrating how to group related reactions
Groups: dict[str, list[str]] = {
    "Glycolysis": ["GLY-01", "GLY-03"],
    "TCA_cycle": ["TCA-01"],
    "Beta_oxidation": ["FAOX-01"],
    "Pentose_phosphate_pathway": ["PPP-ox-01"],
    "Glutamate_dehydrogenase": ["GLU-SYN-00"],
    "PDH_complex": ["PDH-00"],  # could include PDH-01, -02, -03 later
}

