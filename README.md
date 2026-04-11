# BioNet

An interactive biochemical reaction network for visualizing metabolism across organelles and exploring molecule-to-molecule connections.

Code available at: https://github.com/Lucien57/BioNet

## Overview

BioNet organizes metabolic knowledge as a graph:

- **Node** = a molecule in a specific organelle or cellular venue
- **Edge** = a biochemical reaction or a transport process

This design allows the same molecule in different compartments to be treated as different graph entities, which is important because reactions depend strongly on cellular context.

The project generates interactive HTML pages for **animal** and **plant** metabolic networks and supports pathway highlighting, reaction filtering, regulator/currency queries, and graph-based path search.

## Main Features

- Interactive metabolic network visualization in the browser
- Separate organism-specific networks for animals and plants
- **Detail mode** for inspecting molecule participation and reaction metadata
- Reaction filtering by **importance score**
- Pathway highlighting for major metabolic pathways
- Organelle-specific filtering
- Query support for currency molecules such as ATP, NADH, NADPH, GTP, and FAD-related reactions
- Query support for allosteric and hormonal regulators
- Shortest-path style search between a start molecule and an end molecule using BFS

## Project Structure

```text
BioNet/
├── build_network.py              # Generate interactive HTML networks
├── nodes.py                      # Build nodes and edges from the reaction datasets
├── search.py                     # BFS-based path search on the reaction graph
├── importance_score.py           # Assign reaction importance scores
├── pathway.py                    # Pathway definitions and reaction-to-pathway mapping
├── demo.py                       # Small example for adding reactions
├── animals-layout.json           # Saved node layout for animal network
├── plants-layout.json            # Saved node layout for plant network
├── figure_overlays.json          # Positions of background organelle figures
├── dataset/
│   ├── dataset_ch14_aligned_currency.py
│   ├── dataset_ch16_aligned_currency.py
│   ├── dataset_ch17_aligned_currency.py
│   ├── dataset_ch18_aligned_currency.py
│   ├── dataset_ch19_aligned_currency.py
│   ├── dataset_ch20_aligned_currency.py
│   ├── dataset_ch21_aligned_currency.py
│   ├── dataset_ch22_aligned_currency.py
│   └── all_reactions_examples.py
├── figure/
│   ├── Cell.png
│   ├── Mito.png
│   ├── ER.png
│   ├── Plant.png
│   ├── Chloro.png
│   └── Glyo.png
└── networks/
    ├── network_animals.html
    └── network_plants.html
