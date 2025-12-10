"""Generate interactive SVG reaction networks per organism."""

from __future__ import annotations

import base64
import html
import json
import math
import mimetypes
import re
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path
from typing import DefaultDict, Dict, List, Set, Tuple

from nodes import get_reaction_repository
from importance_score import get_reaction_importance
from pathway import PATHWAYS, PATHWAY_COLORS, REACTION_TO_PATHWAYS
from search import build_search_graph

CANVAS_WIDTH = 2200
CANVAS_HEIGHT = 1600
GLOBAL_MARGIN = 60
IGNORED_MOLECULES = {
    "h2o",
    "h+",
    "nh4",
    "nh4+",
    "pi",
    "atp",
}
ANIMAL_ALLOWED_VENUES = {"Cytosol", "Mitochondrial Matrix", "Endoplasmic Reticulum"}
INNER_MITO_MEMBRANE = "Inner Mitochondrial Membrane"
NODE_SPARSENESS_FACTOR = 1.35
IMAGE_OVERLAY_CONFIG_PATH = Path("figure_overlays.json")
BASE_DIR = Path(__file__).resolve().parent

LIFE_MODE_RULES: list[tuple[str, tuple[str, ...]]] = [
    ("Animals", ("mammal", "human", "animal", "vertebrate", "invertebrate")),
    ("Plants", ("plant", "photosynth", "chloroplast", "thylakoid", "algae")),
    ("Bacteria", ("bacter", "prokaryote", "cyanobacteria")),
    ("Fungi & Yeast", ("yeast", "fungi", "fungus")),
    ("Microorganisms", ("microorganism", "microbe")),
    ("Universal", ("universal", "all organisms", "general")),
]

VENUE_RULES: list[tuple[str, tuple[str, ...]]] = [
    ("Cytosol", ("cytosol", "cytoplasm")),
    ("Mitochondrial Matrix", ("mitochondrial matrix",)),
    ("Inner Mitochondrial Membrane", ("inner mitochondrial membrane",)),
    ("Outer Mitochondrial Membrane", ("outer mitochondrial membrane",)),
    ("Chloroplast Stroma", ("chloroplast stroma",)),
    ("Thylakoid Membrane", ("thylakoid membrane",)),
    ("Endoplasmic Reticulum", ("endoplasmic reticulum", "er membrane", "er lumen")),
    ("Golgi Apparatus", ("golgi",)),
    ("Peroxisome", ("peroxisome",)),
    ("Glyoxysome", ("glyoxysome",)),
    ("Nuclear Envelope", ("nuclear membrane",)),
    ("Lipid Droplet Surface", ("lipid droplet",)),
    ("Plasma Membrane", ("plasma membrane",)),
    ("Capillary Interface", ("capillary",)),
    ("Intestinal Lumen", ("intestinal lumen",)),
    ("Intestinal ER/Cytosol", ("intestinal epithelial cell",)),
    ("Extracellular", ("blood plasma", "lumenal side")),
]

_IMAGE_OVERLAY_CACHE: Dict[str, List[dict]] | None = None


def _as_string_list(value: object) -> list[str]:
    if isinstance(value, str):
        return [value]
    if isinstance(value, Iterable):
        result: list[str] = []
        for item in value:
            if isinstance(item, str):
                result.append(item)
        return result
    return []


def _slugify(label: str) -> str:
    slug = re.sub(r"[^a-z0-9]+", "-", label.lower()).strip("-")
    return slug or "network"


def _should_hide_molecule(name: str) -> bool:
    return name.strip().lower() in IGNORED_MOLECULES


def _classify_life_modes(label: str) -> Set[str]:
    lower = label.lower()
    matched: Set[str] = set()
    for category, keywords in LIFE_MODE_RULES:
        if any(keyword in lower for keyword in keywords):
            matched.add(category)
    if not matched:
        matched.add("General")
    return matched


def _classify_venue(label: str | None) -> str:
    """Group raw venue strings into a small set of organelle/compartment boxes."""
    if not label:
        return "Other"

    lower = label.lower()
    for category, keywords in VENUE_RULES:
        if any(keyword in lower for keyword in keywords):
            return category

    # Fallback: if we don't recognize it, keep it under a generic box
    return "Other"


def _load_image_overlays() -> Dict[str, List[dict]]:
    """Load optional overlay image configuration."""
    global _IMAGE_OVERLAY_CACHE
    if _IMAGE_OVERLAY_CACHE is not None:
        return _IMAGE_OVERLAY_CACHE

    overlays: Dict[str, List[dict]] = {}
    path = IMAGE_OVERLAY_CONFIG_PATH
    if path.exists():
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except Exception as error:  # pragma: no cover - defensive logging
            print(f"Warning: unable to read {path}: {error}")
        else:
            if isinstance(payload, dict):
                for raw_mode, entries in payload.items():
                    if not isinstance(raw_mode, str) or not isinstance(entries, list):
                        continue
                    clean_entries: List[dict] = []
                    for entry in entries:
                        if isinstance(entry, dict) and entry.get("src"):
                            clean_entries.append(entry)
                    if clean_entries:
                        overlays[raw_mode] = clean_entries
    _IMAGE_OVERLAY_CACHE = overlays
    return overlays


def _get_image_overlays_for_mode(life_mode: str) -> List[dict]:
    overlays = _load_image_overlays()
    return overlays.get(life_mode, [])


def _build_data_uri(path: Path) -> str | None:
    try:
        payload = path.read_bytes()
    except OSError as error:  # pragma: no cover - defensive logging
        print(f"Warning: unable to read overlay image {path}: {error}")
        return None
    mime_type, _ = mimetypes.guess_type(path.name)
    if not mime_type:
        mime_type = "application/octet-stream"
    encoded = base64.b64encode(payload).decode("ascii")
    return f"data:{mime_type};base64,{encoded}"


def _resolve_overlay_src_value(raw_src: object) -> str | None:
    if not isinstance(raw_src, str):
        return None
    src = raw_src.strip()
    if not src:
        return None
    lower = src.lower()
    if lower.startswith(("http://", "https://", "data:", "filesystem:")) or src.startswith("/"):
        return src
    candidate = Path(src)
    search_paths: list[Path] = []
    if candidate.is_absolute():
        search_paths.append(candidate)
    else:
        search_paths.append((IMAGE_OVERLAY_CONFIG_PATH.parent / candidate).resolve())
        search_paths.append((BASE_DIR / candidate).resolve())
    for option in search_paths:
        if option.exists():
            data_uri = _build_data_uri(option)
            if data_uri:
                return data_uri
    print(f"Warning: overlay image not found for '{src}', leaving value unchanged.")
    return src


def _format_overlay_dimension(value: object) -> str | None:
    if isinstance(value, (int, float)):
        return f"{value}px"
    if isinstance(value, str) and value.strip():
        return value
    return None


def _render_overlay_images(entries: List[dict]) -> str:
    snippets: list[str] = []
    for record in entries:
        if not isinstance(record, dict):
            continue
        src = _resolve_overlay_src_value(record.get("src"))
        if not src:
            continue
        horizontal_set = False
        vertical_set = False
        style_bits: list[str] = []
        for attr in ("left", "right"):
            css_value = _format_overlay_dimension(record.get(attr))
            if css_value:
                style_bits.append(f"{attr}: {css_value};")
                horizontal_set = True
        for attr in ("top", "bottom"):
            css_value = _format_overlay_dimension(record.get(attr))
            if css_value:
                style_bits.append(f"{attr}: {css_value};")
                vertical_set = True
        for attr in ("width", "height"):
            css_value = _format_overlay_dimension(record.get(attr))
            if css_value:
                style_bits.append(f"{attr}: {css_value};")
        if not vertical_set:
            style_bits.append("bottom: 0;")
        if not horizontal_set:
            style_bits.append("left: 0;")
        opacity = record.get("opacity")
        if isinstance(opacity, (int, float)):
            clipped = min(1.0, max(0.0, float(opacity)))
            style_bits.append(f"opacity: {clipped:.3f};")
        pointer = "auto" if record.get("interactive") else "none"
        style_bits.append(f"pointer-events: {pointer};")
        style_attr = html.escape(" ".join(style_bits), quote=True)
        alt = html.escape(str(record.get("alt", "")), quote=True)
        title = record.get("title")
        title_attr = f' title="{html.escape(str(title), quote=True)}"' if title else ""
        snippets.append(
            f'<img class="overlay-image" src="{html.escape(src, quote=True)}" '
            f'alt="{alt}" style="{style_attr}"{title_attr} />'
        )
    if snippets:
        return "\n            ".join(snippets)
    return ""


def _is_implicit_other_reaction(
    reactants: list[str],
    products: list[str],
    venue_label: str,
) -> bool:
    """Hide very coarse-grained peptide → peptide/amino-acid conversions in 'Other' venues.

    These steps (e.g. dietary proteins → polypeptides → oligopeptides → amino acids)
    are important biologically but make the network visually noisy and are generally
    treated as implicit background digestion rather than explicit metabolic nodes.
    """
    if venue_label != "Other":
        return False

    text_block = " ".join(reactants + products).lower()
    keywords = ("peptide", "polypeptide", "amino acid")
    return any(k in text_block for k in keywords)


def _collect_graph_data(
    repo, life_mode: str
) -> tuple[list[dict], list[dict], Set[str], Set[str]]:
    nodes: Set[str] = set()
    node_reactions: DefaultDict[str, Set[Tuple[str, str, str]]] = defaultdict(set)
    node_venue_counts: DefaultDict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    edges: list[dict] = []
    canonical_names: Dict[str, str] = {}
    currency_labels: Set[str] = set()
    regulator_labels: Set[str] = set()

    def canonicalize(label: str) -> str:
        key = label.strip().lower()
        if not key:
            return label
        return canonical_names.setdefault(key, label.strip())

    for code, payload in repo.reactions.items():
        organisms = _as_string_list(payload.get("organisms"))
        categories: Set[str] = set()
        for organism_label in organisms:
            categories.update(_classify_life_modes(organism_label))
        if not categories:
            categories.add("General")
        if life_mode not in categories:
            continue
        reactants_raw = _as_string_list(payload.get("reactants"))
        products_raw = _as_string_list(payload.get("products"))
        if not reactants_raw or not products_raw:
            continue

        reactants = [canonicalize(mol) for mol in reactants_raw]
        products = [canonicalize(mol) for mol in products_raw]

        visible_reactants = [mol for mol in reactants if not _should_hide_molecule(mol)]
        visible_products = [mol for mol in products if not _should_hide_molecule(mol)]
        if not visible_reactants or not visible_products:
            continue

        reaction_name = str(payload.get("name", ""))
        nodes.update(visible_reactants)
        nodes.update(visible_products)
        reversible = str(payload.get("reversibility", "")).lower().startswith("rev")
        arrow = "⇌" if reversible else "→"
        left = " + ".join(reactants) if reactants else "∅"
        right = " + ".join(products) if products else "∅"
        formula = f"{left} {arrow} {right}"
        venues = _as_string_list(payload.get("venues"))
        venue_label = _classify_venue(venues[0] if venues else None)
        if _is_implicit_other_reaction(reactants, products, venue_label):
            continue

        for mol in visible_reactants:
            node_reactions[mol].add((code, reaction_name, formula))
            node_venue_counts[mol][venue_label] += 1
        for mol in visible_products:
            node_reactions[mol].add((code, reaction_name, formula))
            node_venue_counts[mol][venue_label] += 1

        def serialize_consumption(record: dict[str, int]) -> dict[str, int]:
            return {k: v for k, v in record.items() if v}

        def serialize_regulators(items: list[str]) -> list[str]:
            return [item for item in items if item]

        consumption = [serialize_consumption(entry) for entry in payload.get("consumption", []) or []]
        currency_usage: list[dict[str, object]] = []
        for entry in consumption:
            for label, amount in entry.items():
                if not label:
                    continue
                if not isinstance(amount, (int, float)):
                    continue
                currency_usage.append({"label": label, "value": amount})
                currency_labels.add(label)
        allosteric_activators = serialize_regulators(payload.get("allosteric_activators", []))
        allosteric_inhibitors = serialize_regulators(payload.get("allosteric_inhibitors", []))
        hormonal_activators = serialize_regulators(payload.get("hormonal_activators", []))
        hormonal_inhibitors = serialize_regulators(payload.get("hormonal_inhibitors", []))
        positive_regulators = sorted(
            {label for label in allosteric_activators + hormonal_activators if label}
        )
        negative_regulators = sorted(
            {label for label in allosteric_inhibitors + hormonal_inhibitors if label}
        )
        for _label in positive_regulators + negative_regulators:
            regulator_labels.add(_label)
        cofactors = [cofactor for cofactor in payload.get("cofactors", []) or [] if cofactor]
        highlight_pathways: list[str] = []
        for label in REACTION_TO_PATHWAYS.get(code, []):
            if label not in highlight_pathways:
                highlight_pathways.append(label)
        pathways = highlight_pathways

        for r in visible_reactants:
            for p in visible_products:
                importance = get_reaction_importance(code)
                edges.append(
                    {
                        "source": r,
                        "target": p,
                        "reaction": code,
                        "name": reaction_name,
                        "reversible": reversible,
                        "formula": formula,
                        "consumption": consumption,
                        "allosteric_activators": allosteric_activators,
                        "allosteric_inhibitors": allosteric_inhibitors,
                        "hormonal_activators": hormonal_activators,
                        "hormonal_inhibitors": hormonal_inhibitors,
                        "cofactors": cofactors,
                        "pathways": pathways,
                        "importance": importance,
                        "full_reactants": reactants,
                        "full_products": products,
                        "positive_regulators": positive_regulators,
                        "negative_regulators": negative_regulators,
                        "currency_usage": currency_usage,
                    }
                )

    node_entries: list[dict] = []
    for node_id in sorted(nodes):
        venue_counts = node_venue_counts.get(node_id, {})
        venue_choice = "Unspecified venue"
        if venue_counts:
            venue_choice = max(venue_counts.items(), key=lambda item: item[1])[0]
        if node_id.strip().lower() == "fumarate":
            venue_choice = "Mitochondrial Matrix"
        reactions = [
            {"code": code, "name": reaction_name, "formula": formula}
            for code, reaction_name, formula in sorted(
                node_reactions.get(node_id, set()), key=lambda triple: triple[0]
            )
        ]
        node_entries.append({"id": node_id, "reactions": reactions, "venue": venue_choice})
    return node_entries, edges, currency_labels, regulator_labels


def _filter_animals_network(nodes: list[dict], edges: list[dict]) -> tuple[list[dict], list[dict]]:
    """Keep only the major venues for the animal view and merge inner membranes into the matrix."""
    if not nodes:
        return nodes, edges

    keep_ids: Set[str] = set()
    for node in nodes:
        venue = node.get("venue") or "Unspecified venue"
        if venue == INNER_MITO_MEMBRANE:
            venue = "Mitochondrial Matrix"
            node["venue"] = venue
        if venue in ANIMAL_ALLOWED_VENUES:
            keep_ids.add(node["id"])

    filtered_nodes = [node for node in nodes if node["id"] in keep_ids]
    filtered_edges = [
        edge
        for edge in edges
        if edge.get("source") in keep_ids and edge.get("target") in keep_ids
    ]
    return filtered_nodes, filtered_edges


def _assign_positions(nodes: list[dict], venue_weight_boosts: dict[str, float] | None = None) -> list[dict]:
    if not nodes:
        return []
    venues = sorted({node.get("venue", "Other") for node in nodes})
    if not venues:
        venues = ["Other"]
        for node in nodes:
            node["venue"] = venues[0]

    nodes_by_venue: DefaultDict[str, list[dict]] = defaultdict(list)
    default_venue = venues[0]
    for node in nodes:
        venue = node.get("venue", default_venue)
        if venue not in venues:
            venue = default_venue
            node["venue"] = venue
        nodes_by_venue[venue].append(node)

    available_width = CANVAS_WIDTH - 2 * GLOBAL_MARGIN
    available_height = CANVAS_HEIGHT - 2 * GLOBAL_MARGIN
    available_area = max(1.0, available_width * available_height)
    spacer = 40.0

    weights: dict[str, float] = {}
    for venue in venues:
        base_weight = max(1, len(nodes_by_venue.get(venue, [])))
        scale = 1.0
        if venue_weight_boosts:
            scale = venue_weight_boosts.get(venue, 1.0)
        weights[venue] = base_weight * max(1.0, scale)

    total_weight = sum(weights.values()) or 1.0
    desired_min_area = 60_000.0
    base_area = min(desired_min_area, available_area / max(1, len(venues)))
    total_min_area = base_area * len(venues)
    extra_area = max(0.0, available_area - total_min_area)

    boxes: list[dict] = []
    layout_order = sorted(venues, key=lambda v: weights.get(v, 1), reverse=True)
    if "Mitochondrial Matrix" in layout_order:
        layout_order.remove("Mitochondrial Matrix")
        layout_order.insert(0, "Mitochondrial Matrix")
    if "Cytosol" in layout_order:
        layout_order.remove("Cytosol")
        layout_order.insert(1, "Cytosol")
    x_cursor = GLOBAL_MARGIN
    y_cursor = GLOBAL_MARGIN
    row_height = 0.0
    max_x = GLOBAL_MARGIN + available_width
    max_y = GLOBAL_MARGIN + available_height

    for venue in layout_order:
        weight = weights.get(venue, 1)
        target_area = base_area + extra_area * (weight / total_weight)
        box_width = min(max_x - GLOBAL_MARGIN, math.sqrt(target_area))
        box_height = max(120.0, target_area / max(box_width, 1.0))

        if x_cursor + box_width > max_x:
            x_cursor = GLOBAL_MARGIN
            y_cursor += row_height + spacer
            row_height = 0.0
        if y_cursor + box_height > max_y:
            box_height = max(120.0, max_y - y_cursor)

        box = {
            "label": venue,
            "x": x_cursor,
            "y": y_cursor,
            "width": box_width,
            "height": box_height,
        }
        boxes.append(box)
        row_height = max(row_height, box_height)
        x_cursor += box_width + spacer

    venue_boxes = {box["label"]: box for box in boxes}
    for venue, venue_nodes in nodes_by_venue.items():
        if not venue_nodes:
            continue
        box = venue_boxes.get(venue)
        if not box:
            continue
        guess = max(1.0, math.sqrt(len(venue_nodes)))
        cols = max(1, math.ceil(guess / NODE_SPARSENESS_FACTOR))
        rows_needed = math.ceil(len(venue_nodes) / cols)
        spacing_x = box["width"] / (cols + 1)
        spacing_y = box["height"] / (rows_needed + 1)
        for idx, node in enumerate(venue_nodes):
            col = idx % cols
            row = idx // cols
            node["x"] = box["x"] + (col + 1) * spacing_x
            node["y"] = box["y"] + (row + 1) * spacing_y

    return boxes

def _apply_pathway_layout(nodes: list[dict], edges: list[dict], boxes: list[dict]) -> None:
    """Gently rearrange nodes that belong to key pathways.

    Linear pathways are placed roughly in series within their venue box; true cycles
    are arranged on a circle. This helps major textbook pathways stand out visually
    without completely overriding the venue-based layout.
    """
    if not nodes or not edges or not boxes:
        return

    node_by_id = {node["id"]: node for node in nodes}
    venue_by_node = {node["id"]: node.get("venue", "Other") for node in nodes}
    box_by_venue = {box["label"]: box for box in boxes}

    from collections import defaultdict as _dd
    path_nodes_by_venue: dict[str, dict[str, set[str]]] = _dd(lambda: _dd(set))
    for edge in edges:
        code = edge.get("reaction")
        if not isinstance(code, str):
            continue
        for pname in REACTION_TO_PATHWAYS.get(code, []):
            for endpoint in ("source", "target"):
                nid = edge.get(endpoint)
                if not isinstance(nid, str):
                    continue
                venue = venue_by_node.get(nid)
                if not venue:
                    continue
                path_nodes_by_venue[pname][venue].add(nid)

    for pname, (reaction_codes, is_cycle) in PATHWAYS.items():
        venue_map = path_nodes_by_venue.get(pname)
        if not venue_map:
            continue
        for venue, node_ids in venue_map.items():
            node_ids_list = [nid for nid in node_ids if nid in node_by_id]
            if len(node_ids_list) < 2:
                continue
            box = box_by_venue.get(venue)
            if not box:
                continue

            if is_cycle:
                cx = box["x"] + box["width"] / 2.0
                cy = box["y"] + box["height"] / 2.0
                radius = min(box["width"], box["height"]) / 2.5
                ordered_ids = sorted(node_ids_list)
                n = len(ordered_ids)
                for idx, nid in enumerate(ordered_ids):
                    angle = 2.0 * math.pi * idx / float(n)
                    node = node_by_id[nid]
                    node["x"] = cx + radius * math.cos(angle)
                    node["y"] = cy + radius * math.sin(angle)
            else:
                # Linear / series layout: left-to-right line across the venue box.
                node_ids_sorted = sorted(node_ids_list, key=lambda nid: node_by_id[nid].get("x", 0.0))
                n = len(node_ids_sorted)
                if n < 2:
                    continue
                y = box["y"] + box["height"] * 0.5
                left = box["x"] + box["width"] * 0.15
                right = box["x"] + box["width"] * 0.85
                if right <= left:
                    left = box["x"] + 10.0
                    right = box["x"] + max(20.0, box["width"] - 10.0)
                step = (right - left) / float(max(1, n - 1))
                for idx, nid in enumerate(node_ids_sorted):
                    node = node_by_id[nid]
                    node["x"] = left + step * idx
                    node["y"] = y



def _list_life_modes(repo) -> list[str]:
    modes: Set[str] = set()
    for payload in repo.reactions.values():
        for organism in _as_string_list(payload.get("organisms")):
            if organism:
                modes.update(_classify_life_modes(organism))
    return sorted(modes)


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="utf-8" />
    <title>Biomedical Reaction Network</title>
    <style>
        body {{
            font-family: Arial, sans-serif;
            margin: 0;
            display: flex;
            flex-direction: column;
            height: 100vh;
        }}
        header {{
            padding: 8px 16px;
            background: #f0f0f0;
            border-bottom: 1px solid #d0d0d0;
            display: flex;
            align-items: center;
            justify-content: space-between;
            gap: 12px;
            flex-wrap: wrap;
        }}
        .filter-row {{
            display: flex;
            flex-wrap: wrap;
            gap: 12px;
            width: 100%;
            padding: 8px 16px;
            background: #f9f9f9;
            border-bottom: 1px solid #e0e0e0;
        }}
        .organelle-filter {{
            display: flex;
            flex-wrap: wrap;
            gap: 8px;
            align-items: center;
        }}
        .organelle-filter button {{
            padding: 4px 10px;
            border-radius: 16px;
            border: 1px solid #bbb;
            background: #fff;
            cursor: pointer;
            font-size: 12px;
        }}
        .organelle-filter button.active {{
            border-color: #2ca02c;
            background: rgba(44, 160, 44, 0.12);
        }}
        .advanced-filters {{
            display: flex;
            flex-wrap: wrap;
            gap: 12px;
            align-items: center;
        }}
        .advanced-filters label {{
            display: flex;
            align-items: center;
            gap: 6px;
            font-size: 12px;
        }}
        .advanced-filters input {{
            padding: 4px 6px;
            border: 1px solid #bbb;
            border-radius: 4px;
            min-width: 160px;
        }}
        .advanced-filters button {{
            padding: 4px 8px;
            border-radius: 4px;
            border: 1px solid #999;
            background: #fff;
            cursor: pointer;
            font-size: 12px;
        }}
        .search-controls {{
            display: flex;
            flex-wrap: wrap;
            gap: 10px;
            align-items: flex-end;
        }}
        .search-controls label {{
            display: flex;
            flex-direction: column;
            gap: 4px;
            font-size: 12px;
        }}
        .search-controls input {{
            padding: 4px 6px;
            border: 1px solid #bbb;
            border-radius: 4px;
            min-width: 180px;
        }}
        .search-controls button {{
            padding: 6px 10px;
            border-radius: 4px;
            border: 1px solid #999;
            background: #fff;
            cursor: pointer;
            font-size: 12px;
        }}
        #search-status {{
            flex-basis: 100%;
            min-height: 16px;
        }}
        .search-summary {{
            padding: 4px 16px;
            font-size: 12px;
            color: #333;
            min-height: 18px;
        }}
        .note-text {{
            font-size: 11px;
            color: #555;
        }}
        #container {{
            flex: 1;
            position: relative;
            background: #ffffff;
        }}
        svg {{
            width: 100%;
            height: 100%;
            display: block;
            background: transparent;
            cursor: grab;
            position: relative;
            z-index: 5;
        }}
        svg:active {{
            cursor: grabbing;
        }}
        #overlay-image-layer {{
            position: absolute;
            left: 0;
            right: 0;
            top: 0;
            bottom: 0;
            z-index: 0;
            pointer-events: none;
            display: block;
        }}
        #overlay-image-layer img.overlay-image {{
            position: absolute;
            max-width: 100%;
            height: auto;
        }}
        .edge {{
            stroke: #888;
            stroke-width: 1.6;
            opacity: 0.85;
            pointer-events: visibleStroke;
            stroke-linecap: round;
        }}
        .edge.reversible {{
            stroke-dasharray: 2 2;
        }}
        .node circle {{
            fill: #4477aa;
            stroke: #ffffff;
            stroke-width: 1;
        }}
        .node text {{
            font-size: 10px;
            text-anchor: middle;
            dominant-baseline: hanging;
            fill: #111;
        }}
        .legend {{
            font-size: 13px;
            display: flex;
            gap: 16px;
            align-items: center;
            flex-wrap: wrap;
        }}
        .legend span {{
            display: inline-flex;
            align-items: center;
            gap: 4px;
        }}
        .pathway-legend {{
            flex-basis: 100%;
            display: flex;
            flex-wrap: wrap;
            gap: 6px 16px;
            font-size: 12px;
            margin-top: 4px;
            align-items: center;
        }}
        .pathway-legend-item {{
            display: inline-flex;
            align-items: center;
            gap: 6px;
        }}
        .control-strip {{
            display: inline-flex;
            gap: 12px;
            align-items: center;
            flex-wrap: wrap;
        }}
        .control-strip label {{
            display: inline-flex;
            align-items: center;
            gap: 6px;
            font-size: 13px;
        }}
        .control-strip button {{
            padding: 6px 12px;
            border: 1px solid #999;
            border-radius: 4px;
            background: #fff;
            cursor: pointer;
            font-size: 13px;
        }}
        .control-strip button:focus {{
            outline: 2px solid #4477aa;
            outline-offset: 2px;
        }}
        #detail-mode-toggle.active,
        #toggle-unassigned.active {{
            border-color: #4477aa;
            background: rgba(68, 119, 170, 0.12);
        }}
        .layout-controls {{
            display: inline-flex;
            align-items: center;
            gap: 12px;
            flex-wrap: wrap;
            font-size: 13px;
        }}
        .layout-controls input[type="file"] {{
            font-size: 12px;
        }}
        .layout-controls button {{
            padding: 6px 12px;
            border: 1px solid #999;
            border-radius: 4px;
            background: #fff;
            cursor: pointer;
            font-size: 13px;
        }}
        #importance-filter {{
            padding: 4px 8px;
            border-radius: 4px;
            border: 1px solid #bbb;
            font-size: 13px;
        }}
        .pathway-legend button {{
            display: inline-flex;
            align-items: center;
            gap: 6px;
            padding: 4px 10px;
            border-radius: 16px;
            border: 1px solid #bbb;
            background: #fff;
            cursor: pointer;
            font-size: 12px;
        }}
        .pathway-legend button.active {{
            border-color: #4477aa;
            background: rgba(68, 119, 170, 0.12);
        }}
        .pathway-swatch {{
            width: 18px;
            height: 4px;
            border-radius: 2px;
            display: inline-block;
        }}
        .faded-edge {{
            opacity: 0.08;
        }}
        .faded-node {{
            opacity: 0.2;
        }}
        .hidden-edge {{
            display: none;
        }}
        .filtered-edge {{
            display: none;
        }}
        .hidden-node {{
            display: none;
        }}
        .edge.search-path-edge {{
            stroke: var(--search-path-color, #f39c12) !important;
            stroke-width: 3px !important;
            opacity: 1 !important;
        }}
        .edge.search-faded-edge {{
            opacity: 0.05 !important;
        }}
        .edge.search-force-visible {{
            display: block !important;
        }}
        .node.search-path-node circle {{
            stroke: var(--search-path-color, #f39c12);
            stroke-width: 3;
        }}
        .node.search-terminal-node circle {{
            fill: #f1c40f;
        }}
        .node.search-faded-node {{
            opacity: 0.2;
        }}
        .node.search-force-visible {{
            display: inline !important;
        }}
        .legend-line {{
            width: 30px;
            height: 0;
            border-top: 2px solid #888;
        }}
        .legend-line.double {{
            border-top-style: dashed;
        }}
        svg.detail-mode-active {{
            cursor: default;
        }}
        svg.detail-mode-active:active {{
            cursor: default;
        }}
        #info-panel {{
            position: fixed;
            inset: 0;
            background: rgba(0, 0, 0, 0.4);
            display: none;
            align-items: center;
            justify-content: center;
            padding: 16px;
            z-index: 10;
        }}
        #info-panel.visible {{
            display: flex;
        }}
        .panel-content {{
            background: #fff;
            border-radius: 8px;
            padding: 16px 20px;
            width: min(500px, 90vw);
            max-height: 80vh;
            overflow-y: auto;
            box-shadow: 0 8px 24px rgba(0, 0, 0, 0.25);
            position: relative;
        }}
        #close-panel {{
            position: absolute;
            top: 8px;
            right: 8px;
            border: none;
            background: transparent;
            font-size: 20px;
            cursor: pointer;
        }}
        #panel-title {{
            margin: 0 32px 12px 0;
        }}
        #panel-body ul {{
            padding-left: 20px;
        }}
        #panel-body li {{
            margin-bottom: 6px;
        }}
        #panel-body .formula {{
            font-family: "Courier New", monospace;
            font-size: 12px;
            margin-top: 2px;
            color: #555;
        }}
        .organism-label {{
            font-weight: 600;
            margin-right: 12px;
        }}
        .organelle rect {{
            fill: transparent;
            stroke: none;
        }}
        .organelle text {{
            display: none;
        }}
        body.hide-node-labels .node text {{
            display: none;
        }}
    </style>
</head>
<body>
    <header>
        <div class="legend">
            <span class="organism-label">{life_mode}</span>
            <strong>Legend:</strong>
            <span><span class="legend-line"></span>Single arrow = irreversible</span>
            <span><span class="legend-line double"></span>Double arrow = reversible</span>
            <span>Scroll to zoom, drag background to pan, drag nodes to reposition</span>
        </div>
        <div class="control-strip">
            <button id="toggle-labels" type="button">Hide molecule labels</button>
            <button id="detail-mode-toggle" type="button" aria-pressed="false">Enter detail mode</button>
            <button id="toggle-unassigned" type="button" aria-pressed="false">Show unassigned nodes</button>
            <label for="importance-filter">
                Minimum importance:
                <select id="importance-filter">
                    <option value="0" selected>0 — show all</option>
                    <option value="1">1 — key branches</option>
                    <option value="2">2 — core steps</option>
                </select>
            </label>
        </div>
        <div id="search-summary" class="search-summary" aria-live="polite"></div>
        <div class="layout-controls">
            <button id="save-layout" type="button">Download layout JSON</button>
            <label for="load-layout">Load layout JSON:
                <input id="load-layout" type="file" accept="application/json,.json" />
            </label>
        </div>
        <div id="pathway-legend" class="pathway-legend" aria-live="polite"></div>
    </header>
    <div class="filter-row">
        <div class="organelle-filter" id="venue-filter" aria-label="Organelle filter"></div>
        <div class="advanced-filters">
            <label for="currency-filter-input">
                Currency:
                <input id="currency-filter-input" type="text" placeholder="+ATP or -ATP" list="currency-options" />
                <datalist id="currency-options"></datalist>
            </label>
            <button id="apply-currency-filter" type="button">Apply</button>
            <button id="clear-currency-filter" type="button">Clear</button>
            <label for="regulator-filter-input">
                Regulator:
                <input id="regulator-filter-input" type="text" placeholder="+ADP or -ATP" list="regulator-options" />
                <datalist id="regulator-options"></datalist>
            </label>
            <button id="apply-regulator-filter" type="button">Apply</button>
            <button id="clear-regulator-filter" type="button">Clear</button>
            <span class="note-text">Use + to highlight production/activation, - for consumption/inhibition.</span>
        </div>
        <div class="search-controls" aria-label="Path search controls">
            <label for="search-start">
                Start molecule:
                <input id="search-start" type="text" list="node-search-options" placeholder="e.g., pyruvate" />
            </label>
            <label for="search-end">
                End molecule:
                <input id="search-end" type="text" list="node-search-options" placeholder="e.g., oxaloacetate" />
            </label>
            <button id="run-search" type="button">Find paths</button>
            <button id="clear-search" type="button">Clear</button>
            <datalist id="node-search-options"></datalist>
            <div id="search-status" class="note-text" aria-live="polite"></div>
        </div>
    </div>
    <div id="container">
        <svg id="network-svg" viewBox="0 0 {width} {height}">
            <defs>
                <marker id="arrow-end" viewBox="0 0 10 10" refX="10" refY="5" markerWidth="4" markerHeight="4" orient="auto">
                    <path d="M 0 0 L 10 5 L 0 10 z" fill="#666"></path>
                </marker>
                <marker id="arrow-start" viewBox="0 0 10 10" refX="0" refY="5" markerWidth="4" markerHeight="4" orient="auto">
                    <path d="M 10 0 L 0 5 L 10 10 z" fill="#666"></path>
                </marker>
            </defs>
            <g id="graph-group">
                <g id="box-group"></g>
                <g id="edge-group"></g>
                <g id="node-group"></g>
            </g>
        </svg>
        <div id="overlay-image-layer" aria-hidden="true"{overlay_layer_attrs}>
            {overlay_images_html}
        </div>
    </div>
    <div id="info-panel">
        <div class="panel-content">
            <button id="close-panel" title="Close">&times;</button>
            <h2 id="panel-title"></h2>
            <div id="panel-body"></div>
        </div>
    </div>
    <script>
        const data = {data};
        const pathwayStyles = data.pathway_styles || {{}};
        const svgNS = "http://www.w3.org/2000/svg";
        const svg = document.getElementById("network-svg");
        const graphGroup = document.getElementById("graph-group");
        const boxGroup = document.getElementById("box-group");
        const edgeGroup = document.getElementById("edge-group");
        const nodeGroup = document.getElementById("node-group");
        const nodeMap = new Map(data.nodes.map(node => [node.id, node]));
        const nodeElementMap = new Map();
        const edgeElementMap = new Map();
        const nodeEdges = new Map();
        const nodePathwayMap = new Map();
        const infoPanel = document.getElementById("info-panel");
        const panelTitle = document.getElementById("panel-title");
        const panelBody = document.getElementById("panel-body");
        const closePanelBtn = document.getElementById("close-panel");
        const labelToggleBtn = document.getElementById("toggle-labels");
        const detailModeBtn = document.getElementById("detail-mode-toggle");
        const unassignedToggleBtn = document.getElementById("toggle-unassigned");
        const pathwayLegend = document.getElementById("pathway-legend");
        const importanceControl = document.getElementById("importance-filter");
        const saveLayoutBtn = document.getElementById("save-layout");
        const loadLayoutInput = document.getElementById("load-layout");
        const venueFilterContainer = document.getElementById("venue-filter");
        const currencyFilterInput = document.getElementById("currency-filter-input");
        const currencyApplyBtn = document.getElementById("apply-currency-filter");
        const currencyClearBtn = document.getElementById("clear-currency-filter");
        const regulatorFilterInput = document.getElementById("regulator-filter-input");
        const regulatorApplyBtn = document.getElementById("apply-regulator-filter");
        const regulatorClearBtn = document.getElementById("clear-regulator-filter");
        const currencyOptionsList = document.getElementById("currency-options");
        const regulatorOptionsList = document.getElementById("regulator-options");
        const searchStartInput = document.getElementById("search-start");
        const searchEndInput = document.getElementById("search-end");
        const runSearchBtn = document.getElementById("run-search");
        const clearSearchBtn = document.getElementById("clear-search");
        const nodeSearchOptions = document.getElementById("node-search-options");
        const searchStatus = document.getElementById("search-status");
        const searchSummary = document.getElementById("search-summary");
        const MIN_BOX_WIDTH = 220;
        const MIN_BOX_HEIGHT = 140;
        const searchGraph = data.search_graph || {{}};
        const searchableNodes = Array.isArray(data.node_names) ? data.node_names : [];
        const nodeIdLookup = new Map(searchableNodes.map((id) => [id.toLowerCase(), id]));
        const PATH_SEARCH_COLORS = ["#e67e22", "#1abc9c", "#9b59b6"];
        const SEARCH_TERMINAL_COLOR = "#f4d03f";
        const MAX_SEARCH_EXPANSIONS = 2000000;
        let labelsVisible = true;
        let activePathway = "";
        let minImportance = 0;
        let activeVenueFilter = "";
        let currencyFilterState = null;
        let regulatorFilterState = null;
        let detailModeActive = false;
        let showUnassignedOnly = false;
        let previousPathwayFilter = "";
        let activeSearchPaths = [];
        const lifeModeKey = (data.life_mode || "network").toLowerCase().replace(/[^a-z0-9]+/g, "-") || "network";
        const storageKey = `networkLayout:${{lifeModeKey}}`;

        function showPanel(title, htmlContent) {{
            panelTitle.textContent = title;
            panelBody.innerHTML = htmlContent;
            infoPanel.classList.add("visible");
        }}

        function hidePanel() {{
            infoPanel.classList.remove("visible");
        }}

        function registerNodePathway(nodeId, pathway) {{
            if (!nodeId || !pathway) {{
                return;
            }}
            if (!nodePathwayMap.has(nodeId)) {{
                nodePathwayMap.set(nodeId, new Set());
            }}
            nodePathwayMap.get(nodeId).add(pathway);
        }}

        function setSearchStatus(message, type = "info") {{
            if (!searchStatus) {{
                return;
            }}
            searchStatus.textContent = message;
            searchStatus.style.color = type === "error" ? "#c0392b" : "#555";
        }}

        function populateNodeSearchOptions() {{
            if (!nodeSearchOptions) {{
                return;
            }}
            nodeSearchOptions.innerHTML = "";
            searchableNodes.forEach((id) => {{
                const option = document.createElement("option");
                option.value = id;
                nodeSearchOptions.appendChild(option);
            }});
        }}

        function updateSearchSummary(paths) {{
            if (!searchSummary) {{
                return;
            }}
            searchSummary.innerHTML = "";
            if (!paths || !paths.length) {{
                return;
            }}
            const fragment = document.createDocumentFragment();
            paths.forEach((path, index) => {{
                const line = document.createElement("div");
                line.textContent = `Path ${{index + 1}}: ${{path.nodes.join(" → ")}}`;
                fragment.appendChild(line);
            }});
            searchSummary.appendChild(fragment);
        }}

        function canonicalizeNodeId(rawValue) {{
            if (!rawValue) {{
                return "";
            }}
            const trimmed = rawValue.trim();
            if (nodeMap.has(trimmed)) {{
                return trimmed;
            }}
            return nodeIdLookup.get(trimmed.toLowerCase()) || "";
        }}

        function findPathsBetween(startInput, endInput, limit = 1) {{
            const start = canonicalizeNodeId(startInput);
            const end = canonicalizeNodeId(endInput);
            if (!start || !end || start === end) {{
                return {{ start, end, paths: [] }};
            }}
            const queue = [{{ node: start, path: [start], edges: [] }}];
            const pathResults = [];
            const seenKeys = new Set();
            let expansions = 0;
            while (queue.length && pathResults.length < limit && expansions < MAX_SEARCH_EXPANSIONS) {{
                const current = queue.shift();
                expansions += 1;
                if (current.node === end) {{
                    const key = current.path.join(">");
                    if (!seenKeys.has(key)) {{
                        seenKeys.add(key);
                        pathResults.push({{
                            nodes: current.path.slice(),
                            edges: current.edges.slice(),
                        }});
                        if (pathResults.length >= limit) {{
                            break;
                        }}
                    }}
                    continue;
                }}
                const neighbors = searchGraph[current.node] || [];
                for (const neighbor of neighbors) {{
                    const nextNode = neighbor.neighbor;
                    if (!nextNode || current.path.includes(nextNode)) {{
                        continue;
                    }}
                    const nextPath = current.path.concat(nextNode);
                    const nextEdges = current.edges.concat(neighbor.edge_id);
                    queue.push({{ node: nextNode, path: nextPath, edges: nextEdges }});
                }}
            }}
            return {{
                start,
                end,
                paths: pathResults,
                exhausted: expansions >= MAX_SEARCH_EXPANSIONS && !pathResults.length,
            }};
        }}

        function removeSearchClasses() {{
            edgeElementMap.forEach((element) => {{
                element.classList.remove("search-path-edge", "search-faded-edge", "search-force-visible");
                element.style.removeProperty("--search-path-color");
            }});
            nodeElementMap.forEach((element) => {{
                element.classList.remove("search-path-node", "search-terminal-node", "search-faded-node", "search-force-visible");
                element.style.removeProperty("--search-path-color");
            }});
        }}

        function applySearchHighlights(paths, options = {{ memorize: true }}) {{
            removeSearchClasses();
            const memorize = options && Object.prototype.hasOwnProperty.call(options, "memorize")
                ? options.memorize
                : true;
            if (!paths || !paths.length) {{
                if (memorize) {{
                    activeSearchPaths = [];
                }}
                return;
            }}
            if (memorize) {{
                activeSearchPaths = paths.map((path) => ({{
                    nodes: path.nodes.slice(),
                    edges: path.edges.slice(),
                }}));
            }}
            const nodesInPaths = new Set();
            const edgesInPaths = new Set();
            paths.forEach((path, index) => {{
                const highlightColor = PATH_SEARCH_COLORS[index % PATH_SEARCH_COLORS.length];
                path.nodes.forEach((nodeId) => {{
                    nodesInPaths.add(nodeId);
                    const nodeElement = nodeElementMap.get(nodeId);
                    if (nodeElement) {{
                        nodeElement.classList.add("search-path-node", "search-force-visible");
                        nodeElement.style.setProperty("--search-path-color", highlightColor);
                    }}
                }});
                path.edges.forEach((edgeId) => {{
                    edgesInPaths.add(edgeId);
                    const edgeElement = edgeElementMap.get(edgeId);
                    if (edgeElement) {{
                        edgeElement.classList.add("search-path-edge", "search-force-visible");
                        edgeElement.style.setProperty("--search-path-color", highlightColor);
                    }}
                }});
            }});
            const primaryPath = paths[0];
            if (primaryPath) {{
                const startNodeId = primaryPath.nodes[0];
                const endNodeId = primaryPath.nodes[primaryPath.nodes.length - 1];
                const startElement = nodeElementMap.get(startNodeId);
                const endElement = nodeElementMap.get(endNodeId);
                if (startElement) {{
                    startElement.classList.add("search-terminal-node");
                    startElement.style.setProperty("--search-path-color", SEARCH_TERMINAL_COLOR);
                }}
                if (endElement) {{
                    endElement.classList.add("search-terminal-node");
                    endElement.style.setProperty("--search-path-color", SEARCH_TERMINAL_COLOR);
                }}
            }}
            nodeElementMap.forEach((element, nodeId) => {{
                if (!nodesInPaths.has(nodeId)) {{
                    element.classList.add("search-faded-node");
                }}
            }});
            edgeElementMap.forEach((element, edgeId) => {{
                if (!edgesInPaths.has(edgeId)) {{
                    element.classList.add("search-faded-edge");
                }}
            }});
        }}

        function refreshSearchHighlights() {{
            if (!activeSearchPaths.length) {{
                return;
            }}
            applySearchHighlights(activeSearchPaths, {{ memorize: false }});
        }}
        function edgeHasDefinedPathway(line) {{
            const labels = line.dataset.pathwayList ? line.dataset.pathwayList.split("||").filter(Boolean) : [];
            return labels.some((label) => Boolean(pathwayStyles[label]));
        }}

        function nodeHasDefinedPathway(nodeId) {{
            const entries = nodePathwayMap.get(nodeId);
            if (!entries) {{
                return false;
            }}
            for (const label of entries) {{
                if (pathwayStyles[label]) {{
                    return true;
                }}
            }}
            return false;
        }}

        function normalizeLabel(value) {{
            return (value || "").toString().trim().toLowerCase();
        }}

        function splitDatasetList(line, key) {{
            const raw = line.dataset[key] || "";
            if (!raw) {{
                return [];
            }}
            return raw.split("||").map((item) => normalizeLabel(item)).filter(Boolean);
        }}

        function getCurrencyUsage(line) {{
            const raw = line.dataset.currencyList || "";
            if (!raw) {{
                return [];
            }}
            const entries = raw.split("||");
            const result = [];
            for (const entry of entries) {{
                if (!entry) {{
                    continue;
                }}
                const parts = entry.split(":::", 2);
                const label = normalizeLabel(parts[0]);
                const value = Number(parts[1]);
                if (!label || !Number.isFinite(value)) {{
                    continue;
                }}
                result.push({{ label, value }});
            }}
            return result;
        }}

        function parseSignedFilterValue(rawValue) {{
            if (!rawValue) {{
                return null;
            }}
            let text = rawValue.trim();
            if (!text) {{
                return null;
            }}
            let mode = "any";
            if (text[0] === "+" || text[0] === "-") {{
                mode = text[0] === "+" ? "positive" : "negative";
                text = text.slice(1).trim();
                if (!text) {{
                    return null;
                }}
            }}
            return {{ mode, label: text.toLowerCase() }};
        }}

        function isEdgeVisible(line) {{
            return !line.classList.contains("hidden-edge") && !line.classList.contains("filtered-edge");
        }}

        function edgeMatchesCurrency(line) {{
            if (!currencyFilterState) {{
                return true;
            }}
            const target = currencyFilterState.label;
            const usage = getCurrencyUsage(line);
            if (!usage.length) {{
                return false;
            }}
            if (currencyFilterState.mode === "positive") {{
                return usage.some((item) => item.label === target && item.value < 0);
            }}
            if (currencyFilterState.mode === "negative") {{
                return usage.some((item) => item.label === target && item.value > 0);
            }}
            return usage.some((item) => item.label === target);
        }}

        function edgeMatchesRegulator(line) {{
            if (!regulatorFilterState) {{
                return true;
            }}
            const target = regulatorFilterState.label;
            const positiveRegs = splitDatasetList(line, "positiveRegs");
            const negativeRegs = splitDatasetList(line, "negativeRegs");
            if (regulatorFilterState.mode === "positive") {{
                return positiveRegs.includes(target);
            }}
            if (regulatorFilterState.mode === "negative") {{
                return negativeRegs.includes(target);
            }}
            return positiveRegs.includes(target) || negativeRegs.includes(target);
        }}

        function updateEdgeColors() {{
            const lines = edgeGroup.querySelectorAll("line.edge");
            lines.forEach((line) => {{
                let stroke = line.dataset.baseColor || "#888";
                let override = false;
                if (currencyFilterState && edgeMatchesCurrency(line)) {{
                    stroke = currencyFilterState.mode === "negative" ? "#1f77b4" : "#c0392b";
                    override = true;
                }} else if (regulatorFilterState && edgeMatchesRegulator(line)) {{
                    stroke = regulatorFilterState.mode === "negative" ? "#1f77b4" : "#c0392b";
                    override = true;
                }}
                if (!override) {{
                    stroke = line.dataset.baseColor || "#888";
                }}
                line.style.stroke = stroke;
            }});
        }}

        function updateNodeVisibility() {{
            const nodeElements = nodeGroup.querySelectorAll(".node");
            nodeElements.forEach((nodeEl) => {{
                const nodeId = nodeEl.dataset.id;
                const venue = nodeEl.dataset.venue || "";
                const matchesVenue = !activeVenueFilter || venue === activeVenueFilter;
                const edgesForNode = nodeEdges.get(nodeId) || [];
                const hasVisible = edgesForNode.some((edgeRef) => isEdgeVisible(edgeRef.line));
                const hasDefinedPathway = nodeHasDefinedPathway(nodeId);
                const matchesUnassigned = !showUnassignedOnly || !hasDefinedPathway;
                const hidden = !matchesVenue || !hasVisible || !matchesUnassigned;
                nodeEl.classList.toggle("hidden-node", hidden);
            }});
        }}

        function updateEdgeFilterClasses() {{
            const lines = edgeGroup.querySelectorAll("line.edge");
            lines.forEach((line) => {{
                let hide = false;
                if (activeVenueFilter) {{
                    const sourceVenue = line.dataset.sourceVenue || "";
                    const targetVenue = line.dataset.targetVenue || "";
                    if (sourceVenue !== activeVenueFilter || targetVenue !== activeVenueFilter) {{
                        hide = true;
                    }}
                }}
                if (!hide && currencyFilterState && !edgeMatchesCurrency(line)) {{
                    hide = true;
                }}
                if (!hide && regulatorFilterState && !edgeMatchesRegulator(line)) {{
                    hide = true;
                }}
                line.classList.toggle("filtered-edge", hide);
            }});
            updateNodeVisibility();
            updateEdgeColors();
        }}

        function buildVenueFilterButtons() {{
            if (!venueFilterContainer) {{
                return;
            }}
            const venues = Array.isArray(data.venues) && data.venues.length
                ? data.venues
                : Array.from(new Set(data.nodes.map((node) => node.venue || "Other"))).sort();
            venueFilterContainer.innerHTML = "";
            const allBtn = document.createElement("button");
            allBtn.textContent = "All venues";
            allBtn.className = "active";
            allBtn.addEventListener("click", () => applyVenueFilter(""));
            venueFilterContainer.appendChild(allBtn);
            venues.forEach((venue) => {{
                const btn = document.createElement("button");
                btn.textContent = venue;
                btn.dataset.venue = venue;
                btn.addEventListener("click", () => applyVenueFilter(venue));
                venueFilterContainer.appendChild(btn);
            }});
        }}

        function populateDatalist(element, entries) {{
            if (!element || !Array.isArray(entries)) {{
                return;
            }}
            element.innerHTML = "";
            entries
                .filter(Boolean)
                .forEach((item) => {{
                    const option = document.createElement("option");
                    option.value = item;
                    element.appendChild(option);
                }});
        }}

        function applyVenueFilter(venue) {{
            activeVenueFilter = venue || "";
            if (venueFilterContainer) {{
                const buttons = venueFilterContainer.querySelectorAll("button");
                buttons.forEach((btn) => {{
                    const btnVenue = btn.dataset.venue || "";
                    const isActive = activeVenueFilter ? btnVenue === activeVenueFilter : !btnVenue;
                    btn.classList.toggle("active", isActive);
                }});
            }}
            updateEdgeFilterClasses();
            applyPathwayFilter(activePathway);
        }}

        function handleCurrencyFilterApply() {{
            const parsed = parseSignedFilterValue(currencyFilterInput ? currencyFilterInput.value : "");
            currencyFilterState = parsed;
            updateEdgeFilterClasses();
            applyPathwayFilter(activePathway);
        }}

        function clearCurrencyFilter() {{
            currencyFilterState = null;
            if (currencyFilterInput) {{
                currencyFilterInput.value = "";
            }}
            updateEdgeFilterClasses();
            applyPathwayFilter(activePathway);
        }}

        function handleRegulatorFilterApply() {{
            const parsed = parseSignedFilterValue(regulatorFilterInput ? regulatorFilterInput.value : "");
            regulatorFilterState = parsed;
            updateEdgeFilterClasses();
            applyPathwayFilter(activePathway);
        }}

        function clearRegulatorFilter() {{
            regulatorFilterState = null;
            if (regulatorFilterInput) {{
                regulatorFilterInput.value = "";
            }}
            updateEdgeFilterClasses();
            applyPathwayFilter(activePathway);
        }}

        function handleSearchRun() {{
            const startValue = searchStartInput ? searchStartInput.value : "";
            const endValue = searchEndInput ? searchEndInput.value : "";
            if (!startValue || !endValue) {{
                setSearchStatus("Enter both start and end molecules.", "error");
                updateSearchSummary([]);
                return;
            }}
            const result = findPathsBetween(startValue, endValue, 1);
            if (!result.start || !result.end) {{
                setSearchStatus("One of the molecules is not in this network.", "error");
                removeSearchClasses();
                activeSearchPaths = [];
                updateSearchSummary([]);
                return;
            }}
            if (result.start === result.end) {{
                setSearchStatus("Choose two different molecules.", "error");
                removeSearchClasses();
                activeSearchPaths = [];
                updateSearchSummary([]);
                return;
            }}
            if (!result.paths.length) {{
                const message = result.exhausted
                    ? "No pathway found before the search limit was reached."
                    : "No connecting pathway was found.";
                setSearchStatus(message, "error");
                removeSearchClasses();
                activeSearchPaths = [];
                updateSearchSummary([]);
                return;
            }}
            applySearchHighlights(result.paths);
            const steps = result.paths.map((path) => path.nodes.length - 1);
            const label = result.paths.length > 1 ? "paths" : "path";
            setSearchStatus(`Showing ${{result.paths.length}} ${{label}} (${{steps.join(", ")}} steps).`);
            updateSearchSummary(result.paths);
        }}

        function handleSearchClear() {{
            if (searchStartInput) {{
                searchStartInput.value = "";
            }}
            if (searchEndInput) {{
                searchEndInput.value = "";
            }}
            activeSearchPaths = [];
            removeSearchClasses();
            setSearchStatus("");
            updateSearchSummary([]);
        }}

        function applyImportanceFilter(threshold) {{
            const normalized = typeof threshold === "number" ? threshold : minImportance;
            minImportance = Math.max(0, normalized || 0);
            if (importanceControl && importanceControl.value !== String(minImportance)) {{
                importanceControl.value = String(minImportance);
            }}
            const lineElements = edgeGroup.querySelectorAll("line.edge");
            lineElements.forEach((line) => {{
                const importance = Number(line.dataset.importance || "0");
                const hidden = importance < minImportance;
                line.classList.toggle("hidden-edge", hidden);
            }});
            updateEdgeFilterClasses();
            applyPathwayFilter(activePathway);
        }}

        function applyPathwayFilter(pathway) {{
            activePathway = pathway || "";
            const buttons = pathwayLegend ? pathwayLegend.querySelectorAll(".pathway-filter-btn") : null;
            if (buttons) {{
                buttons.forEach((btn) => {{
                    const isActive = btn.dataset.pathway === activePathway;
                    btn.classList.toggle("active", isActive);
                    btn.setAttribute("aria-pressed", isActive ? "true" : "false");
                }});
            }}
            const lineElements = edgeGroup.querySelectorAll("line.edge");
            lineElements.forEach((line) => {{
                if (line.classList.contains("hidden-edge") || line.classList.contains("filtered-edge")) {{
                    line.classList.remove("faded-edge");
                    return;
                }}
                if (!activePathway) {{
                    line.classList.remove("faded-edge");
                    return;
                }}
                const labels = line.dataset.pathwayList ? line.dataset.pathwayList.split("||") : [];
                const matches = labels.includes(activePathway);
                line.classList.toggle("faded-edge", !matches);
            }});
            const nodeElements = nodeGroup.querySelectorAll(".node");
            nodeElements.forEach((nodeEl) => {{
                if (nodeEl.classList.contains("hidden-node")) {{
                    nodeEl.classList.remove("faded-node");
                    return;
                }}
                if (!activePathway) {{
                    nodeEl.classList.remove("faded-node");
                    return;
                }}
                const id = nodeEl.dataset.id;
                const nodePaths = nodePathwayMap.get(id);
                const matches = nodePaths ? nodePaths.has(activePathway) : false;
                nodeEl.classList.toggle("faded-node", !matches);
            }});
            refreshSearchHighlights();
        }}

        closePanelBtn.addEventListener("click", hidePanel);
        infoPanel.addEventListener("click", (event) => {{
            if (event.target === infoPanel) {{
                hidePanel();
            }}
        }});
        window.addEventListener("keydown", (event) => {{
            if (event.key === "Escape") {{
                hidePanel();
                if (detailModeActive) {{
                    setDetailMode(false);
                }}
            }}
        }});
        if (labelToggleBtn) {{
            labelToggleBtn.addEventListener("click", () => {{
                labelsVisible = !labelsVisible;
                document.body.classList.toggle("hide-node-labels", !labelsVisible);
                labelToggleBtn.textContent = labelsVisible ? "Hide molecule labels" : "Show molecule labels";
            }});
        }}
        if (detailModeBtn) {{
            detailModeBtn.addEventListener("click", () => {{
                setDetailMode(!detailModeActive);
            }});
        }}
        if (unassignedToggleBtn) {{
            unassignedToggleBtn.addEventListener("click", () => {{
                showUnassignedOnly = !showUnassignedOnly;
                updateUnassignedToggleUI();
                updateEdgeFilterClasses();
                if (showUnassignedOnly) {{
                    previousPathwayFilter = activePathway;
                    if (activePathway) {{
                        applyPathwayFilter("");
                    }}
                }} else {{
                    if (previousPathwayFilter) {{
                        applyPathwayFilter(previousPathwayFilter);
                    }} else {{
                        applyPathwayFilter(activePathway);
                    }}
                    previousPathwayFilter = "";
                }}
            }});
        }}
        if (importanceControl) {{
            importanceControl.addEventListener("change", (event) => {{
                const value = Number(event.target.value) || 0;
                applyImportanceFilter(value);
            }});
        }}
        if (pathwayLegend) {{
            const entries = Object.entries(pathwayStyles);
            if (entries.length) {{
                const fragment = document.createDocumentFragment();
                const header = document.createElement("strong");
                header.textContent = "Pathways:";
                fragment.appendChild(header);
                const allBtn = document.createElement("button");
                allBtn.className = "pathway-filter-btn active";
                allBtn.dataset.pathway = "";
                allBtn.setAttribute("aria-pressed", "true");
                allBtn.textContent = "Show all";
                allBtn.addEventListener("click", () => applyPathwayFilter(""));
                fragment.appendChild(allBtn);
                for (const [name, cfg] of entries) {{
                    const btn = document.createElement("button");
                    btn.className = "pathway-filter-btn";
                    btn.dataset.pathway = name;
                    btn.setAttribute("aria-pressed", "false");
                    const swatch = document.createElement("span");
                    swatch.className = "pathway-swatch";
                    swatch.style.background = (cfg && cfg.color) || "#888";
                    btn.appendChild(swatch);
                    const label = document.createElement("span");
                    label.textContent = name;
                    btn.appendChild(label);
                    btn.addEventListener("click", () => applyPathwayFilter(name));
                    fragment.appendChild(btn);
                }}
                pathwayLegend.innerHTML = "";
                pathwayLegend.appendChild(fragment);
            }} else {{
                pathwayLegend.textContent = "Pathway colors unavailable.";
            }}
        }}

        buildVenueFilterButtons();
        populateDatalist(currencyOptionsList, data.currency_labels || []);
        populateDatalist(regulatorOptionsList, data.regulator_labels || []);
        if (currencyApplyBtn) {{
            currencyApplyBtn.addEventListener("click", handleCurrencyFilterApply);
        }}
        if (currencyClearBtn) {{
            currencyClearBtn.addEventListener("click", clearCurrencyFilter);
        }}
        if (currencyFilterInput) {{
            currencyFilterInput.addEventListener("keydown", (event) => {{
                if (event.key === "Enter") {{
                    handleCurrencyFilterApply();
                }}
            }});
        }}
        if (regulatorApplyBtn) {{
            regulatorApplyBtn.addEventListener("click", handleRegulatorFilterApply);
        }}
        if (regulatorClearBtn) {{
            regulatorClearBtn.addEventListener("click", clearRegulatorFilter);
        }}
        if (regulatorFilterInput) {{
            regulatorFilterInput.addEventListener("keydown", (event) => {{
                if (event.key === "Enter") {{
                    handleRegulatorFilterApply();
                }}
            }});
        }}
        populateNodeSearchOptions();
        if (runSearchBtn) {{
            runSearchBtn.addEventListener("click", handleSearchRun);
        }}
        if (clearSearchBtn) {{
            clearSearchBtn.addEventListener("click", handleSearchClear);
        }}
        const triggerSearchOnEnter = (event) => {{
            if (event.key === "Enter") {{
                handleSearchRun();
            }}
        }};
        if (searchStartInput) {{
            searchStartInput.addEventListener("keydown", triggerSearchOnEnter);
        }}
        if (searchEndInput) {{
            searchEndInput.addEventListener("keydown", triggerSearchOnEnter);
        }}

        for (const box of data.boxes || []) {{
            const group = document.createElementNS(svgNS, "g");
            group.setAttribute("class", "organelle");
            const rect = document.createElementNS(svgNS, "rect");
            const width = Math.max(box.width, MIN_BOX_WIDTH);
            const height = Math.max(box.height, MIN_BOX_HEIGHT);
            rect.setAttribute("x", box.x);
            rect.setAttribute("y", box.y);
            rect.setAttribute("width", width);
            rect.setAttribute("height", height);
            group.appendChild(rect);

            const label = document.createElementNS(svgNS, "text");
            label.setAttribute("x", box.x + 6);
            label.setAttribute("y", box.y + 16);
            label.textContent = box.label;
            group.appendChild(label);

            boxGroup.appendChild(group);
        }}

        function formatList(items) {{
            return items && items.length ? items.join(", ") : "None";
        }}

        function formatConsumption(consumption) {{
            if (!consumption || !consumption.length) {{
                return "None";
            }}
            return consumption
                .map((entry) => Object.entries(entry).map(([k, v]) => `${{k}}: ${{v}}`).join(", "))
                .join("; ");
        }}

        for (const edge of data.edges) {{
            const source = nodeMap.get(edge.source);
            const target = nodeMap.get(edge.target);
            if (!source || !target) continue;
            const line = document.createElementNS(svgNS, "line");
            line.setAttribute("x1", source.x);
            line.setAttribute("y1", source.y);
            line.setAttribute("x2", target.x);
            line.setAttribute("y2", target.y);
            line.setAttribute("class", edge.reversible ? "edge reversible" : "edge");
            line.dataset.reactionCode = edge.reaction;
            line.dataset.reactionName = edge.name || "";
            line.dataset.formula = edge.formula || "";
            line.dataset.consumption = formatConsumption(edge.consumption);
            line.dataset.allostericActivators = formatList(edge.allosteric_activators);
            line.dataset.allostericInhibitors = formatList(edge.allosteric_inhibitors);
            line.dataset.hormonalActivators = formatList(edge.hormonal_activators);
            line.dataset.hormonalInhibitors = formatList(edge.hormonal_inhibitors);
            line.dataset.cofactors = formatList(edge.cofactors);
            line.dataset.pathways = formatList(edge.pathways);
            line.dataset.importance = String(edge.importance ?? 0);
            line.dataset.reactantsList = (edge.full_reactants || []).join("||");
            line.dataset.productsList = (edge.full_products || []).join("||");
            line.dataset.positiveRegs = (edge.positive_regulators || []).join("||");
            line.dataset.negativeRegs = (edge.negative_regulators || []).join("||");
            line.dataset.currencyList = (edge.currency_usage || [])
                .map((item) => `${{item.label || ""}}:::${{item.value}}`)
                .join("||");
            line.dataset.edgeId = edge.id;
            line.dataset.sourceVenue = source.venue || "Other";
            line.dataset.targetVenue = target.venue || "Other";
            const pathwayLabels = Array.isArray(edge.pathways) ? edge.pathways.filter(Boolean) : [];
            line.dataset.pathwayList = pathwayLabels.join("||");

            // Colour edges that belong to highlighted pathways
            let strokeColor = "#888";
            if (Array.isArray(edge.pathways)) {{
                for (const label of edge.pathways) {{
                    const cfg = pathwayStyles[label];
                    if (cfg && cfg.color) {{
                        strokeColor = cfg.color;
                        break;
                    }}
                }}
            }}
            line.style.stroke = strokeColor;
            line.dataset.baseColor = strokeColor;
            line.setAttribute("marker-end", "url(#arrow-end)");
            if (edge.reversible) {{
                line.setAttribute("marker-start", "url(#arrow-start)");
            }}
            const title = document.createElementNS(svgNS, "title");
            title.textContent = `${{edge.reaction}} — ${{edge.name}}`;
            line.appendChild(title);
            line.addEventListener("click", handleEdgeClick);
            line.addEventListener("dblclick", handleEdgeDoubleClick);
            line.addEventListener("mousedown", (event) => event.stopPropagation());
            edgeGroup.appendChild(line);
            if (edge.id) {{
                edgeElementMap.set(edge.id, line);
            }}

            if (!nodeEdges.has(edge.source)) nodeEdges.set(edge.source, []);
            if (!nodeEdges.has(edge.target)) nodeEdges.set(edge.target, []);
            nodeEdges.get(edge.source).push({{ line, isSource: true }});
            nodeEdges.get(edge.target).push({{ line, isSource: false }});
            for (const label of pathwayLabels) {{
                registerNodePathway(edge.source, label);
                registerNodePathway(edge.target, label);
            }}
        }}

        for (const node of data.nodes) {{
            const group = document.createElementNS(svgNS, "g");
            group.setAttribute("class", "node");
            group.setAttribute("transform", `translate(${{node.x}}, ${{node.y}})`);
            group.dataset.id = node.id;
            group.dataset.x = node.x;
            group.dataset.y = node.y;
            group.dataset.venue = node.venue || "Other";
            group.addEventListener("mousedown", handleNodeMouseDown);
            group.addEventListener("dblclick", handleNodeDoubleClick);
            group.addEventListener("click", handleNodeClick);

            const circle = document.createElementNS(svgNS, "circle");
            circle.setAttribute("r", 6);
            group.appendChild(circle);

            const text = document.createElementNS(svgNS, "text");
            text.setAttribute("y", 8);
            text.textContent = node.id;
            group.appendChild(text);

            nodeGroup.appendChild(group);
            nodeElementMap.set(node.id, group);
        }}
        tryRestoreLayoutFromLocalStorage();

        let isPanning = false;
        let start = {{ x: 0, y: 0 }};
        let translate = {{ x: 0, y: 0 }};
        let scale = 1;
        let draggingNode = null;
        let dragOffset = {{ x: 0, y: 0 }};

        function updateUnassignedToggleUI() {{
            if (!unassignedToggleBtn) {{
                return;
            }}
            unassignedToggleBtn.textContent = showUnassignedOnly ? "Show all nodes" : "Show unassigned nodes";
            unassignedToggleBtn.setAttribute("aria-pressed", showUnassignedOnly ? "true" : "false");
            unassignedToggleBtn.classList.toggle("active", showUnassignedOnly);
        }}

        function updateDetailModeUI() {{
            if (detailModeBtn) {{
                detailModeBtn.textContent = detailModeActive ? "Exit detail mode" : "Enter detail mode";
                detailModeBtn.setAttribute("aria-pressed", detailModeActive ? "true" : "false");
                detailModeBtn.classList.toggle("active", detailModeActive);
            }}
            svg.classList.toggle("detail-mode-active", detailModeActive);
        }}

        function setDetailMode(active) {{
            const nextState = !!active;
            if (detailModeActive === nextState) {{
                return;
            }}
            detailModeActive = nextState;
            draggingNode = null;
            isPanning = false;
            updateDetailModeUI();
        }}

        updateDetailModeUI();
        updateUnassignedToggleUI();

        function updateTransform() {{
            graphGroup.setAttribute("transform", `translate(${{translate.x}}, ${{translate.y}}) scale(${{scale}})`);
        }}

        function getGraphCoordinates(event) {{
            const ctm = graphGroup.getScreenCTM();
            if (!ctm) {{
                return {{ x: 0, y: 0 }};
            }}
            const point = svg.createSVGPoint();
            point.x = event.clientX;
            point.y = event.clientY;
            return point.matrixTransform(ctm.inverse());
        }}

        function handleNodeMouseDown(event) {{
            if (event.detail > 1 || detailModeActive) {{
                return;
            }}
            event.preventDefault();
            event.stopPropagation();
            const node = event.currentTarget;
            draggingNode = node;
            isPanning = false;
            const coords = getGraphCoordinates(event);
            dragOffset = {{
                x: coords.x - parseFloat(node.dataset.x),
                y: coords.y - parseFloat(node.dataset.y),
            }};
        }}

        function updateNodePosition(node, x, y) {{
            node.dataset.x = x;
            node.dataset.y = y;
            node.setAttribute("transform", `translate(${{x}}, ${{y}})`);
            const nodeData = nodeMap.get(node.dataset.id);
            if (nodeData) {{
                nodeData.x = x;
                nodeData.y = y;
            }}
            const edges = nodeEdges.get(node.dataset.id) || [];
            for (const edge of edges) {{
                if (edge.isSource) {{
                    edge.line.setAttribute("x1", x);
                    edge.line.setAttribute("y1", y);
                }} else {{
                    edge.line.setAttribute("x2", x);
                    edge.line.setAttribute("y2", y);
                }}
            }}
        }}

        function showNodeDetails(node) {{
            const nodeData = nodeMap.get(node.dataset.id);
            if (!nodeData) {{
                return;
            }}
            const reactions = nodeData.reactions || [];
            const listItems = reactions.length
                ? reactions
                    .map((item) => {{
                        const caption = item.name ? ` — ${{item.name}}` : "";
                        const formula = item.formula ? `<div class="formula">${{item.formula}}</div>` : "";
                        return `<li><strong>${{item.code}}</strong>${{caption}}${{formula}}</li>`;
                    }})
                    .join("")
                : "<li>No reactions recorded.</li>";
            showPanel(`Reactions for ${{nodeData.id}}`, `<ul>${{listItems}}</ul>`);
        }}

        function handleNodeDoubleClick(event) {{
            event.preventDefault();
            event.stopPropagation();
            showNodeDetails(event.currentTarget);
        }}

        function handleNodeClick(event) {{
            if (!detailModeActive) {{
                return;
            }}
            event.preventDefault();
            event.stopPropagation();
            showNodeDetails(event.currentTarget);
        }}

        function showEdgeDetails(target) {{
            const code = target.dataset.reactionCode || "";
            const name = target.dataset.reactionName || "";
            const formula = target.dataset.formula || "No formula available.";
            const title = name ? `${{code}} — ${{name}}` : code || "Reaction";
            const detailHtml = `
                <p>${{formula}}</p>
                <p><strong>Consumption:</strong> ${{target.dataset.consumption || "None"}}</p>
                <p><strong>Allosteric activators:</strong> ${{target.dataset.allostericActivators || "None"}}</p>
                <p><strong>Allosteric inhibitors:</strong> ${{target.dataset.allostericInhibitors || "None"}}</p>
                <p><strong>Hormonal activators:</strong> ${{target.dataset.hormonalActivators || "None"}}</p>
                <p><strong>Hormonal inhibitors:</strong> ${{target.dataset.hormonalInhibitors || "None"}}</p>
                <p><strong>Cofactors:</strong> ${{target.dataset.cofactors || "None"}}</p>
                <p><strong>Pathways:</strong> ${{target.dataset.pathways || "None"}}</p>
            `;
            showPanel(title, detailHtml);
        }}

        function handleEdgeDoubleClick(event) {{
            event.preventDefault();
            event.stopPropagation();
            showEdgeDetails(event.currentTarget);
        }}

        function handleEdgeClick(event) {{
            if (!detailModeActive) {{
                return;
            }}
            event.preventDefault();
            event.stopPropagation();
            showEdgeDetails(event.currentTarget);
        }}

        svg.addEventListener("wheel", (event) => {{
            event.preventDefault();
            if (detailModeActive) {{
                return;
            }}
            const delta = event.deltaY < 0 ? 1.1 : 0.9;
            scale *= delta;
            scale = Math.max(0.1, Math.min(scale, 10));
            updateTransform();
        }});

        svg.addEventListener("mousedown", (event) => {{
            if (detailModeActive) {{
                return;
            }}
            if (draggingNode) return;
            isPanning = true;
            start = {{ x: event.clientX - translate.x, y: event.clientY - translate.y }};
        }});

        function getLayoutSnapshot() {{
            return {{
                life_mode: data.life_mode || "",
                captured_at: new Date().toISOString(),
                nodes: Array.from(nodeElementMap.entries()).map(([id, element]) => ({{ 
                    id,
                    x: Number(element.dataset.x),
                    y: Number(element.dataset.y),
                }})),
            }};
        }}

        function sanitizeLabel(label) {{
            return (label || "network").toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-+|-+$/g, "") || "network";
        }}

        function downloadLayoutFile() {{
            const snapshot = getLayoutSnapshot();
            const blob = new Blob([JSON.stringify(snapshot, null, 2)], {{ type: "application/json" }});
            const url = URL.createObjectURL(blob);
            const a = document.createElement("a");
            a.href = url;
            a.download = `${{sanitizeLabel(snapshot.life_mode)}}-layout.json`;
            document.body.appendChild(a);
            a.click();
            document.body.removeChild(a);
            URL.revokeObjectURL(url);
        }}

        function applyLayoutSnapshot(snapshot) {{
            if (!snapshot || !Array.isArray(snapshot.nodes)) {{
                return false;
            }}
            let applied = false;
            for (const entry of snapshot.nodes) {{
                if (!entry || typeof entry.id !== "string") {{
                    continue;
                }}
                const nodeElement = nodeElementMap.get(entry.id);
                const x = Number(entry.x);
                const y = Number(entry.y);
                if (!nodeElement || !Number.isFinite(x) || !Number.isFinite(y)) {{
                    continue;
                }}
                updateNodePosition(nodeElement, x, y);
                applied = true;
            }}
            return applied;
        }}

        function saveLayoutToLocalStorage() {{
            if (!window.localStorage) {{
                return;
            }}
            try {{
                localStorage.setItem(storageKey, JSON.stringify(getLayoutSnapshot()));
            }} catch (error) {{
                console.warn("Unable to save layout to localStorage:", error);
            }}
        }}

        function tryRestoreLayoutFromLocalStorage() {{
            if (!window.localStorage) {{
                return;
            }}
            try {{
                const raw = localStorage.getItem(storageKey);
                if (!raw) {{
                    return;
                }}
                const snapshot = JSON.parse(raw);
                applyLayoutSnapshot(snapshot);
            }} catch (error) {{
                console.warn("Unable to load stored layout:", error);
            }}
        }}

        function handleLayoutFileSelection(event) {{
            const input = event.target;
            const file = input.files && input.files[0];
            if (!file) {{
                return;
            }}
            const reader = new FileReader();
            reader.onload = () => {{
                try {{
                    const text = typeof reader.result === "string" ? reader.result : "";
                    const snapshot = JSON.parse(text || "null");
                    if (!applyLayoutSnapshot(snapshot)) {{
                        window.alert("This file does not look like a valid layout.");
                    }} else {{
                        saveLayoutToLocalStorage();
                        window.alert("Layout applied successfully.");
                    }}
                }} catch (error) {{
                    window.alert("Unable to read this layout file.");
                }} finally {{
                    input.value = "";
                }}
            }};
            reader.readAsText(file);
        }}

        if (saveLayoutBtn) {{
            saveLayoutBtn.addEventListener("click", downloadLayoutFile);
        }}
        if (loadLayoutInput) {{
            loadLayoutInput.addEventListener("change", handleLayoutFileSelection);
        }}

        window.addEventListener("mousemove", (event) => {{
            if (detailModeActive) {{
                return;
            }}
            if (draggingNode) {{
                const coords = getGraphCoordinates(event);
                const newX = coords.x - dragOffset.x;
                const newY = coords.y - dragOffset.y;
                updateNodePosition(draggingNode, newX, newY);
                return;
            }}
            if (!isPanning) return;
            translate.x = event.clientX - start.x;
            translate.y = event.clientY - start.y;
            updateTransform();
        }});

        window.addEventListener("mouseup", () => {{
            if (draggingNode) {{
                saveLayoutToLocalStorage();
            }}
            isPanning = false;
            draggingNode = null;
        }});

        window.addEventListener("mouseleave", () => {{
        if (draggingNode) {{
            saveLayoutToLocalStorage();
        }}
        isPanning = false;
        draggingNode = null;
    }});
        applyImportanceFilter(minImportance);
    </script>
</body>
</html>
"""


def build_network_html(repo, life_mode: str, output_path: Path) -> bool:
    nodes, edges, currency_labels, regulator_labels = _collect_graph_data(repo, life_mode)
    venue_weight_boosts: dict[str, float] | None = None
    if life_mode == "Animals":
        nodes, edges = _filter_animals_network(nodes, edges)
    if not nodes or not edges:
        return False
    boxes = _assign_positions(nodes, venue_weight_boosts)
    _apply_pathway_layout(nodes, edges, boxes)
    for index, edge in enumerate(edges):
        edge["id"] = f"edge-{index}"
    pathway_styles = {
        name: {
            "color": PATHWAY_COLORS.get(name, "#888888"),
            "is_cycle": is_cycle,
        }
        for name, (codes, is_cycle) in PATHWAYS.items()
    }
    search_graph = build_search_graph(nodes, edges)
    node_names = sorted({node.get("id", "") for node in nodes if node.get("id")})
    overlay_entries = _get_image_overlays_for_mode(life_mode)
    overlay_images_html = _render_overlay_images(overlay_entries)
    overlay_layer_attrs = "" if overlay_images_html else ' style="display: none;"'
    venues_sorted = sorted({node.get("venue", "Other") for node in nodes})
    data = {
        "life_mode": life_mode,
        "nodes": nodes,
        "edges": edges,
        "boxes": boxes,
        "pathway_styles": pathway_styles,
        "image_overlays": overlay_entries,
        "venues": venues_sorted,
        "currency_labels": sorted(currency_labels),
        "regulator_labels": sorted(regulator_labels),
        "search_graph": search_graph,
        "node_names": node_names,
    }
    html_content = HTML_TEMPLATE.format(
        width=CANVAS_WIDTH,
        height=CANVAS_HEIGHT,
        life_mode=html.escape(life_mode),
        data=json.dumps(data),
        overlay_images_html=overlay_images_html,
        overlay_layer_attrs=overlay_layer_attrs,
    )
    output_path.write_text(html_content, encoding="utf-8")
    return True


if __name__ == "__main__":
    repo = get_reaction_repository()
    output_dir = Path("networks")
    output_dir.mkdir(exist_ok=True)
    generated = 0
    available_modes = _list_life_modes(repo)
    target_modes = [mode for mode in available_modes if mode in ("Animals", "Plants")]
    for life_mode in target_modes:
        slug = _slugify(life_mode)
        output_path = output_dir / f"network_{slug}.html"
        if build_network_html(repo, life_mode, output_path):
            generated += 1
            print(f"Network for '{life_mode}' saved to {output_path}")
    if generated == 0:
        print("No organism-specific networks were generated (no matching reactions for Animals/Plants).")
