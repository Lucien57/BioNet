"""Node definitions for the biomedical reaction network.

Each node automatically discovers the reactions it participates in by scanning
the locally defined datasets (``dataset_*.py`` and ``all_reactions_examples``).
"""

from __future__ import annotations

from collections import defaultdict
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from typing import DefaultDict, Dict, Iterator, Mapping, Sequence, Set


def _normalize_token(token: str) -> str:
    """Lowercase and collapse whitespace for consistent lookups."""
    return " ".join(token.split()).lower()


def _regulation_entry_factory() -> Dict[bool, Set[str]]:
    return {True: set(), False: set()}


def _iter_dataset_payloads() -> Iterator[tuple[str, Mapping[str, dict]]]:
    """Yield (module_name, All_Reactions_dict) for every dataset file."""
    base_dir = Path(__file__).resolve().parent
    dataset_dir = base_dir / "dataset"
    dataset_files: list[Path] = []
    if dataset_dir.exists():
        aligned_files = sorted(dataset_dir.glob("dataset_*_aligned.py"))
        aligned_bases = {
            path.stem[: -len("_aligned")]
            for path in aligned_files
            if path.stem.endswith("_aligned")
        }
        dataset_files.extend(aligned_files)
        for path in sorted(dataset_dir.glob("dataset_*.py")):
            stem = path.stem
            if stem.endswith("_aligned"):
                continue
            if stem in aligned_bases:
                continue
            dataset_files.append(path)
        extra = dataset_dir / "all_reactions_examples.py"
        if extra.exists():
            dataset_files.append(extra)

    for path in dataset_files:
        spec = spec_from_file_location(path.stem, path)
        if spec is None or spec.loader is None:
            continue
        module = module_from_spec(spec)
        # type: ignore[union-attr] - loader is not None here.
        spec.loader.exec_module(module)
        dataset = getattr(module, "All_Reactions", None)
        if isinstance(dataset, Mapping):
            yield path.stem, dataset


class ReactionRepository:
    """Indexes datasets for quick reaction lookups."""

    def __init__(self) -> None:
        self.reactions: Dict[str, dict] = {}
        self.reaction_sources: DefaultDict[str, Set[str]] = defaultdict(set)
        self.molecule_index: DefaultDict[str, Set[str]] = defaultdict(set)
        self.enzyme_index: DefaultDict[str, Set[str]] = defaultdict(set)
        self.regulator_index: DefaultDict[str, Dict[bool, Set[str]]] = defaultdict(
            _regulation_entry_factory
        )
        self._build_indexes()

    def _build_indexes(self) -> None:
        for dataset_name, dataset in _iter_dataset_payloads():
            for reaction_code, payload in dataset.items():
                self.reactions.setdefault(reaction_code, payload)
                self.reaction_sources[reaction_code].add(dataset_name)
                self._index_molecules(reaction_code, payload)
                self._index_enzyme(reaction_code, payload)
                self._index_regulators(reaction_code, payload)

    def _index_molecules(self, reaction_code: str, payload: Mapping[str, object]) -> None:
        for label in self._iter_molecule_labels(payload):
            self.molecule_index[_normalize_token(label)].add(reaction_code)

    def _index_enzyme(self, reaction_code: str, payload: Mapping[str, object]) -> None:
        enzyme = payload.get("enzyme")
        if not isinstance(enzyme, str):
            return
        for alias in self._expand_aliases(enzyme):
            self.enzyme_index[alias].add(reaction_code)

    def _index_regulators(self, reaction_code: str, payload: Mapping[str, object]) -> None:
        for field in ("allosteric_activators", "hormonal_activators"):
            for label in self._iter_string_list(payload.get(field)):
                self.regulator_index[_normalize_token(label)][True].add(reaction_code)
        for field in ("allosteric_inhibitors", "hormonal_inhibitors"):
            for label in self._iter_string_list(payload.get(field)):
                self.regulator_index[_normalize_token(label)][False].add(reaction_code)

    @staticmethod
    def _iter_string_list(candidate: object) -> Iterator[str]:
        if isinstance(candidate, str):
            yield candidate
        elif isinstance(candidate, Sequence):
            for item in candidate:
                if isinstance(item, str):
                    yield item

    @staticmethod
    def _iter_molecule_labels(payload: Mapping[str, object]) -> Iterator[str]:
        molecule_fields = ("reactants", "products", "cofactors")
        for field in molecule_fields:
            for label in ReactionRepository._iter_string_list(payload.get(field)):
                yield label

        for consumption in payload.get("consumption", []) or []:
            if isinstance(consumption, Mapping):
                for label in consumption.keys():
                    if isinstance(label, str):
                        yield label

    @staticmethod
    def _expand_aliases(label: str) -> Set[str]:
        """Split names like 'PFK-1 (phosphofructokinase-1)' into aliases."""
        aliases = {_normalize_token(label)}
        # Text before parentheses.
        if "(" in label and ")" in label:
            prefix = label.split("(", 1)[0].strip()
            suffix = label.split("(", 1)[1].split(")", 1)[0]
            if prefix:
                aliases.add(_normalize_token(prefix))
            for part in suffix.replace("/", ",").split(","):
                part = part.strip()
                if part:
                    aliases.add(_normalize_token(part))
        # Split on "/" and "," outside parentheses.
        base_variants = set(aliases)
        for variant in base_variants:
            clean = variant.replace("/", ",")
            for piece in clean.split(","):
                piece = piece.strip()
                if piece:
                    aliases.add(piece)
        return {alias for alias in aliases if alias}

    def find_molecule_reactions(self, molecule: str) -> Set[str]:
        return set(self.molecule_index.get(_normalize_token(molecule), ()))

    def find_enzyme_reactions(self, enzyme: str) -> Set[str]:
        return set(self.enzyme_index.get(_normalize_token(enzyme), ()))

    def find_regulator_reactions(self, regulator: str, positive: bool) -> Set[str]:
        record = self.regulator_index.get(_normalize_token(regulator))
        if not record:
            return set()
        return set(record[positive])


_REACTION_REPOSITORY: ReactionRepository | None = None


def get_reaction_repository() -> ReactionRepository:
    """Return a singleton repository instance."""
    global _REACTION_REPOSITORY
    if _REACTION_REPOSITORY is None:
        _REACTION_REPOSITORY = ReactionRepository()
    return _REACTION_REPOSITORY


class BaseNode:
    """Common attributes shared by molecule-like nodes."""

    def __init__(self, name: str, site: str | None = None, auto_populate: bool = True) -> None:
        self.name = name
        # Site can be a compartment label or a numeric suffix like "1", "2".
        self.site = site
        self.reactions: Set[str] = set()
        if auto_populate:
            repo = get_reaction_repository()
            for reaction_name in repo.find_molecule_reactions(name):
                self.add_reaction(reaction_name)

    @property
    def identifier(self) -> str:
        """Return a name that distinguishes identical molecules at different sites."""
        if self.site:
            return f"{self.name}_{self.site}"
        return self.name

    def add_reaction(self, reaction_name: str) -> None:
        self.reactions.add(reaction_name)

    def __repr__(self) -> str:  # pragma: no cover - simple helper
        return f"{self.__class__.__name__}({self.identifier}, reactions={len(self.reactions)})"


class UniqueNode(BaseNode):
    """Represents a molecule node that is location-specific."""


class UbiquiNode(BaseNode):
    """Ubiquitous molecules (ATP, NADH, etc.) behave like UniqueNodes but are tagged explicitly."""


class EnzymeNode:
    """Stores all reactions catalyzed by the enzyme."""

    def __init__(self, name: str, auto_populate: bool = True) -> None:
        self.name = name
        self.catalyzed_reactions: Set[str] = set()
        if auto_populate:
            repo = get_reaction_repository()
            for reaction_name in repo.find_enzyme_reactions(name):
                self.add_reaction(reaction_name)

    def add_reaction(self, reaction_name: str) -> None:
        self.catalyzed_reactions.add(reaction_name)

    def __repr__(self) -> str:  # pragma: no cover - simple helper
        return f"EnzymeNode({self.name}, catalysis={len(self.catalyzed_reactions)})"


class RegulatorNode:
    """Tracks positive or negative regulation for each reaction."""

    def __init__(self, name: str, auto_populate: bool = True) -> None:
        self.name = name
        # True = positive regulation, False = negative regulation.
        self.regulations: Dict[str, bool] = {}
        if auto_populate:
            repo = get_reaction_repository()
            for reaction_name in repo.find_regulator_reactions(name, positive=True):
                self.add_regulation(reaction_name, True)
            for reaction_name in repo.find_regulator_reactions(name, positive=False):
                self.add_regulation(reaction_name, False)

    def add_regulation(self, reaction_name: str, positive: bool) -> None:
        self.regulations[reaction_name] = positive

    def __repr__(self) -> str:  # pragma: no cover - simple helper
        pos = sum(1 for flag in self.regulations.values() if flag)
        neg = len(self.regulations) - pos
        return f"RegulatorNode({self.name}, +{pos}/-{neg})"
