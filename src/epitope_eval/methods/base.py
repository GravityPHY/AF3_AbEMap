"""
AbstractEpitopePredictor — the interface every method adapter must implement.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from pathlib import Path

from ..input_options import InputOption


class AbstractEpitopePredictor(ABC):
    """
    Base class for all epitope prediction method wrappers.

    Subclasses wrap external tools (web servers, local binaries) and normalize
    their heterogeneous outputs into a common residue-score dict.
    """

    #: True for antibody-agnostic methods (DiscoTope, SEPPA, ScanNet).
    #: When True, the pipeline shares results across equivalent options
    #: (1==3, 2==4) without re-running.
    antibody_agnostic: bool = False

    @property
    def name(self) -> str:
        return self.__class__.__name__

    @abstractmethod
    def predict(
        self,
        antigen_structure: Path,
        antibody_structure: Path | None,
        option: InputOption,
    ) -> dict[str, float]:
        """
        Run prediction and return residue-level likelihood scores.

        Args:
            antigen_structure: Path to the antigen PDB file.
            antibody_structure: Path to the antibody PDB file (None for
                antibody-agnostic methods).
            option: Input configuration (Options 1-6).

        Returns:
            dict mapping residue IDs ("chain:resnum") to likelihood scores
            in [0, 1]. Higher score = more likely to be an epitope residue.
        """

    def supports_option(self, option: InputOption) -> bool:
        """Return False to skip this option entirely (e.g., no AF3 data)."""
        return True

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}()"
