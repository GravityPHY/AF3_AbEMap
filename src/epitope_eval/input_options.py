from enum import Enum


class InputOption(Enum):
    """
    Six input configurations evaluated in the paper.

    Options 1-2 use X-ray structures; 3-4 use homology models for antibody;
    5-6 use AlphaFold-predicted structures. Even options use unbound antigen.

    Antibody-agnostic methods (DiscoTope, SEPPA, ScanNet) depend only on the
    antigen structure, so Options 1==3 and 2==4 for those methods.
    """
    OPT1 = 1   # X-ray bound antibody + X-ray bound antigen
    OPT2 = 2   # X-ray unbound antibody + X-ray unbound antigen
    OPT3 = 3   # Homology model antibody (bound seq) + X-ray bound antigen
    OPT4 = 4   # Homology model antibody (bound seq) + X-ray unbound antigen
    OPT5 = 5   # AF2/AF3 predicted antibody + AF2/AF3 predicted antigen (bound seq)
    OPT6 = 6   # AF2/AF3 predicted antibody + AF2/AF3 predicted antigen (unbound seq)

    @property
    def uses_bound_antigen(self) -> bool:
        return self in (InputOption.OPT1, InputOption.OPT3)

    @property
    def uses_predicted_structures(self) -> bool:
        return self in (InputOption.OPT5, InputOption.OPT6)

    @property
    def antigen_key(self) -> str:
        """Key identifying which antigen structure type this option uses."""
        if self in (InputOption.OPT1, InputOption.OPT3):
            return "bound"
        if self in (InputOption.OPT2, InputOption.OPT4):
            return "unbound"
        if self == InputOption.OPT5:
            return "af_bound_seq"
        return "af_unbound_seq"
