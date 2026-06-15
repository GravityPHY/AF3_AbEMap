import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent.parent / "src"))

from epitope_eval.input_options import InputOption


class TestInputOption:
    def test_all_six_options_exist(self):
        for i in range(1, 7):
            opt = InputOption(i)
            assert opt.value == i

    def test_bound_antigen_options(self):
        assert InputOption.OPT1.uses_bound_antigen
        assert InputOption.OPT3.uses_bound_antigen
        assert not InputOption.OPT2.uses_bound_antigen
        assert not InputOption.OPT4.uses_bound_antigen
        assert not InputOption.OPT5.uses_bound_antigen
        assert not InputOption.OPT6.uses_bound_antigen

    def test_predicted_structure_options(self):
        assert InputOption.OPT5.uses_predicted_structures
        assert InputOption.OPT6.uses_predicted_structures
        assert not InputOption.OPT1.uses_predicted_structures
        assert not InputOption.OPT4.uses_predicted_structures

    def test_antigen_key_values(self):
        assert InputOption.OPT1.antigen_key == "bound"
        assert InputOption.OPT2.antigen_key == "unbound"
        assert InputOption.OPT3.antigen_key == "bound"
        assert InputOption.OPT4.antigen_key == "unbound"
        assert InputOption.OPT5.antigen_key == "af_bound_seq"
        assert InputOption.OPT6.antigen_key == "af_unbound_seq"
