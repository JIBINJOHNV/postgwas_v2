"""Required-input alternatives accept supplied configuration keys only."""

from pathlib import Path

import pytest
import yaml

from postgwas.modules.harmonisation.input_validation import _check_required_inputs
from postgwas.modules.harmonisation.policies import (
    RegistryError,
    default_policies,
    load_registry,
    registry_path,
)


def test_registry_rejects_virtual_input_even_with_valid_alternative(tmp_path):
    document = yaml.safe_load(Path(registry_path()).read_text())
    document["required_inputs"]["coordinates"] = {
        "any_of": [["chr_pos_col"], ["@derived_position"]],
    }
    invalid = tmp_path / "registry.yaml"
    invalid.write_text(yaml.safe_dump(document))
    with pytest.raises(RegistryError, match=r"coordinates.*unsupported virtual input.*@derived_position"):
        load_registry(invalid)


def test_override_rejects_virtual_input_before_dataset_validation():
    with pytest.raises(RegistryError, match=r"coordinates.*unsupported virtual input.*@derived_position"):
        default_policies().with_required_inputs({
            "coordinates": {"any_of": [["chr_pos_col"], ["@derived_position"]]},
        })


@pytest.mark.parametrize("supplied", [{"chr_pos_col": "CHRPOS"}, {"chr_col": "CHR", "pos_col": "POS"}])
def test_real_coordinate_alternatives_still_satisfy_the_requirement(supplied):
    requirements = {
        "coordinates": {"any_of": [["chr_col", "pos_col"], ["chr_pos_col"]]},
    }
    assert _check_required_inputs(supplied, requirements=requirements) == []
    assert len(_check_required_inputs({"chr_col": "CHR"}, requirements=requirements)) == 1
