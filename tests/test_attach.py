"""PoreKit.attach() on a pore with several shapes."""

import copy
import random

import numpy as np
import pytest

import porems as pms


@pytest.fixture(scope="module")
def prepared_kit():
    """Cylinder, cone and cylinder along z, prepared but not functionalized."""
    random.seed(1)
    np.random.seed(1)
    pore = pms.PoreKit()
    pore.structure(pms.BetaCristobalit().generate([7, 7, 10], "z"))
    pore.build()
    pore.exterior(5, hydro=0.4)
    pore.add_shape(
        pore.shape_cylinder(6, 4, [3.5, 3.5, 2]),
        section={"x": [], "y": [], "z": [0, 4]},
        hydro=0.4,
    )
    pore.add_shape(
        pore.shape_cone(4.5, 3, 2, [3.5, 3.5, 5]),
        section={"x": [], "y": [], "z": [4, 6]},
        hydro=0.4,
    )
    pore.add_shape(
        pore.shape_cylinder(4, 4, [3.5, 3.5, 8]),
        section={"x": [], "y": [], "z": [6, 10]},
        hydro=0.4,
    )
    pore.prepare()
    return pore


@pytest.fixture
def kit(prepared_kit):
    return copy.deepcopy(prepared_kit)


def _attached(kit, site_type="in"):
    """Attached TMS molecules by short name and atom count."""
    counts = {}
    for short, mols in kit._pore._mol_dict[site_type].items():
        if short.startswith("TMS"):
            for mol in mols:
                key = (short, mol.get_num())
                counts[key] = counts.get(key, 0) + 1
    return counts


def _shape_counts(kit):
    return {
        idx: sum(n for short, n in counts.items() if short.startswith("TMS"))
        for idx, counts in kit._pore.sites_attach_mol.items()
        if idx != kit._UNASSIGNED_KEY
    }


@pytest.mark.parametrize("seed", range(4))
def test_attach_all_shapes_keeps_the_molecule(kit, seed):
    """Every shape gets the given molecule; before, the loop variable replaced
    it with the last attached molecule, often a silanol placed nearby."""
    random.seed(seed)
    np.random.seed(seed)
    kit.attach(pms.gen.tms(), 0, [0, 1], 30, "in")

    attached = _attached(kit)
    assert sum(attached.values()) == 30
    assert set(attached) <= {("TMS", 15), ("TMSG", 17)}
    # counted per shape, not all under the last one
    assert _shape_counts(kit) == {0: 10, 1: 10, 2: 10}
    assert "TMS" in kit._sort_list


@pytest.mark.parametrize("shape", ["all", "shape_02"])
def test_attach_removes_every_used_site(kit, shape):
    """No occupied site stays in the site list of a shape; removing items from
    the list while iterating over it skipped the one after each removed site."""
    random.seed(0)
    np.random.seed(0)
    kit.attach(pms.gen.tms(), 0, [0, 1], 30, "in", shape=shape)
    sites = kit._pore.get_sites()
    for shape_sites in kit._pore.sites_sl_shape.values():
        assert all(sites[si]["state"] for si in shape_sites)


@pytest.mark.parametrize(("shape", "index"), [("shape_02", 2), ("shape_12", 12)])
def test_shape_index(shape, index):
    """The whole number counts, not only the last digit."""
    assert pms.PoreKit._shape_index(shape) == index


def _expected_percent(kit, sites, percent):
    site_dict = kit._pore.get_sites()
    num_oh = sum(len(site_dict[si]["o"]) for si in sites)
    return int(percent / 100 * num_oh)


def test_percent_counts_the_oh_groups_of_each_shape(kit):
    """The percentage refers to the OH groups of the shape itself; before,
    the geminal sites of the whole interior were added to every shape."""
    expected = {
        idx: _expected_percent(kit, sites, 30)
        for idx, sites in kit._pore.sites_sl_shape.items()
    }
    kit.attach(pms.gen.tms(), 0, [0, 1], 30, "in", inp="percent")
    assert _shape_counts(kit) == expected


def test_percent_for_one_shape(kit):
    sites = kit._pore.sites_sl_shape[2]
    expected = _expected_percent(kit, sites, 30)
    kit.attach(pms.gen.tms(), 0, [0, 1], 30, "in", inp="percent", shape="shape_02")
    assert _shape_counts(kit) == {0: 0, 1: 0, 2: expected}


def test_percent_on_the_exterior(kit):
    """inp="percent" on the exterior raised an UnboundLocalError."""
    expected = _expected_percent(kit, kit._site_ex, 20)
    kit.attach(pms.gen.tms(), 0, [0, 1], 20, "ex", inp="percent")
    assert sum(_attached(kit, "ex").values()) == expected
