"""Paired controls using the synthetic 08A signal and separate transfer maps."""
import numpy as np
import pytest
from benchmarks.stm_example import META, OPTIONS
from qcore_maps import load_map
from qcore_stm import rate_map


def source(tmp_path, middle="3.5,8.5,12"):
    path = tmp_path / ("reference.csv" if middle=="3.5,8.5,12" else "perturbation.csv")
    path.write_text(f"3.4,8.4,11.9\n{middle}\n3.6,8.6,12.1\n")
    return load_map(path, dict(META, acquisition_id="synthetic13D"))


def evaluate(src, mask, transfer):
    return rate_map(src, selection=mask, branch="small",
                    **dict(OPTIONS, transfer_scale=transfer, assumption="Synthetic paired contrast"))


def test_mask_lacks_valid_samples(tmp_path):
    src=source(tmp_path, "3.5,nan,12")
    with pytest.raises(ValueError, match="active samples"):
        evaluate(src, ~src.valid, 1.)


def test_transfer_invalid_only_on_selected_valid_sample(tmp_path):
    src=source(tmp_path)
    with pytest.raises(ValueError, match="transfer scale"):
        evaluate(src, src.valid, np.where(src.values==12, np.nan, 1.))


def test_masked_paired_contrast(tmp_path):
    pytest.importorskip("landauer_marcus")
    src=source(tmp_path, "3.5,nan,12")
    mask=np.ones((3,3),dtype=bool)
    mask[2,2]=False
    active=src.valid & mask
    scale=np.ones((3,3))
    scale[:,2]=.2
    scale[~active]=np.nan
    arrays=(src.values,src.valid,mask,scale)
    snapshots=[a.copy() for a in arrays]
    base=evaluate(src,mask,1.)
    changed=evaluate(src,mask,scale)
    for result in (base,changed):
        np.testing.assert_array_equal(result.active,active)
        np.testing.assert_array_equal(result.admissible,active)
        for rates in (result.reduction_per_s,result.oxidation_per_s):
            assert np.isnan(rates[~active]).all()
        np.testing.assert_allclose(result.reduction_per_s[active],result.oxidation_per_s[active],rtol=1e-10)
    np.testing.assert_array_equal(base.inferred_width_eV,changed.inferred_width_eV)
    np.testing.assert_allclose(changed.reduction_per_s[active],
                               base.reduction_per_s[active]*scale[active],rtol=1e-10)
    for actual,before in zip(arrays,snapshots):
        np.testing.assert_array_equal(actual,before)


def test_two_routes_to_equal_central_rates(tmp_path):
    pytest.importorskip("landauer_marcus")
    src=source(tmp_path)
    equal_signal=source(tmp_path,"3.5,8.5,3.5")
    scale=np.ones((3,3))
    scale[1,2]=.2916506639385629
    ref=evaluate(src,src.valid,1.)
    scaled=evaluate(src,src.valid,scale)
    matched=evaluate(equal_signal,src.valid,1.)
    unchanged=scale==1
    for result in (scaled,matched):
        for direction in ("reduction_per_s","oxidation_per_s"):
            rates=getattr(result,direction)
            np.testing.assert_allclose(rates[unchanged],getattr(ref,direction)[unchanged],rtol=1e-10)
            assert rates[1,2]==pytest.approx(rates[1,0],rel=1e-9)
    np.testing.assert_array_equal(ref.inferred_width_eV,scaled.inferred_width_eV)
    assert matched.inferred_width_eV[1,2]<scaled.inferred_width_eV[1,2]
