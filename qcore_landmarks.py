"""Explicit partial-view comparator for calibrated masks and labelled projections."""
import numpy as np
from scipy.signal import fftconvolve
from qcore_orientation import _array, _number, _mask, _footprint, _digest, _visibility


def search_partial(source, xyz_nm, *, target, roi, rotations, min_coverage,
                   tolerance=.05, anchors=None, rms_nm=None, full=False):
    """Evaluate every sampled translation before ranking, preserving near ties.

    ROI means observed pixels including background, never a segmentation mask.
    Anchor indices refer to input sites. Their independently supplied physical
    projections must share the map frame. No anchor correspondence is inferred.
    full=True retains the entire model denominator for matched-bank controls.
    """
    xyz, bank = _array(xyz_nm), _array(rotations)
    tol, floor = _number(tolerance), _number(min_coverage)
    if not (0 < floor <= 1 and 0 <= tol <= 1 and type(full) is bool):
        raise ValueError("Require coverage in (0,1], tolerance in [0,1] and Boolean mode")
    if xyz.ndim != 2 or not len(xyz) or xyz.shape[1]!=3:
        raise ValueError("Expected N by 3 coordinates")
    if (bank.ndim!=3 or not len(bank) or bank.shape[1:]!=(3,3)
        or not np.allclose(bank@bank.transpose(0,2,1),np.eye(3),rtol=0,atol=1e-10)
        or not np.allclose(np.linalg.det(bank),1,rtol=0,atol=1e-10)):
        raise ValueError("Expected proper rotations")
    cal=source.metadata
    scale={"nm":1., "angstrom":.1}.get(cal["spatial_unit"])
    if not scale:
        raise ValueError("Physical calibration required")
    basis=np.array([cal["row_step_xy"],cal["column_step_xy"]]).T*scale
    shape=source.values.shape
    roi=_mask(roi,shape)
    target=_mask(target,shape)
    observed=roi&source.valid
    active=target&observed
    count=int(active.sum())
    if not count:
        raise ValueError("Empty observed foreground")
    if (anchors is None)!=(rms_nm is None):
        raise ValueError("Supply anchors and their RMS bound together")
    if anchors is not None:
        if not isinstance(anchors,dict) or not {"indices", "xy_nm"} <= anchors.keys():
            raise ValueError("Anchor indices and projected coordinates are required")
        if any(isinstance(i,(bool,np.bool_)) for i in np.asarray(anchors["indices"],dtype=object).flat):
            raise ValueError("Boolean anchor indices are invalid")
        ids=np.asarray(anchors["indices"])
        points=_array(anchors["xy_nm"])
        rms_nm=_number(rms_nm)
        provenance=anchors.get("provenance")
        if (ids.ndim!=1 or not ids.size or ids.dtype.kind not in "iu" or
            np.any(ids<0) or np.any(ids>=len(xyz)) or len(set(ids))!=len(ids)
            or points.shape!=(len(ids),2) or rms_nm<=0 or
            not isinstance(provenance,str) or not provenance.strip()):
            raise ValueError("Supply distinct valid site indices, xy projections, positive RMS bound and provenance")
        anchors=dict(indices=ids.tolist(),xy_nm=points.tolist(),provenance=provenance)
    pivot=xyz.mean(0)
    best=0.
    retained=[]
    for i,R in enumerate(bank):
        xy=(xyz-pivot)@R[:2].T
        mask,half=_footprint(xy,basis,0.,shape)
        size=int(mask.sum())
        if not size:
            continue
        kernel=mask[::-1,::-1].astype(float)
        overlap=np.rint(fftconvolve(active,kernel))
        support=np.rint(fftconvolve(observed,kernel))
        r,c=np.nonzero((overlap>0)&(support/size>=floor))
        hits,visible=overlap[r,c],support[r,c]
        rc=np.column_stack([r,c])-half
        centers=source.xy(rc)*scale
        residual=np.zeros(len(rc))
        if anchors is not None:
            # Translation decomposition avoids a pixels x landmarks tensor.
            offsets=points-xy[ids]
            mean=offsets.mean(0)
            residual=np.sqrt(((offsets-mean)**2).sum()/len(ids)+((centers-mean)**2).sum(axis=1))
        scores=hits/(count+(size if full else visible)-hits)
        eligible=np.flatnonzero(residual<=(rms_nm or 0.))
        if not len(eligible):
            continue
        best=max(best,float(scores[eligible].max()))
        retained=[p for p in retained if p["iou"]>=best-tol]
        chosen=eligible[scores[eligible]>=best-tol]
        if len(retained)+len(chosen)>250000:
            raise ValueError("Exceeded candidate budget")
        if not np.array_equal(np.rint(source.rc(centers[chosen]/scale)),rc[chosen]):
            raise ValueError("Centres do not resolve")
        for k in chosen:
            retained.append(dict(iou=float(scores[k]),rotation_index=i,rotation=R.tolist(),
                 center_rc=rc[k].tolist(),center_xy_nm=centers[k].tolist(),
                 coverage=float(visible[k]/size),footprint_pixels=size,surface=None,
                 anchor_rms_nm=float(residual[k]) if anchors else None))
    retained.sort(key=lambda p:-p["iou"])
    return dict(poses=retained,shape=list(shape),active_pixels=count,best_iou=best if retained else None,rotations=bank.tolist(),
                pivot_nm=pivot.tolist(),calibration=cal,source_sha256=source.sha256,
                model="full" if full else "observed",min_coverage=floor,tolerance=tol,
                visibility=_visibility(active,roi,source.valid,target),
                xyz_nm_sha256=_digest(xyz.astype("<f8")),target_sha256=_digest(target),
                roi_sha256=_digest(roi),validity_sha256=_digest(source.valid),
                anchors=anchors,rms_nm=rms_nm)
