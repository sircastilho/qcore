"""Dimensionless surface preference controls, independent of experimental fitting."""
from dataclasses import dataclass
import numpy as np


def _array(x):
    a = np.asarray(x)
    if a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        raise ValueError("Expected finite real values.")
    return a.astype(float, copy=False)


@dataclass(frozen=True)
class Surface:
    """Uniform signed charge and uniform or Gaussian hydrophobic preference."""
    charge: float = 0.
    hydrophobicity: float = 0.
    center_nm: tuple | None = None
    sigma_nm: float | None = None
    decay_nm: float = .5

    def __post_init__(self):
        if _array([self.charge,self.hydrophobicity,self.decay_nm]).shape != (3,):
            raise ValueError("Scalar surface properties required.")
        if not -1 <= self.charge <= 1 or not 0 <= self.hydrophobicity <= 1 or self.decay_nm <= 0:
            raise ValueError("Charge in [-1,1], hydrophobicity in [0,1] and positive decay required.")
        if (self.center_nm is None) != (self.sigma_nm is None):
            raise ValueError("Specify both patch center and width.")
        if self.center_nm is not None:
            center = _array(self.center_nm)
            if center.shape != (2,) or _array(self.sigma_nm).ndim or self.sigma_nm <= 0:
                raise ValueError("Expected xy center and positive Gaussian width.")
            object.__setattr__(self,"center_nm",tuple(map(float,center)))


def score(xyz_nm, areas, hydrophobic, charges, surface, *, iou=0., weights=(1.,1.,1.)):
    """Score exposed sites. z is nonnegative clearance from the supporting plane."""
    xyz,area,h,q,w=map(_array,(xyz_nm,areas,hydrophobic,charges,weights))
    if xyz.ndim!=2 or xyz.shape[1]!=3 or any(a.shape!=(len(xyz),) for a in (area,h,q)):
        raise ValueError("Expected N by 3 positions and N aligned site attributes.")
    if np.any(xyz[:,2]<0) or np.any(area<0) or not 0<area.sum()<np.inf:
        raise ValueError("Require nonnegative gaps and exposed areas with positive finite sum.")
    if np.any((h<0)|(h>1)) or np.any(abs(q)>1):
        raise ValueError("Invalid hydrophobic or signed site labels.")
    if _array(iou).ndim or not 0<=iou<=1 or w.shape!=(3,) or np.any(w<0):
        raise ValueError("Expected IoU in [0,1] and three nonnegative weights.")
    contact=(area/area.sum())*np.exp(-xyz[:,2]/surface.decay_nm)
    patch=1.
    if surface.center_nm is not None:
        dist=(xyz[:,:2]-surface.center_nm)/surface.sigma_nm
        patch=np.exp(-.5*(dist**2).sum(axis=1))
    hydro=surface.hydrophobicity*np.dot(contact,h*patch)
    electric=-surface.charge*np.dot(contact,q)
    return dict(total=float(w@[iou,hydro,electric]),hydrophobic=float(hydro),
                electrostatic=float(electric),iou=float(iou))
