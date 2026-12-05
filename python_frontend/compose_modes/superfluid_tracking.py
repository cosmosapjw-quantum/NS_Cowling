"""Conservative l=0 two-current variational reduction on a smooth n=1 KR star.

x=r/R, lambda=(omega R/c)^2. See artifacts/full_gr/G26/tracking/README.md
for the constituent-current, chemical and metric terms and endpoint conventions.
"""
from dataclasses import dataclass
import math

import numpy as np
from scipy.linalg import cholesky, eigh

from .radial import C_KM, KRPolytrope, RadialProblem


@dataclass
class RadialCurrentPencil:
    fluid: np.ndarray
    chemical: np.ndarray
    inertia: np.ndarray
    n_per_current: int
    sound_speed2_center: float
    proton_surface: float
    composition_slope: float
    relative_inertia: float
    scale_hz: float

    def max_speed2(self, susceptibility):
        # In the prescribed KR n=1 star chi, Y(1-Y), and n*dY/dn increase
        # toward the center. All entries of the sign-reflected acoustic matrix
        # are nonnegative; its Perron root is largest there.
        y = self.proton_surface + self.composition_slope
        z = math.sqrt(y * (1 - y) / self.relative_inertia)
        a = np.array([self.composition_slope, -z])
        c = np.diag([1., 0.]) + susceptibility * np.outer(a, a)
        return float(self.sound_speed2_center * np.linalg.eigvalsh(c)[-1])

    def solve(self, susceptibility, modes=3):
        if not np.isfinite(susceptibility) or susceptibility <= 0 or self.max_speed2(susceptibility) > 1:
            raise ValueError("nonpositive susceptibility or superluminal local wave speed")
        if type(modes) is not int or not 1 <= modes < len(self.inertia):
            raise ValueError("invalid mode count")
        stiffness = self.fluid + susceptibility * self.chemical
        scaling = 1 / np.sqrt(self.inertia.diagonal())
        def scaled(a):
            return scaling[:, None] * a * scaling
        values, eigvec = eigh(scaled(stiffness), scaled(self.inertia),
                              subset_by_index=[0, modes-1], driver="gvx")
        eigvec *= scaling[:, None]
        if np.any(values<=0):
            raise ValueError("not on the positive-frequency stable sequence")
        n = self.n_per_current
        parts = eigvec[:n].T @ self.inertia[:n,:n] @ eigvec[:n]
        # Cholesky defines one fixed metric on this susceptibility path.
        weighted = cholesky(self.inertia, lower=False) @ eigvec
        defects = stiffness @ eigvec - (self.inertia @ eigvec) * values
        residuals = np.linalg.norm(defects,axis=0) / (
            np.linalg.norm(stiffness @ eigvec,axis=0) + np.linalg.norm((self.inertia @ eigvec)*values,axis=0))
        return dict(lambda_values=values, hz=np.sqrt(values)*self.scale_hz,
                    coefficients=eigvec, weighted=weighted, residuals=residuals,
                    co_fraction=np.diag(parts), speed2_max=self.max_speed2(susceptibility))


def radial_current_pencil(star, cells=64, *, proton_surface=.10, composition_slope=.22,
                          relative_inertia=1.3):
    """Linear elements for zeta=x³u and relative flux eta=x³(1-x)v."""
    if not isinstance(star.eos,KRPolytrope) or star.eos.index!=1 or star.crossings:
        raise ValueError("requires smooth KR energy-density n=1 star")
    if type(cells) is not int or not 12<=cells<=256:
        raise ValueError("bounded radial resolution required")
    if not (0<proton_surface<.5 and 0<=composition_slope<.5-proton_surface
            and np.isfinite(relative_inertia) and relative_inertia>0):
        raise ValueError("invalid composition or entrainment kinetic form")
    radial=RadialProblem(star,"equilibrated")
    center=star.state_at_enthalpy(star.central_h)
    n=cells+1
    mass=np.zeros((2*n,2*n)); fluid=np.zeros_like(mass); chem=np.zeros_like(mass)
    points, weights=np.polynomial.legendre.leggauss(8)
    for cell in range(cells):
        ids=np.array([cell,cell+1,cell+n,cell+n+1])
        block=np.ix_(ids,ids)
        for xi, weight in zip(points,weights):
            t=(1+xi)/2; x=(cell+t)/cells
            shape=np.array([1-t,t]); deriv=np.array([-cells,cells])
            z=x**3*shape; dz=x**3*deriv+3*x*x*shape
            eta=(1-x)*z; deta=(1-x)*dz-z
            q=star.state_at_radius(float(x*star.radius_km))
            P,Q,W=radial.coeff(q)
            g=composition_slope*q.n/center.n; y=proton_surface+g
            C=math.exp(-q.Lambda-q.Phi)*center.n/q.n
            dvol=weight/(2*cells)
            compression=np.r_[-g*dz,C*deta]
            chem[block]+=P*dvol*np.outer(compression,compression)
            baryon=ids[:2]; relative=ids[2:]
            fluid[np.ix_(baryon,baryon)]+=dvol*(P*np.outer(dz,dz)-Q*np.outer(z,z))
            mass[np.ix_(baryon,baryon)]+=W*dvol*np.outer(z,z)
            mass[np.ix_(relative,relative)]+=W*dvol*relative_inertia*C*C/(y*(1-y))*np.outer(eta,eta)
    return RadialCurrentPencil(fluid,chem,mass,n,center.chi_eq,proton_surface,composition_slope,
                               relative_inertia,C_KM/(2*math.pi*star.radius_km))


def energy_partition(pencil, susceptibility, result, index):
    """Cycle-averaged contributions in units of total conserved mode energy."""
    v = result["coefficients"][:,index]
    k = pencil.fluid + susceptibility * pencil.chemical
    n = pencil.n_per_current
    b, s = v[:n], v[n:]
    lam = result["lambda_values"][index]
    kinetic = float(result["co_fraction"][index])
    # v^T M v = 1, and v^T K v = lambda. Keep the mixed chemical
    # contribution separate instead of assigning it to either current.
    return dict(kinetic_co=.5*kinetic, kinetic_counter=.5*(1-kinetic),
                potential_co=float(b @ k[:n,:n] @ b)/(2*lam),
                potential_counter=float(s @ k[n:,n:] @ s)/(2*lam),
                mixed_chemical=float(b @ k[:n,n:] @ s)/lam)
