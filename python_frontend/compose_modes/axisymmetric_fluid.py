"""Axisymmetric even-parity Cowling fluid block on a uniform G22 polytrope.

Coordinates are cylindrical isotropic (R,z) in packet length units. The normalized
restoring form and kinetic QR factor describe a meridional coordinate displacement.
See docs/full_gr/theory/axisymmetric_spectral_problem.md for the reduction.
"""
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import eigh, qr, solve_triangular

from .operators import C_KM


@dataclass
class FluidRitzBlock:
    stiffness: np.ndarray
    basis_factor: np.ndarray
    length_km: float

    def modes(self):
        """Return squared angular frequencies and kinetic-orthonormal columns."""
        return eigh(self.stiffness)

    def template_fractions(self, vectors):
        """Kinetic overlap squared with radial and quadrupolar affine fields."""
        templates = np.zeros((len(self.stiffness), 2))
        templates[:2] = [[1., 1.], [1., -2.]]
        metric_templates = self.basis_factor @ templates
        return (vectors.T @ metric_templates)**2 / (metric_templates**2).sum(axis=0)

    def frequency_hz(self, eigenvalue):
        if np.any(np.asarray(eigenvalue) < 0):
            raise ValueError("A negative squared frequency has no real oscillation frequency")
        return np.sqrt(eigenvalue) * C_KM / (2*np.pi*self.length_km)


def _state(bg, R, z):
    r = np.hypot(R, z)
    rho, gamma, alpha, frame = bg.potentials(r/(bg.re+r), z/r)
    lapse = np.exp((gamma+rho)/2)
    phi_metric = R**2 * np.exp(gamma-rho)
    u_time = 1/np.sqrt(lapse**2 - phi_metric*(bg.Oc-frame)**2)
    u_phi = phi_metric * u_time * (bg.Oc-frame)
    log_h = bg.Ce + np.log(u_time)
    h = np.exp(log_h)
    baryons = np.expm1(log_h)/(2*bg.K)
    meridian = np.exp(2*alpha)
    density = baryons * lapse * meridian * np.sqrt(phi_metric) * u_time
    return density, h*u_phi, h, u_time, u_phi, phi_metric, meridian


def _legendre_with_derivative(x, degree):
    values = legvander(x, degree)
    deriv = np.zeros_like(values)
    for k in range(1, degree+1):
        deriv[:, k] = k*values[:, k-1] + x*deriv[:, k-1]
    return values, deriv


def axisymmetric_cowling_block(background, degree, *, quadrature=48, gradient_step=1e-5):
    """Assemble the m=0 fixed-metric block. The pressure surface moves freely.

    Tensor-product polynomials of total degree <= degree are even in R and
    z before the vector regularity factors R or z are applied. Eigenvalues are
    omega**2 in packet units. No outgoing-boundary or spacetime block is added.
    """
    if background.law != "uniform":
        raise ValueError("Uniform rotation required for the angular-momentum reduction")
    if not isinstance(degree, (int, np.integer)) or not 0 <= degree <= 12:
        raise ValueError("degree must be an integer between 0 and 12")
    if not isinstance(quadrature, (int, np.integer)) or quadrature < max(10, 2*degree+4):
        raise ValueError("Insufficient quadrature for this basis")
    if not np.isfinite(gradient_step) or not 0 < gradient_step < .001:
        raise ValueError("Invalid dimensionless derivative step")

    q, w = leggauss(quadrature)
    theta = (q+1)*np.pi/4
    # Evaluate the free boundary at the integration angles, including near mass shedding.
    surface = np.array([background.surface_root(float(mu)) for mu in np.cos(theta)])
    r = (q[:, None]+1)*surface/2
    R = (r*np.sin(theta)).ravel()
    z = (r*np.cos(theta)).ravel()
    # dR dz = r dr dtheta; the azimuthal integral and south hemisphere cancel.
    weight = (np.outer(w,w)*np.pi/8*surface*r).ravel()
    D, ell, h, ut, uphi, gpp, gmer = _state(background,R,z)
    if np.any(D <= 0) or np.any(h <= 1):
        raise ValueError("Quadrature point outside the fluid")
    step = background.re*gradient_step
    grad_D, grad_ell = [], []
    for dR, dz in [(step,0.), (0.,step)]:
        # Stay off the axis and equator on the innermost Gauss nodes.
        shift = np.minimum(step, .25*(R if dR else z))
        dR, dz = (shift,0.) if dR else (0.,shift)
        plus = _state(background,R+dR,z+dz)
        minus = _state(background,R-dR,z-dz)
        grad_D.append((plus[0]-minus[0])/(2*shift))
        grad_ell.append((plus[1]-minus[1])/(2*shift))

    B = h*ut*(gpp+uphi**2)
    t = ut*uphi
    sound_sq = (h-1)/h
    compressibility = ut/h*(1/sound_sq-t*ell/B)
    if np.any(compressibility <= 0):
        raise ValueError("Nonpositive fluid compressibility")

    scales = (background.re, background.re*background.manifest["globals"]["axis_ratio"])
    radial, vertical = [2*(x/L)**2-1 for x,L in zip((R,z),scales)]
    P, dP = _legendre_with_derivative(radial, degree)
    Q, dQ = _legendre_with_derivative(vertical, degree)
    basis, compression, angular_momentum = [], [], []
    for order in range(degree+1):
        for i in range(order+1):
            j = order-i
            poly = P[:,i]*Q[:,j]
            dx = 4*R/scales[0]**2*dP[:,i]*Q[:,j]
            dz = 4*z/scales[1]**2*P[:,i]*dQ[:,j]
            for a,(coord,deriv) in enumerate(((R,dx),(z,dz))):
                field = coord*poly
                advection = field*grad_ell[a]
                divergence = poly+coord*deriv+field*grad_D[a]/D
                basis.append(field)
                compression.append(-divergence + t*advection/B)
                angular_momentum.append(advection)

    # Whiten the kinetic inner product before forming any quadratic products.
    # Forming the mass Gram matrix first squares the conditioning of the basis.
    weighted_basis = np.sqrt(weight*D*h*ut*gmer)[:,None]*np.column_stack(basis)
    factor = np.zeros((len(basis),len(basis)))
    for a in range(2):
        factor[a::2,a::2] = qr(weighted_basis[:,a::2], mode="economic")[1]
    if np.linalg.cond(factor)*np.finfo(float).eps > 1e-4:
        raise ValueError("Displacement basis loses rank in the kinetic inner product")

    def whitened_rows(columns, weights):
        rows = np.sqrt(weights)[:,None]*np.column_stack(columns)
        return solve_triangular(factor.T, rows.T, lower=True).T

    pressure = whitened_rows(compression, weight*D/compressibility)
    rotation = whitened_rows(angular_momentum, weight*D/B)
    stiffness = pressure.T @ pressure + rotation.T @ rotation
    return FluidRitzBlock(stiffness, factor, background.L)
