"""Discrete log-rate derivative of a simple outgoing pole in the V chart."""
import math

import numpy as np

from compose_modes import same_star as ss
from validation.reference import check_joined_gr as gr
from validation.reference.modal_kernel import require


def transfer_pullback(m, change, start, covector):
    """Complex bilinear contractions with the left SVD vector already conjugated."""
    a = gr.gr._A
    lhs = np.eye(8)-(a[None, :, None, :, None]*m[:, :, :, None, :]).reshape(-1, 8, 8)
    stages = np.linalg.solve(lhs, m.reshape(-1, 8, 4)).reshape(-1, 2, 4, 4)
    transfer = np.eye(4)+.5*stages.sum(axis=1)
    forward = np.empty((len(m), 4), complex)
    reverse = np.empty_like(forward)
    for i, step in enumerate(transfer):
        forward[i] = start
        start = step@start
    for i in reversed(range(len(m))):
        reverse[i] = covector
        covector = covector@transfer[i]
    # δK = (I - M A)^-1 δM (I + A K), with M already multiplied by the step.
    dual = np.linalg.solve(lhs.transpose(0, 2, 1), .5*np.tile(reverse, 2)[..., None])
    states = np.eye(4)+np.einsum("ij,njkl->nikl", a, stages)
    local = np.einsum("nij,nijk,nk->ni", dual.reshape(-1, 2, 4),
                      change@states, forward)
    return local, covector


class ParentGrid(gr.JoinedGrid):
    """Retain the parent of each of the four atoms at every stage."""
    def _spectrum(self, rate, h, lapse):
        knots = np.asarray(rate)[:, 0]
        j = np.clip(np.searchsorted(knots, h, side="right"), 1, len(knots)-1)
        self.parent = np.stack((j-1, j-1, j, j), axis=-1)
        self.size = len(knots)
        return super()._spectrum(rate, h, lapse)

    def pullback(self, w, start, covector):
        require(self.fraction == 1., "derivatives require the full reaction rate")
        q = self.beta/(self.beta-1j*w)
        v = (self.weights*q).sum(axis=-1)[..., None, None]
        a, b, c = self.frozen
        d, e, f = self.change
        change = d+w*w*e+f/(w*w)
        m = a+w*w*b+c/(w*w)+v*change
        local, entrance = transfer_pullback(m, change, start, covector)
        out = np.zeros(self.size, complex)
        np.add.at(out, self.parent, local[..., None]*self.weights*q*(1-q))
        return out, entrance


class GradientDisk(gr.gr._ReactiveDisk):
    """The two grids of the JoinedDisk also retain atom parents here."""
    def __init__(self, star, profile, controls):
        require(controls["chart"] == "V", "V chart required")
        self.method = controls["method"]
        self.op = ss.LowFrequencyPolar(star, "frozen_composition", 2)
        self.eq = ss.LowFrequencyPolar(star, "equilibrated", 2)
        self.ext = ss.ExteriorProblem.from_background(star, 2, "polar")
        self.center = controls["center"]*self.op.R
        self.hs = controls["surface"]*star.central_h
        h0 = star.state_at_radius(self.center).h
        hm = star.central_h*controls["match"]
        args = self.op, self.eq
        self.left = ParentGrid(*args, h0, hm, profile, controls)
        self.right = ParentGrid(*args, self.hs, hm, profile, controls)
        require(profile[-1][0] == star.central_h, "profile misses the centre")
        self.beta, self.weights = gr.JoinedGrid._spectrum(
            profile, star.central_h, math.exp(star.state_at_radius(0.).Phi))
        self.scale = ss.C_KM/star.mass_geom_km
        self.cache = {}
        self.k0 = None

    def derivative(self, row):
        """Angular frequency response per common log mobility at each knot."""
        omega = complex(math.tau*row["frequency_hz"], row["omega_imag_rad_s"])
        k = omega/self.scale
        require(self.k0 == row["disk_center_hz"]/(self.scale/math.tau), "different disk")
        mat = self.matrix(k)
        scale = np.linalg.norm(mat, axis=0)
        u, s, vh = np.linalg.svd(mat/scale)
        lhs, coef = u[:, -1].conj(), vh[-1].conj()/scale
        require(s[-1]/s[0] < 1e-7 and s[-1] < 1e-4*s[-2], "ambiguous null line")
        y, outer, _ = self._frames(k)
        w = self.op.frequency(omega)
        left, entrance = self.left.pullback(w, y@coef[:2], lhs[:4])
        right, _ = self.right.pullback(w, outer@coef[2:], -lhs[:4])
        # The analytic centre expansion uses the last material knot only.
        q = self.beta/(self.beta-1j*omega)
        jump = (self.eq.low_center_basis(omega, self.center)
                -self.op.low_center_basis(omega, self.center))
        left[-1] += (self.weights@(q*(1-q)))*(entrance@jump@coef[:2])

        def slope(h):
            return (lhs@(self.matrix(k+h)-self.matrix(k-h))@coef)/(2*h)
        h = abs(k)*1e-5
        d, half, rotated = slope(h), slope(h/2), slope(1j*h)
        err = max(abs(d/half-1), abs(rotated/d-1))
        require(err < 1e-5, "unstable frequency derivative")
        jet = -self.scale*(left+right)/((4*half-d)/3)
        require(np.isfinite(jet).all(), "invalid sensitivity")
        return omega, jet, float(err)
