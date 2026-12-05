"""Frozen finite-inertia material response, with coordinate-invariant diagnostics.

qddot + c^2 M^{-1}(K q + C u) = 0, udot = rate*(D q + L u).
Time is seconds; c=299792.458 km/s when the mechanics use geometric km.
This module does not supply radiation, multi-lepton EOS, or stellar closure.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, eigvals

CK = 299792.458


def acoustic_expansion(M, K, C, D, L, c=CK):
    """Return z = i*w + rate*a + rate**2*b + O(rate**3).

    Requires real arrays, SPD M, positive simple generalized eigenvalues of K.
    No inverse or stability assumption on L is needed.
    a is real and b is pure imaginary. Real damping error starts at rate**3.
    """
    lam, V = eigh(K, M)
    if np.any(lam <= 0):
        raise ValueError('positive frozen stiffness is required')
    gap = abs(lam[:, None] - lam[None, :])
    np.fill_diagonal(gap, np.inf)
    if np.min(gap / np.maximum(lam[:, None], lam[None, :])) < 1e-9:
        raise ValueError('degenerate modes require a subspace perturbation')
    A, B = V.T @ C @ D @ V, V.T @ C @ L @ D @ V
    z0 = 1j*c*np.sqrt(lam)
    a = np.diag(A)/(2*lam)
    b = np.empty_like(z0)
    for j in range(len(lam)):
        k = np.arange(len(lam)) != j
        mixing = np.sum(A[j, k]*A[k, j]/(lam[k]-lam[j]))
        b[j] = (B[j, j]-mixing-3*lam[j]*a[j]**2)/(2*z0[j]*lam[j])
    return lam, V, z0, a, b


def modal_memory(z, rate, V, lam, C, D, L):
    """M-normalized and K-scaled exact self-energy and first-term remainder.

    These mechanical operators are unchanged by u -> S u for any
    nonsingular S. In contrast, the Euclidean norm of L is not invariant.
    """
    kernel = rate*np.linalg.solve(z*np.eye(len(L))-rate*L, D)
    exact = V.T@C@kernel@V
    leading = (rate/z)*(V.T@C@D@V)
    scale = 1/np.sqrt(lam)
    return scale[:, None]*exact*scale, scale[:, None]*(exact-leading)*scale


def full_matrix(M, K, C, D, L, rate, c=CK):
    """Balanced real first-order generator; the frozen velocity is scaled."""
    k, n = len(M), len(L)
    wref = c*np.sqrt(eigh(K, M, eigvals_only=True)[0])
    J = np.zeros((2*k+n, 2*k+n))
    J[:k, k:2*k] = np.eye(k)*wref
    J[k:2*k, :k] = -c*c/wref*np.linalg.solve(M, K)
    J[k:2*k, 2*k:] = -c*c/wref*np.linalg.solve(M, C)
    J[2*k:, :k] = rate*D
    J[2*k:, 2*k:] = rate*L
    return J


def analyse_blocks(path):
    path = Path(path)
    src = np.load(path)
    out = {'source':str(path), 'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
           'scope':'frozen supplied reduced blocks only', 'snapshots':[]}
    for i in (0, len(src['times'])//2, len(src['times'])-1):
        M,K,C,D,L = [src[key][i] for key in ('M','K','C','D','L')]
        lam,V,z0,a,b = acoustic_expansion(M,K,C,D,L)
        rates = []
        for rate in (0.5, 1., 2., 4., 8.):
            eigen = eigvals(full_matrix(M,K,C,D,L,rate))
            roots = np.array([eigen[np.argmin(abs(eigen-z))] for z in z0])
            series = z0+rate*a+rate*rate*b
            rates.append({'rate':rate,'roots_real':roots.real.tolist(),
                          'roots_imag':roots.imag.tolist(),
                          'real_error':(roots.real-rate*a).tolist(),
                          'imag_error':(roots.imag-series.imag).tolist()})
        z = z0[0]
        sig,rem = modal_memory(z,1,V,lam,C,D,L)
        # Unit change only, not a new physical constitutive model.
        S = np.diag(np.r_[np.full(len(L)//2,1000.),np.ones(len(L)-len(L)//2)])
        Si = np.diag(1/np.diag(S))
        sig2,rem2 = modal_memory(z,1,V,lam,C@Si,S@D,S@L@Si)
        Le = eigvals(L)
        J = full_matrix(M,K,C,D,L,1)
        Je = eigvals(J)
        out['snapshots'].append({
            'time_s':float(src['times'][i]),'omega':z0.imag.tolist(),
            'decay_first':a.tolist(),'frequency_second_rad_s':b.imag.tolist(),
            'rate_scan':rates,'L_norm':float(np.linalg.norm(L,2)),
            'L_rescaled_norm':float(np.linalg.norm(S@L@Si,2)),
            'memory_stiffness_norm':float(np.linalg.norm(sig,2)),
            'leading_remainder_norm':float(np.linalg.norm(rem,2)),
            'memory_coordinate_error':float(np.linalg.norm(sig-sig2,2)/np.linalg.norm(sig,2)),
            'remainder_coordinate_error':float(np.linalg.norm(rem-rem2,2)/np.linalg.norm(rem,2)),
            'L_small_eigen_count_1e_8_s':int(np.sum(abs(Le)<1e-8)),
            'full_small_eigen_count_1e_8_s':int(np.sum(abs(Je)<1e-8)),
            'L_singular_values':np.linalg.svd(L,compute_uv=False).tolist(),
            'L_max_real':float(np.max(Le.real)),
            'full_max_real':float(np.max(Je.real))})
    return out


def self_check():
    # A neutral internal generator is allowed; use exact cubic roots as an
    # independent scalar comparator. Three roots include the slow material mode.
    errors=[]
    for ell in (0.,-2.):
        M=K=np.ones((1,1));C=np.array([[-.4]]);D=np.array([[.3]]);L=np.array([[ell]])
        lam,V,z0,a,b=acoustic_expansion(M,K,C,D,L,c=3.)
        for rate in (0.01,.02,.04):
            J=full_matrix(M,K,C,D,L,rate,c=3.)
            roots=eigvals(J)
            poly=np.roots([1,-rate*ell,9,rate*9*(-ell-.12)])
            err=max(min(abs(x-poly)) for x in roots)
            assert err<1e-11
            zp=roots[np.argmin(abs(roots-z0[0]))]
            zn=eigvals(full_matrix(M,K,C,D,L,-rate,c=3.))
            zm=zn[np.argmin(abs(zn-z0[0]))]
            assert abs(zm+zp.conjugate())<1e-11
            errors.append(float(err))
    # Stable material L alone does not imply acoustic damping.
    eig=eigvals(full_matrix(M,K,np.ones((1,1)),np.ones((1,1)),-np.ones((1,1)),.1,c=1.))
    assert max(eig.real)>0
    return {'scalar_polynomial_max_error':max(errors),
            'stable_material_unstable_coupled_max_real':float(max(eig.real)),
            'cases':6}


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('blocks',nargs='?')
    parser.add_argument('--output')
    a=parser.parse_args()
    result={'self_check':self_check()}
    if a.blocks:result['blocks']=analyse_blocks(a.blocks)
    txt=json.dumps(result,indent=2)
    if a.output:Path(a.output).write_text(txt+'\n')
    else:print(txt)
