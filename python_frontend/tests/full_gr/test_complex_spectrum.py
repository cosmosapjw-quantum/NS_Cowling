"""G11 finite-window accounting fixtures."""
import numpy as np
import pytest

def test_double_and_pole_count():
    from compose_modes.contours import SpectralWindow, Pole, root_count
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    f=lambda z:(z-.2)**2/(z+.3)
    r=root_count(f,c,[Pole(-.3,1)],n=16)
    assert r["status"]=="COUNT_STABLE_NUMERICALLY"
    assert r["winding"]==1 and r["zero_count"]==2

def test_boundary_and_invalid_normalization():
    from compose_modes.contours import SpectralWindow, root_count, CountError
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    assert root_count(lambda z:z-1,c,n=8)["status"]=="BOUNDARY_OR_UNRESOLVED"
    with pytest.raises(CountError,match="analytic"):
        root_count(lambda z:abs(z-.2),c,n=8,analytic=False)

def test_count_and_duplicate():
    from compose_modes.contours import SpectralWindow
    from compose_modes.spectrum import solve_window
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    a=solve_window(lambda z:(z-.2)*(z+.4j),c,seeds=[.18,.21,-.39j],n=16)
    assert a.status=="COUNT_MATCHED_NUMERICALLY"
    assert sum(v["multiplicity"] for v in a.roots)==2
    assert len(a.roots)==2 and a.duplicates

def test_cluster_does_not_promote_one_candidate():
    from compose_modes.contours import SpectralWindow
    from compose_modes.spectrum import solve_window
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    # Two distinct zeros in same tile; finding one does not account for two.
    tile=SpectralWindow(.2,.1,sheet="entire_fixture")
    a=solve_window(lambda z:(z-.2)*(z-.21),c,seeds=[.2],subdisks=[tile],n=16)
    assert a.status=="INCOMPLETE_WINDOW"
    assert a.unresolved_tiles and not a.roots

def test_fail_closed_cases():
    from compose_modes.contours import SpectralWindow,root_count,CountError,Pole
    from compose_modes.spectrum import solve_window
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    assert root_count(lambda z:float("nan"),c)["status"]=="INCOMPLETE_WINDOW"
    assert root_count(lambda z:z-.1,c,budget=3)["status"]=="INCOMPLETE_WINDOW"
    assert root_count(lambda z:1/(z-1),c,[Pole(1.,1)])["status"]=="BOUNDARY_OR_UNRESOLVED"
    with pytest.raises(CountError,match="BRANCH"):
        SpectralWindow(.1-.4j,.15)
    assert solve_window(lambda z:z-.1,c,pole_registry_complete=False).status=="INCOMPLETE_WINDOW"

def test_phase_alias_guard():
    from compose_modes.contours import SpectralWindow,root_count
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    # All dyadic samples alone alias z^64 to a constant.
    r=root_count(lambda z:z**64,c,n=4)
    assert r["status"]=="INCOMPLETE_WINDOW"
    assert r["zero_count"] is None

def test_native_det_and_beyn():
    import os
    from compose_modes.spectrum import NativeMatchingKernel
    from compose_modes.contours import SpectralWindow,beyn_moments
    n=NativeMatchingKernel(os.environ["G11_NATIVE_KERNEL"])
    rng=np.random.default_rng(12)
    for k in (2,5):
        M=rng.normal(size=(k,k))+1j*rng.normal(size=(k,k))
        assert n.determinant(M)==pytest.approx(np.linalg.det(M),rel=1e-12)
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    z=beyn_moments(lambda z:np.diag([z-.2,z+.3j]),c,N=64,rank=2)
    assert min(abs(z["roots"]-.2))<1e-12 and min(abs(z["roots"]+.3j))<1e-12

def test_fixed_search_caps():
    from compose_modes.contours import SpectralWindow
    from compose_modes.spectrum import solve_window
    c=SpectralWindow(0j,1.,sheet="entire_fixture")
    a=solve_window(lambda z:z-.1,c,seeds=[.1]*3,max_seeds=2)
    assert a.status=="INCOMPLETE_WINDOW"
    assert a.unresolved_tiles[0]["reason"]=="RESOURCE_LIMIT seeds/tiles"
