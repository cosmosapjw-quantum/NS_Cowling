"""Tests of independent mathematical identities and source interoperability."""
from pathlib import Path
import importlib.util,json,tempfile,unittest
import numpy as np
from scipy.linalg import eigvals,expm
from compose_eos.rkte_memory_response import acoustic_expansion,modal_memory,full_matrix,self_check
from compose_eos.rkte_relaxation_certificate import verify

BASE=Path(__file__).resolve().parents[2]/'validation/rkte_internal12'
MAT=BASE/'material'

class Internal12Tests(unittest.TestCase):
    def test_scalar_independent_characteristic_polynomials(self):
        result=self_check()
        self.assertLess(result['scalar_polynomial_max_error'],1e-12)
        self.assertGreater(result['stable_material_unstable_coupled_max_real'],0)

    def test_second_order_frequency_and_rate_parity(self):
        m=k=np.ones((1,1));c=np.array([[-.4]]);d=np.array([[.3]]);l=np.array([[-2.]])
        lam,v,z,a,b=acoustic_expansion(m,k,c,d,l,c=3.)
        errors=[]
        for rate in [.02,.04,.08]:
            roots=np.roots([1,2*rate,9,9*rate*(2-.12)])
            w=roots[np.argmax(roots.imag)]
            errors.append(abs(w.real-rate*a[0])/rate**3)
            self.assertLess(abs(w.imag-(z+rate*a+rate**2*b)[0].imag),1e-6)
        self.assertLess(max(errors)/min(errors),1.02)

    def test_singular_material_response_and_coordinate_change(self):
        m=np.eye(2);k=np.diag([3.,7.]);c=np.array([[.2,-.3],[.7,.1]])
        d=np.array([[.4,.6],[-.1,.2]]);l=np.array([[0.,1.],[0.,-2.]])
        lam,v,*_=acoustic_expansion(m,k,c,d,l,c=1.)
        s=np.diag([1000.,.03]);si=np.diag(1/np.diag(s))
        x,r=modal_memory(2j,.1,v,lam,c,d,l)
        y,q=modal_memory(2j,.1,v,lam,c@si,s@d,s@l@si)
        np.testing.assert_allclose(x,y,rtol=1e-13,atol=1e-14)
        np.testing.assert_allclose(r,q,rtol=1e-12,atol=1e-14)

    def test_supplied_stellar_blocks(self):
        source=np.load(BASE/'data/stellar_blocks_0_20_40ms.npz')
        np.testing.assert_array_equal(source['times'],[0,.02,.04])
        m,k,c,d,l=(source[x][0] for x in ['M','K','C','D','L'])
        lam,v,z,a,b=acoustic_expansion(m,k,c,d,l)
        self.assertAlmostEqual(z[0].imag/(2*np.pi),2526.4247978,places=6)
        eigen=eigvals(full_matrix(m,k,c,d,l,1.))
        acoustic=eigen[np.argmin(abs(eigen-z[0]))]
        self.assertLess(abs(acoustic.real-a[0]),6e-9)
        self.assertLess(abs(acoustic.imag-(z[0]+b[0]).imag),3e-10)

    def test_fixed_continuum_certificate(self):
        record=verify(MAT/'data/gfz_fs1.json',MAT/'certificate.json',MAT/'interval_partition.json',precision=60)
        self.assertEqual(record['status'],'verified')
        self.assertEqual(record['reported_public_upper_Pa'],'1.824603')

    def test_certificate_rejects_negative_solvent(self):
        cert=json.loads((MAT/'certificate.json').read_text());cert['witness_solvent_normalized']='-0.000001'
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'bad.json';p.write_text(json.dumps(cert))
            with self.assertRaises(AssertionError):verify(MAT/'data/gfz_fs1.json',p,MAT/'interval_partition.json')

    def test_passive_reactive_mode_is_not_completely_monotone(self):
        a,w=1.,3.;l=np.array([[a,-w],[w,a]]);t=np.pi/w;b=np.array([1.,0.])
        self.assertTrue(np.all(np.linalg.eigvalsh((l+l.T)/2)>0))
        self.assertLess(b@expm(-t*l)@b,0.)

    def test_two_rate_difference_identity(self):
        a,b,r,s=1.2,.8,600.,140.;z=1j*np.geomspace(1,1e5,111)
        h2=a*z/(z+r)+b*z/(z+s);le=(a+b)/(a/r+b/s);h1=(a+b)*z/(z+le)
        identity=-a*b*(r-s)**2*z*z/((z+r)*(z+s)*(a*s*(z+r)+b*r*(z+s)))
        np.testing.assert_allclose(h2-h1,identity,rtol=1e-11,atol=1e-13)

if __name__=='__main__':unittest.main()
