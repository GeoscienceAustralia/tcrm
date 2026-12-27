import os
import sys
import unittest
import pickle
from tests import NumpyTestCase

from wind.windmodels import *

try:
    from . import pathLocate
except:
    from tests import pathLocate

# Add parent folder to python path
unittest_dir = pathLocate.getUnitTestDirectory()
sys.path.append(pathLocate.getRootDirectory())

class TestWindVelocity(NumpyTestCase.NumpyTestCase):

    def setUp(self):
        self.cLon = 158.17
        self.cLat = -20.13
        self.pCentre = 95330.
        self.pEnv = 101445.0
        self.rMax = 50000.
        self.rMax2 = 90000.
        self.beta = 1.7
        self.beta1 = 1.7
        self.beta2 = 1.3
        self.vFm = 10.
        self.thetaFm = 70. * np.pi / 180.
        self.thetaMax = 70. * np.pi / 180.

        pkl_file = open(os.path.join(
            unittest_dir, 'test_data', 'windProfileTestData.pkl'), 'rb')
        self.R = pickle.load(pkl_file)
        self.lam = pickle.load(pkl_file)
        self.test_wP_rankine = pickle.load(pkl_file)
        self.test_wP_jelesnianski = pickle.load(pkl_file)
        self.test_wP_holland = pickle.load(pkl_file)
        self.test_wP_willoughby = pickle.load(pkl_file)
        self.test_wP_powell = pickle.load(pkl_file)
        pkl_file.close()

    def testRankine(self):
        """Test Rankine radial profile"""
        profile = RankineWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        V = profile.velocity(self.R)
        self.numpyAssertAlmostEqual(V, self.test_wP_rankine)

    def testJelesnianski(self):
        """Test Jelesnianski radial profile"""
        profile = JelesnianskiWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        V = profile.velocity(self.R)
        self.numpyAssertAlmostEqual(V, self.test_wP_jelesnianski)

    def testHolland(self):
        """Test Holland radial profile"""
        profile = HollandWindProfile(self.cLat, self.cLon, self.pEnv,
                                     self.pCentre, self.rMax, self.beta)
        V = profile.velocity(self.R)
        self.numpyAssertAlmostEqual(V, self.test_wP_holland,
                                    prec=1.0000000000000001e-004)

    def testWilloughby(self):
        """Test Willoughby radial profile"""
        profile = WilloughbyWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        V = profile.velocity(self.R)
        self.numpyAssertAlmostEqual(V, self.test_wP_willoughby,
                                    prec=1.0000000000000001e-004)

    def testPowell(self):
        """Test Powell radial profile"""
        profile = PowellWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        V = profile.velocity(self.R)
        self.numpyAssertAlmostEqual(V, self.test_wP_powell,
                                    prec=1.0000000000000001e-004)

    def testDoubleHolland(self):
        """Test Double Holland radial profile"""
        profile = DoubleHollandWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax,
            self.beta1, self.beta2, self.rMax2)
        V = profile.velocity(self.R)
        # This grid lies wholly inside the core. Check the cubic from
        # its boundary conditions, independent of the sampled maximum.
        r = self.rMax
        x = self.R / r
        nu = (self.rMax2 / r) ** self.beta2
        g = (self.beta1 * profile.dp1 / np.e +
             self.beta2 * profile.dp2 * nu * np.exp(-nu)) / profile.rho
        edge = -np.sqrt(g + (r * profile.f / 2.) ** 2) - r * abs(profile.f) / 2.
        expected = (edge * (1 - (1 - x) ** 3) -
                    profile.secondDerivative() * x * (r - self.R) ** 2 / 2.)
        np.testing.assert_allclose(V, expected, atol=1.e-12)

class TestWindField(NumpyTestCase.NumpyTestCase):

    def setUp(self):
        self.cLon = 158.17
        self.cLat = -20.13
        self.pCentre = 95330.
        self.pEnv = 101445.0
        self.rMax = 50000.
        self.rMax2 = 90000.
        self.beta = 1.7
        self.beta1 = 1.7
        self.beta2 = 1.3
        self.vFm = 10.
        self.thetaFm = 70. * np.pi / 180.
        self.thetaMax = 70. * np.pi / 180.
        self.profile = HollandWindProfile(self.cLat, self.cLon, self.pEnv,
                                          self.pCentre, self.rMax, self.beta)
        pkl_file = open(os.path.join(unittest_dir, 'test_data',
                        'windFieldTestData.pkl'), 'rb')
        self.R = pickle.load(pkl_file)
        self.lam = pickle.load(pkl_file)
        self.test_kepert_Ux = pickle.load(pkl_file)
        self.test_kepert_Vy = pickle.load(pkl_file)
        self.test_mcconochie_Ux = pickle.load(pkl_file)
        self.test_mcconochie_Vy = pickle.load(pkl_file)
        self.test_hubbert_Ux = pickle.load(pkl_file)
        self.test_hubbert_Vy = pickle.load(pkl_file)
        pkl_file.close()

    def test_Kepert(self):
        print(self.R.mean(), self.R.shape)
        print(self.lam.mean(), self.lam.shape)
        windField = KepertWindField(self.profile)
        Ux, Vy = windField.field(self.R, self.lam, self.vFm, self.thetaFm, self.thetaMax)
        self.numpyAssertAlmostEqual(Ux, self.test_kepert_Ux)
        self.numpyAssertAlmostEqual(Vy, self.test_kepert_Vy)

    def test_McConochie(self):

        windField = McConochieWindField(self.profile)
        Ux, Vy = windField.field(self.R, self.lam, self.vFm, self.thetaFm,
                                 self.thetaMax)
        self.numpyAssertAlmostEqual(Ux, self.test_mcconochie_Ux)
        self.numpyAssertAlmostEqual(Vy, self.test_mcconochie_Vy)

    def test_Hubbert(self):

        windField = HubbertWindField(self.profile)
        Ux, Vy = windField.field(self.R, self.lam, self.vFm, self.thetaFm,
                                 self.thetaMax)
        self.numpyAssertAlmostEqual(Ux, self.test_hubbert_Ux)
        self.numpyAssertAlmostEqual(Vy, self.test_hubbert_Vy)

def check_vorticity(profile, r):
    """Differentiate signed velocity away from profile joins."""
    h = r * 1.e-5
    dv = (profile.velocity(r + h) - profile.velocity(r - h)) / (2 * h)
    np.testing.assert_allclose(profile.vorticity(r), profile.velocity(r) / r + dv,
                               rtol=1.e-7, atol=1.e-12)


class TestWindVorticity(NumpyTestCase.NumpyTestCase):

    def setUp(self):
        self.cLon = 158.17
        self.cLat = -20.13
        self.pCentre = 95330.
        self.pEnv = 101445.0
        self.rMax = 50000.
        self.rMax2 = 90000.
        self.beta = 1.7
        self.beta1 = 1.7
        self.beta2 = 1.3
        self.vFm = 10.
        self.thetaFm = 70. * np.pi / 180.
        self.thetaMax = 70. * np.pi / 180.
        self.profile = HollandWindProfile(self.cLat, self.cLon, self.pEnv,
                                          self.pCentre, self.rMax, self.beta)

        pkl_file = open(os.path.join(unittest_dir, 'test_data',
                        'vorticityTestData.pkl'), 'rb')
        self.R = pickle.load(pkl_file)
        self.lam = pickle.load(pkl_file)
        pickle.load(pkl_file)  # obsolete rankine vorticity
        pickle.load(pkl_file)  # obsolete jelesnianski vorticity
        self.test_vorticity_holland = pickle.load(pkl_file)
        self.test_vorticity_willoughby = pickle.load(pkl_file)
        pickle.load(pkl_file)  # obsolete doubleHolland vorticity
        self.test_vorticity_powell = pickle.load(pkl_file)
        pkl_file.close()

    def testRankine(self):
        profile = RankineWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        check_vorticity(profile, self.R)

    def testJelesnianski(self):
        profile = JelesnianskiWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        check_vorticity(profile, self.R)

    def testHolland(self):
        profile = HollandWindProfile(self.cLat, self.cLon, self.pEnv,
                                     self.pCentre, self.rMax, self.beta)
        Z = profile.vorticity(self.R)
        self.numpyAssertAlmostEqual(Z, self.test_vorticity_holland)

    def testWilloughby(self):
        profile = WilloughbyWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        profile.beta = 1.0036 + 0.0173 * profile.vMax - \
            0.0313 * np.log(self.rMax) + 0.0087 * np.abs(self.cLat)
        Z = profile.vorticity(self.R)
        self.numpyAssertAlmostEqual(Z, self.test_vorticity_willoughby)

    def testDoubleHolland(self):
        profile = DoubleHollandWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax,
            self.beta1, self.beta2, self.rMax2)
        check_vorticity(profile, self.R)

    def testPowell(self):
        profile = PowellWindProfile(
            self.cLat, self.cLon, self.pEnv, self.pCentre, self.rMax)
        Z = profile.vorticity(self.R)
        self.numpyAssertAlmostEqual(Z, self.test_vorticity_powell)


class TestProfileDerivatives(unittest.TestCase):
    """Check signed vorticity independently of the old pickle values."""

    def test_radial_derivative(self):
        for lat in (-15., 15.):
            args = (lat, 130., 100800., 96000., 30000.)
            profiles = [
                JelesnianskiWindProfile(*args),
                RankineWindProfile(*args),
                DoubleHollandWindProfile(*args, 1.3, 1.2, 150000.),
                DoubleHollandWindProfile(lat, 130., 100800., 99800.,
                                         30000., 1.3, 1.2, 150000.),
                NewHollandWindProfile(*args),
                NewHollandWindProfile(*args, 180000.),
            ]
            # Stay off the join. Perturb the radii on a two-dimensional grid.
            r = np.array([[2000., 15000., 29700.], [30300., 90000., 250000.]])
            for p in profiles:
                with self.subTest(model=type(p).__name__, lat=lat, dp=p.dP):
                    check_vorticity(p, r)

    def test_rankine_inner_limit(self):
        p = RankineWindProfile(-15., 130., 100800., 96000., 30000.)
        r = np.array([0., p.rMax, 4 * p.rMax])
        expected = -p.vMax / p.rMax * np.array([2., 2., 0.0625])
        np.testing.assert_allclose(p.vorticity(r), expected)

    def test_double_holland_core_is_local(self):
        p = DoubleHollandWindProfile(-15., 130., 100800., 96000.,
                                     30000., 1.3, 1.2, 150000.)
        r = np.array([15000., 30000., 30000.001, 100000.])
        for fn in (p.velocity, p.vorticity):
            np.testing.assert_allclose(fn(r[:1]), fn(r)[:1])
        np.testing.assert_allclose(p.velocity(r)[1], p.velocity(r)[2])
        np.testing.assert_allclose(p.vorticity(r)[1], p.velocity(r)[1] / p.rMax)

    def test_new_holland_kepert(self):
        for lat in (-15., 15.):
            p = NewHollandWindProfile(lat, 130., 100800., 96000., 30000.)
            r = np.array([1.e-30, 15000., 30000., 60000., 150000.])
            v = p.velocity(r)
            np.testing.assert_allclose(abs(v[-1]), 17.)
            np.testing.assert_allclose(abs(v[2]), p.vMax)
            np.testing.assert_allclose(p.vorticity(r)[2], v[2] / p.rMax)
            field = KepertWindField(p).field(r, np.zeros_like(r), 5., 0.)
            self.assertTrue(np.isfinite(field).all())


if __name__ == "__main__":
    testSuite = unittest.makeSuite(TestWindVelocity, 'test')
    unittest.TextTestRunner(verbosity=2).run(testSuite)

    #testSuite = unittest.makeSuite(TestWindVorticity, 'test')
    #unittest.TextTestRunner(verbosity=2).run(testSuite)

    #testSuite = unittest.makeSuite(TestWindField, 'test')
    #unittest.TextTestRunner(verbosity=2).run(testSuite)
