import unittest
import numpy as np
from dataclasses import replace
from models import Parameters, evolve, stellar_mdf


class PhysicsTests(unittest.TestCase):
    def test_closed_box_relation(self):
        p = Parameters(initial_z=0.002)
        h = evolve(p)
        np.testing.assert_allclose(h['metallicity'], p.initial_z-p.yield_z*np.log(h['gas_fraction']), atol=1e-14)

    def test_mass_conservation(self):
        for inflow, outflow in [(0,0),(0,2),(.6,0),(1.5,.2)]:
            h = evolve(Parameters(inflow_loading=inflow, outflow_loading=outflow))
            np.testing.assert_allclose(h['gas']+h['stars']+h['expelled'], 1+h['accreted'], rtol=1e-12)

    def test_constant_gas_and_equilibrium(self):
        p = Parameters(inflow_loading=.6, inflow_z=.002, duration=200)
        h = evolve(p)
        np.testing.assert_allclose(h['gas'], 1)
        self.assertAlmostEqual(h['metallicity'][-1], .002+.014, places=12)

    def test_metal_budget(self):
        p = Parameters(inflow_loading=.8, outflow_loading=1, initial_z=.001, inflow_z=.002)
        h = evolve(p, n=20001)
        zmid = (h['metallicity'][1:]+h['metallicity'][:-1])/2
        locked_metals = np.sum(zmid*np.diff(h['stars']))
        lost_metals = np.sum(zmid*np.diff(h['expelled']))
        available = p.initial_z+p.yield_z*h['stars'][-1]+p.inflow_z*h['accreted'][-1]
        self.assertAlmostEqual(h['gas'][-1]*h['metallicity'][-1]+locked_metals+lost_metals, available, places=8)

    def test_outflow_at_fixed_time(self):
        np.testing.assert_allclose(evolve(Parameters())['metallicity'], evolve(Parameters(outflow_loading=2))['metallicity'])

    def test_mdf_normalization(self):
        h = evolve(Parameters())
        edges = np.linspace(-8, 2, 101)
        self.assertAlmostEqual(np.sum(stellar_mdf(h, edges)*np.diff(edges)), 1)


if __name__ == '__main__':
    unittest.main()
