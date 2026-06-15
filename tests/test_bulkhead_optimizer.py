import math
import unittest
from pathlib import Path

from bulkhead_optimizer import (
    DamageCase,
    hydrostatics,
    load_model,
    polygon_properties,
    predict_bulkheads,
    solve_equilibrium,
    submerged_polygon,
    transverse_lever,
)


MODEL = Path(__file__).parents[1] / "examples" / "kcs_screening.json"


class GeometryTests(unittest.TestCase):
    def test_upright_rectangle_area_and_centroid(self):
        polygon = submerged_polygon(10.0, 8.0, 4.0, 0.0, "full")
        area, cy, cz = polygon_properties(polygon)
        self.assertAlmostEqual(area, 40.0)
        self.assertAlmostEqual(cy, 0.0)
        self.assertAlmostEqual(cz, 2.0)

    def test_half_breadth_damage_has_expected_area(self):
        polygon = submerged_polygon(10.0, 8.0, 4.0, 0.0, "port")
        area, cy, _ = polygon_properties(polygon)
        self.assertAlmostEqual(area, 20.0)
        self.assertAlmostEqual(cy, -2.5)

    def test_transverse_lever_includes_vertical_cg_separation(self):
        lever = transverse_lever(tcb=0.0, kb=1.0, tcg=0.0, kg=3.0, heel=math.radians(10.0))
        self.assertLess(lever, 0.0)


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.model = load_model(MODEL)

    def test_bulkheads_span_ship_and_have_positive_compartments(self):
        bulkheads = predict_bulkheads(self.model)
        self.assertEqual(bulkheads[0], self.model.stations[0].x)
        self.assertEqual(bulkheads[-1], self.model.stations[-1].x)
        self.assertTrue(all(right > left for left, right in zip(bulkheads, bulkheads[1:])))

    def test_full_breadth_midship_damage_converges(self):
        damage = DamageCase("test", 92.0, 115.0, "full")
        equilibrium = solve_equilibrium(self.model, damage)
        self.assertTrue(equilibrium.converged)
        self.assertTrue(math.isfinite(equilibrium.sinkage))
        volume, _, _, _ = hydrostatics(
            self.model,
            equilibrium.sinkage,
            equilibrium.trim,
            math.radians(equilibrium.heel_deg),
            damage,
        )
        intact_volume, _, _, _ = hydrostatics(self.model)
        self.assertAlmostEqual(volume, intact_volume, delta=intact_volume * 1e-5)


if __name__ == "__main__":
    unittest.main()
