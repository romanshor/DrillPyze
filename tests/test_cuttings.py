"""
Cuttings transport in the annulus (thermal model, spec 10.8; derivation sec. 11.5): drift
flux v_c = C0 Q/A - v_slip cos(inc), exact per-cell upwind integration.  Mass is conserved,
a pulse of cuttings arrives at the computed bottoms-up lag on average, and the solids
control equipment sees the cuttings when they reach surface.
"""
import numpy as np
import pytest

from DrillPyze import config, energy, units, EnergyParameters
from DrillPyze.thermal import settling_velocity

Q = 2000 / 60000


def _thermal(**thermal):
    cfg = config.well_a()
    cfg['simulation'].update(bit_depth=2500.0, hole_depth=2500.0)
    cfg['parameters']['thermal'].update(thermal)
    return config.build(cfg).thermal


def _drive(th, t_drill, t_total, rop=40 / 3600, dt=2.0, flow=Q):
    """Drill for t_drill, then circulate; returns times (mid-step) and cuttings out (kg/s)."""
    h, t, ts, rs = th.hole_depth, 0.0, [], []
    while t < t_total - 1e-9:
        r = rop if t < t_drill - 1e-9 else 0.0
        h += r * dt
        th.advance(dt, flow_rate=flow, inlet_temperature=30.0, bit_depth=h, hole_depth=h, rop=r)
        t += dt
        ts.append(t - 0.5 * dt)
        rs.append(th.cuttings_out)
    return np.array(ts), np.array(rs)


def test_settling_velocity():
    # Stokes limit for fine particles, and none for particles lighter than the mud
    d, mu = 1e-4, 0.05
    stokes = 9.80665 * d * d * 1600 / (18 * mu)
    assert settling_velocity(d, 2800, 1200, mu) == pytest.approx(stokes, rel=0.01)
    assert settling_velocity(0.003, 1000, 1200, 0.02) == 0.0
    # a 1 mm sand grain in water: about 0.15 m/s; larger and denser settle faster
    assert settling_velocity(0.001, 2650, 1000, 0.001) == pytest.approx(0.15, rel=0.1)
    assert settling_velocity(0.006, 2650, 1000, 0.001) > settling_velocity(0.003, 2650, 1000, 0.001)


def test_pulse_arrives_at_the_lag_and_mass_is_conserved():
    th = _thermal()
    ts, rs = _drive(th, 60.0, 0.0 + 4600.0)
    lag = th.cuttings_lag()
    mean = np.sum(ts * rs) / np.sum(rs)
    assert mean - 30.0 == pytest.approx(lag, rel=0.002)
    assert th.cuttings_returned + th.M_cut.sum() == pytest.approx(th.cuttings_drilled, rel=1e-12)
    assert th.cuttings_returned == pytest.approx(th.cuttings_drilled, rel=0.01)   # nearly all out by now
    assert rs[ts < 0.5 * lag].sum() < 1e-6 * rs.sum()                              # next to nothing early


def test_lag_from_velocities():
    th = _thermal()
    th.advance(2.0, flow_rate=Q, inlet_temperature=30.0, bit_depth=2500.0, hole_depth=2500.0, rop=0.0)
    v = th.cuttings_velocity()[:th.jb + 1]
    u = Q / th.A_ann[:th.jb + 1]
    assert np.allclose(v, u - th.v_slip * th.cos_inc[:th.jb + 1])
    assert th.cuttings_lag() == pytest.approx(np.sum(th.dx[:th.jb + 1] / v))
    # slower settling (smaller cuttings) or a higher C0 shortens the lag; no flow, no lifting
    assert _thermal(cuttings_diameter=0.001).cuttings_lag() < _thermal().cuttings_lag()
    assert _thermal(cuttings_c0=1.2).cuttings_lag() < _thermal().cuttings_lag()
    th.advance(2.0, flow_rate=0.0, inlet_temperature=30.0, bit_depth=2500.0, hole_depth=2500.0, rop=0.0)
    assert th.cuttings_lag() == float('inf')


def test_cuttings_wait_when_the_pumps_stop():
    th = _thermal()
    _drive(th, 60.0, 600.0)
    m = th.M_cut.sum()
    _drive(th, 0.0, 600.0, flow=0.0)
    assert th.M_cut.sum() == pytest.approx(m, rel=1e-12) and th.cuttings_out == 0.0


def test_grid_growth_keeps_the_cuttings():
    th = _thermal(dx=10.0)
    n0 = len(th.dx)
    _drive(th, 1800.0, 1800.0, rop=60 / 3600)               # 30 m drilled: the bottom cell is cut
    assert len(th.dx) > n0
    assert th.cuttings_returned + th.M_cut.sum() == pytest.approx(th.cuttings_drilled, rel=1e-12)


def test_centrifuge_power():
    p = EnergyParameters()
    n, idle, bowl, conv = p.centrifuge_power(0.0333, 1200.0, 1.0)
    w, rp, rb = p.centrifuge_speed, p.centrifuge_pond_radius, p.centrifuge_bowl_radius
    ms = p.centrifuge_fines * 1.0 * p.centrifuge_feed / 0.0333
    assert (n, idle) == (1, 18000.0)
    assert bowl == pytest.approx(1200.0 * p.centrifuge_feed * (w * rp) ** 2 + ms * (w * rb) ** 2)
    assert conv == pytest.approx(ms * p.centrifuge_beach_friction * w * w * rb * p.centrifuge_beach_length)
    # the feed cannot exceed the returns; nothing without returns or centrifuges
    assert p.centrifuge_power(0.005, 1200.0, 0.0)[2] == pytest.approx(1200.0 * 0.005 * (w * rp) ** 2)
    assert p.centrifuge_power(0.0, 1200.0, 1.0) == (0, 0.0, 0.0, 0.0)
    assert EnergyParameters(centrifuges=0).centrifuge_power(0.03, 1200.0, 1.0) == (0, 0.0, 0.0, 0.0)


def test_solids_control_sees_the_cuttings_at_surface():
    """With the thermal model the shakers and centrifuge get the transported cuttings, not the drilled rate."""
    cfg = config.well_a()
    cfg['simulation']['hole_depth'] = 2500.2
    sim = config.build(cfg)
    sim.step(30.0, omega_sp=80 * units.RPM)
    sim.tare_hookload()
    sim.step(0.0, wob_sp=80e3)
    e0 = sim.energy()
    sim.step(120.0)
    f = energy.flows(e0, sim.energy(), sim.params.energy)
    assert sim.thermal.cuttings_drilled > 50.0                  # drilling, but none at surface yet
    assert sim.cuttings_surface < 1e-12
    ep, q = sim.params.energy, sim.hydraulics.state()['q_out']
    assert f['shakers_load'] == pytest.approx(ep.shaker_load_coefficient() * sim.fluid.density * q
                                              * ep.shaker_liquid_residence, rel=0.02)
    assert f['centrifuge_conveyor'] == pytest.approx(0.0, abs=1e-6)
    assert f['centrifuge'] == pytest.approx(f['centrifuge_idle'] + f['centrifuge_bowl'] + f['centrifuge_conveyor'])
    assert f['centrifuge_idle'] == pytest.approx(18000.0, rel=0.01)       # ticks at ~1 s


def test_validation():
    for sect, k, bad in (('energy', 'centrifuges', -1), ('energy', 'centrifuge_feed', 0), ('energy', 'centrifuge_speed', 0),
                         ('energy', 'centrifuge_fines', 1.5), ('energy', 'centrifuge_pond_radius', 0.3),
                         ('thermal', 'cuttings_diameter', 0), ('thermal', 'cuttings_c0', -1)):
        c = config.well_a()
        c['parameters'][sect][k] = bad
        assert config.validate(c), (sect, k)
    c = config.well_a()
    c['parameters']['energy']['centrifuges'] = 0
    assert config.validate(c) == []
