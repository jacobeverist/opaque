"""Independent checks for the contact localization study. Run with PYTHONPATH=src."""
import importlib.util
from pathlib import Path
import numpy as np
import pytest
import mujoco
from shapely.geometry import Polygon

spec=importlib.util.spec_from_file_location('study',Path(__file__).with_name('contact_localization.py'))
study=importlib.util.module_from_spec(spec)
spec.loader.exec_module(study)


def test_sensor_boundary_denies_all_truth():
    sim=study.MuJoCoArm(); sensor=study.SensorOnly(sim)
    for name in ['model','data','base_pose','link_poses','link_wall_contacts']:
        with pytest.raises(AttributeError): getattr(sensor,name)
    assert np.array_equal(sensor.arm_angles(),sim.arm_angles())


def test_coordinate_round_trip():
    points=np.array([[.4,.8],[-.9,.2]])
    pose=[2.4,.1,2.8]
    assert np.allclose(study.inverse(study.transform(points,pose),pose),points)


def test_current_obstacle_rectangle_extent():
    q=Polygon(study.obstacle_quad(0.,0.,0.,.15,.0375))
    # Code uses TWO link widths on EACH side (total .15 m), not total .075 m.
    assert q.bounds==pytest.approx((0.,-.075,.15,.075))


def test_native_contact_wall_and_link_labels_agree():
    sim=study.MuJoCoArm(walls=[np.array([[-2.,.5],[2.,.5]])])
    sim.set_arm_targets([np.pi/2]+[0.]*11)
    for _ in range(300): sim.step()
    mujoco.mj_forward(sim.model,sim.data)
    rows=study.read_contacts(sim,300,0,'unit')
    assert rows
    assert {r['link'] for r in rows if r['link']>=0}==sim.link_wall_contacts()
    assert all(r['wall'].startswith('wall') for r in rows)
    assert all(abs(r['y_m']-.45)<.01 for r in rows)  # single open wall centred on .5


def test_truth_refresh_does_not_change_integrated_trajectory():
    walls=[np.array([[-2.,.5],[2.,.5]])]
    a=study.MuJoCoArm(walls=walls); b=study.MuJoCoArm(walls=walls)
    for sim in (a,b): sim.set_arm_targets([np.pi/2]+[0.]*11)
    for _ in range(300):
        a.step(); b.step(); mujoco.mj_forward(b.model,b.data)
    assert np.allclose(a.data.qpos,b.data.qpos,atol=1e-10,rtol=0)


def test_fixture_grid_spacing_matches_report():
    grid=study.Grid(.05,3.02)
    xy=grid.grid_to_real(np.array([[100,100],[101,100]]))
    assert xy[1,0]-xy[0,0]==pytest.approx(.025)
