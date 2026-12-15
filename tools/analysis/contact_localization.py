"""Evaluate unmodified arm Sweep/ArmBody/LocalMaps against MuJoCo contact geometry.
Run from repository root:
  PYTHONPATH=src python3 tools/analysis/contact_localization.py --output ..
Truth is collected by the evaluator only; SensorOnly explicitly denies truth access.
No renderer, approximate intersections, or altered detector thresholds are used.
"""
from __future__ import annotations
import argparse
from collections import deque
from dataclasses import asdict
import gzip
import hashlib
import json
import platform
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as Patch
import mujoco
import numpy as np
import pandas as pd
from shapely.geometry import Polygon, Point, MultiPoint
from shapely.ops import unary_union
from openpyxl.styles import Font, PatternFill

from darkmapper.robots.arm.behaviors import Sweep, fan
from darkmapper.robots.arm.body import ArmBody
from darkmapper.sim.mujoco_arm import ArmParams, MuJoCoArm
from darkmapper.perception.local_maps import Grid, LocalMaps, obstacle_quad, fill_quad, FREE

ROOT = Path(__file__).resolve().parents[2]
SENSOR_METHODS = {'set_base_velocity','set_arm_targets','step','arm_angles','arm_targets',
                  'arm_errors','arm_efforts','odometry','base_speed','joint_names'}

class SensorOnly:
    """Capability boundary: Sweep and ArmBody cannot read simulator truth."""
    def __init__(self, sim):
        self.__sim = sim
        self.params = sim.params
        self.dt = sim.dt
    def __getattr__(self, name):
        if name in SENSOR_METHODS:
            return getattr(self.__sim, name)
        raise AttributeError(f'{name} is not a sensor input')

def transform(points, pose):
    a = pose[2]
    rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return np.asarray(points) @ rot.T + np.asarray(pose[:2])

def inverse(points, pose):
    a = pose[2]
    rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return (np.asarray(points) - np.asarray(pose[:2])) @ rot

def wall_polygons(sim):
    out = {}
    for gid in range(sim.model.ngeom):
        name = sim.model.geom(gid).name
        if not name.startswith('wall'):
            continue
        hx, hy = sim.model.geom_size[gid, :2]
        corners = np.array([[-hx,-hy],[hx,-hy],[hx,hy],[-hx,hy]])
        mat = sim.data.geom_xmat[gid].reshape(3,3)[:2,:2]
        out[name] = Polygon(corners @ mat.T + sim.data.geom_xpos[gid,:2])
    return out

def read_contacts(sim, frame, target, run):
    """Native contact midpoint and signed gap, after explicit end-state mj_forward."""
    m, d = sim.model, sim.data
    link_bodies = {m.body(f'link{i}').id: i for i in range(sim.params.num_joints)}
    rows = []
    for c in d.contact[:d.ncon]:
        for robot, wall in ((int(c.geom1),int(c.geom2)),(int(c.geom2),int(c.geom1))):
            name = m.geom(wall).name
            if not name.startswith('wall'):
                continue
            body = int(m.geom_bodyid[robot])
            if body not in link_bodies and body != m.body('base').id:
                continue
            link = link_bodies.get(body, -1)
            rows.append(dict(run=run, frame=frame, time_s=sim.time, target=target,
                link=link, arm=('base' if link < 0 else 'front' if link < sim.params.num_links else 'back'),
                link_in_arm=(-1 if link < 0 else link % sim.params.num_links),
                wall=name, robot_geom=robot, wall_geom=wall,
                x_m=float(c.pos[0]),y_m=float(c.pos[1]),z_m=float(c.pos[2]),
                signed_gap_m=float(c.dist)))
    return rows

def summarize(df):
    rows=[]
    for (case,arm),g in df.groupby(['case','arm'],sort=False):
        det=g.declared_contact.astype(bool); truth=g.active_wall_recent.astype(bool)
        tp=int((det & truth).sum()); nd=int(det.sum()); nt=int(truth.sum())
        matched=g[det & truth]
        rows.append(dict(case=case,arm=arm,targets=len(g),declared=nd,wall_ends=nt,
            true_positive=tp,false_positive=int((det & ~truth).sum()),
            false_negative=int((~det & truth).sum()),
            precision=tp/nd if nd else np.nan,recall=tp/nt if nt else np.nan,
            intermediate_only=int(matched.intermediate_only.sum()),
            median_tip_to_contact_m=matched.tip_to_contact_m.median(),
            median_quad_to_contact_m=matched.quad_to_contact_m.median(),
            median_quad_centroid_to_contact_m=matched.centroid_to_contact_m.median(),
            median_onset_delay_s=matched.onset_delay_s.median(),
            retained_events=int((matched.final_pixel_count>0).sum()),
            clipped_away_events=int((matched.final_pixel_count==0).sum()),
            median_final_pixel_to_contact_m=matched.final_pixel_to_contact_m.median()))
    return pd.DataFrame(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,default=Path(__file__).with_name('contact_localization_config.json'))
    parser.add_argument('--output',type=Path,default=Path('..'))
    args=parser.parse_args(); out=args.output; out.mkdir(parents=True,exist_ok=True)
    cfg=json.loads(args.config.read_text()); window=cfg['contact_window_frames']
    all_targets=[]; event_joints=[]; event_pairs=[]; event_pixels=[]; frames=[]; run_meta=[]; snapshots=[]
    trace_file=gzip.open(out/'contact_geometry.jsonl.gz','wt')
    for case in cfg['cases']:
        walls=json.loads((ROOT/'src/darkmapper/data'/case['map']).read_text()) if case['map'] else []
        # Same default ideal actuator and 0.02/m odometry noise as ArmConfig.
        sim=MuJoCoArm(ArmParams(odom_noise=0.02),[np.asarray(w) for w in walls],case['start'],seed=cfg['seed'])
        sensor=SensorOnly(sim); body=ArmBody(sensor); wall_shapes=wall_polygons(sim)
        wall_union=unary_union(list(wall_shapes.values()))
        assert not read_contacts(sim,0,0,case['name']), 'Initial posture must be collision-free'
        for face in (True,False):
            side='front' if face else 'back'; run=f"{case['name']}:{side}"
            anchor=body.est_root_pose(); n=sim.params.num_links
            active=set(range(0,n) if face else range(n,2*n))
            grid=Grid(cfg['grid_pixel_size_parameter_m'],body.map_size)
            maps=LocalMaps(grid,body.seg_length,body.seg_width,face)
            samples=[]; recent=deque(maxlen=window); history=[]; onset=None; target_start=sim.time
            frame=0; event_count=0; max_base_drift=0.; target_rows=[]; event_data=[]
            def sample():
                occ=body.footprint([0.,0.,0.]); swept=body.footprint([0.,0.,0.],face)
                maps.add_footprint(occ,swept); samples.extend(swept)
            def contact():
                nonlocal event_count
                event_count+=1
                tip=body.tip(face); maps.add_contact(*tip)
            motion=Sweep(sensor,fan(face,n,cfg['fan_step_deg']),sample,contact)
            gen=motion.run(); next(gen)
            while True:
                idx=motion.index; frame+=1
                command=sim.arm_targets().copy()
                sim.step()
                # mj_step leaves contacts at the final substep's input; refresh to the exact
                # current state for consistent contacts and link poses. Does not advance time.
                mujoco.mj_forward(sim.model,sim.data)
                contacts=read_contacts(sim,frame,idx,run)
                assert {r['link'] for r in contacts if r['link']>=0} == sim.link_wall_contacts()
                recent.append(contacts)
                for r in contacts: trace_file.write(json.dumps(r)+'\n')
                current=[r for r in contacts if r['link'] in active]
                history.append(bool(current))
                if current and onset is None: onset=sim.time
                angles=sim.arm_angles().copy(); errors=sim.arm_errors().copy()
                links=sim.link_poses().copy()
                drift=float(np.linalg.norm(sim.base_pose()[:2]-np.asarray(anchor[:2])))
                max_base_drift=max(max_base_drift,drift)
                frames.append(dict(run=run,frame=frame,target=idx,time=sim.time,command=command,
                    actual=angles,error=errors,base=sim.base_pose(),odometry=sim.odometry(),links=links,
                    active_wall=bool(current),any_wall=bool(contacts)))
                done=False
                try: next(gen)
                except StopIteration: done=True
                if motion.index != idx:
                    end=motion.last_end.value; declared=end=='contact'
                    candidates=[r for batch in recent for r in batch if r['link'] in active]
                    matched=bool(candidates)
                    # Latest frame with active-arm contact; keep all simultaneous contact pairs.
                    ref=max((r['frame'] for r in candidates),default=None)
                    pairs=[r for r in candidates if r['frame']==ref]
                    points=np.array([[r['x_m'],r['y_m']] for r in pairs]).reshape(-1,2)
                    local_tip=body.tip(face); tip=transform([[local_tip[1],local_tip[2]]],anchor)[0]
                    quad=transform(obstacle_quad(local_tip[1],local_tip[2],local_tip[0],body.seg_length,body.seg_width),anchor)
                    poly=Polygon(quad); center=np.array(poly.centroid.coords[0])
                    true_tip=links[(n-1 if face else 2*n-1),:2]+body.seg_length*np.array([
                        np.cos(links[(n-1 if face else 2*n-1),2]),np.sin(links[(n-1 if face else 2*n-1),2])])
                    row=dict(run=run,case=case['name'],arm=side,target=idx,outcome=end,
                        declared_contact=declared,start_s=target_start,end_s=sim.time,
                        duration_s=sim.time-target_start,active_wall_recent=matched,
                        active_wall_at_end=bool(current),any_arm_wall_recent=any(bool(b) for b in recent),
                        wall_anytime_in_target=any(history),first_contact_s=onset,
                        onset_delay_s=sim.time-onset if declared and onset is not None else np.nan,
                        contact_age_s=(frame-ref)*sim.dt if ref is not None else np.nan,
                        links=';'.join(map(str,sorted({r['link_in_arm'] for r in pairs}))),
                        walls=';'.join(sorted({r['wall'] for r in pairs})),
                        intermediate_only=matched and all(r['link_in_arm']!=n-1 for r in pairs),
                        tip_x_m=tip[0],tip_y_m=tip[1],quad_centroid_x_m=center[0],quad_centroid_y_m=center[1],
                        tip_to_contact_m=float(np.min(np.linalg.norm(points-tip,axis=1))) if matched else np.nan,
                        true_tip_to_contact_m=float(np.min(np.linalg.norm(points-true_tip,axis=1))) if matched else np.nan,
                        quad_to_contact_m=min(poly.distance(Point(p)) for p in points) if matched else np.nan,
                        centroid_to_contact_m=float(np.min(np.linalg.norm(points-center,axis=1))) if matched else np.nan,
                        quad_to_any_wall_m=poly.distance(wall_union) if wall_shapes else np.nan,
                        tip_frame_error_m=float(np.linalg.norm(tip-true_tip)),
                        max_joint_error_rad=float(errors.max()),final_pixel_count=0,final_pixel_to_contact_m=np.nan)
                    for j in range(4): row[f'quad{j}_x_m'],row[f'quad{j}_y_m']=quad[j]
                    if declared:
                        event_id=f'{run}:{idx}'; row['event_id']=event_id
                        for j,name in enumerate(sim.joint_names()):
                            event_joints.append(dict(event_id=event_id,joint=name,command_rad=command[j],actual_rad=angles[j],abs_error_rad=errors[j]))
                        for p in pairs: event_pairs.append(dict(event_id=event_id,**p))
                        event_data.append(dict(row=row,quad=quad,points=points,links=links.copy(),ref=ref))
                    target_rows.append(row); target_start=sim.time
                    recent.clear(); history=[]; onset=None
                if done: break
            sample(); maps.synch()
            # Reproduce final clipping for each event, using final boundary (as LocalMaps does).
            for ev in event_data:
                img=grid.blank(0); local_quad=inverse(ev['quad'],anchor)
                fill_quad(img,local_quad,grid,where=maps.boundary)
                pix=transform(grid.points(img),anchor)
                ev['pixels']=pix; ev['row']['final_pixel_count']=len(pix)
                for x,y in pix:
                    event_pixels.append(dict(event_id=ev['row']['event_id'],x_m=x,y_m=y,
                        distance_to_any_wall_m=wall_union.distance(Point(x,y)) if wall_shapes else np.nan))
                if len(pix) and len(ev['points']):
                    ev['row']['final_pixel_to_contact_m']=min(MultiPoint(pix).distance(Point(p)) for p in ev['points'])
            all_targets.extend(target_rows)
            snapshots.append(dict(case=case['name'],arm=side,anchor=anchor,wall_shapes=wall_shapes,
                maps=maps,grid=grid,events=event_data,samples=samples))
            run_meta.append(dict(run=run,case=case['name'],arm=side,frames=frame,events=event_count,
                targets=len(target_rows),max_base_drift_m=max_base_drift,anchor=anchor))
            print(run, 'frames',frame,'events',event_count,flush=True)
    trace_file.close()
    df=pd.DataFrame(all_targets); events=df[df.declared_contact].copy(); summary=summarize(df)
    np.savez_compressed(out/'local_maps.npz',**{
        f'{s["case"]}__{s["arm"]}__{key}':np.asarray(s['anchor']) if key=='anchor' else getattr(s['maps'],key)
        for s in snapshots for key in ['anchor','occ','sweep','boundary','obstacle']})
    # Compressed full-frame sensor/command/state trace, including labels but never read by control.
    np.savez_compressed(out/'sweep_traces.npz',run=np.array([r['run'] for r in frames]),
        **{key:np.array([r[key] for r in frames]) for key in ['frame','target','time','command','actual','error','base','odometry','links','active_wall','any_wall']})
    pixel_df=pd.DataFrame(event_pixels)
    pixel_df['run']=pixel_df.event_id.str.rsplit(':',n=1).str[0]
    unique_pixels=pixel_df.drop_duplicates(['run','x_m','y_m'])
    pixel_summary=unique_pixels.groupby('run',sort=False).distance_to_any_wall_m.agg(
        unique_pixels='size',median_distance_m='median',max_distance_m='max',
        beyond_25mm=lambda x:int((x>.025+1e-9).sum()),
        beyond_50mm=lambda x:int((x>.05+1e-9).sum())).reset_index()
    definitions=pd.DataFrame([
        ('active_wall_recent','At least one swept-arm wall contact in the final five control endpoints of this target; does not cross target boundaries.'),
        ('onset_delay_s','Declaration time minus FIRST active-arm contact in the target; not a causal reaction-time estimate, and may include contact while still moving.'),
        ('intermediate_only','Latest matching frame has no contact on distal link 5; other links may contact simultaneously.'),
        ('tip_to_contact_m','2D nearest native contact point to sensed tip placed using the fixed observation-start node pose.'),
        ('quad_to_contact_m','2D minimum distance from whole tip-ahead polygon to latest matching native points. Zero means polygon reaches a recorded point.'),
        ('centroid_to_contact_m','2D nearest native contact point to proposed rectangle centroid.'),
        ('final_pixel_count','Pixels contributed by this event after clipping against FINAL sweep boundary. Zero means no obstacle pixel contributed.'),
        ('final_pixel_to_contact_m','Nearest final contributed pixel CENTRE to native contact. Missing when no pixel retained; conditional metric, not overall accuracy.'),
        ('distance_to_any_wall_m','Pixel centre to nearest actual MuJoCo wall BOX polygon; zero inside/on wall. Not distance to the original wall polyline.'),
        ('tip_frame_error_m','Distance between frozen-node sensed tip placement and current simulator tip; includes base drift and odometry.'),
        ('event_pairs','All simultaneous native contact points at latest matching endpoint. Points differing only in z may repeat in planar projection.'),
        ('target','Zero-based fan target index; each 15-degree heading unfolds six links. Front and back sweeps are sequential, not independent resets.'),
        ('precision_recall','TARGET-END classification, not per-frame or physical-contact-episode metrics. Repeated contact poses are not independent trials.'),
        ('grid','Parameter .05 m; existing Grid implementation has .025 m pixel-centre spacing. Coordinates use Grid.points unchanged.'),
    ],columns=['field','definition'])
    with pd.ExcelWriter(out/'contact_events.xlsx',engine='openpyxl') as writer:
        for name,table in [('summary',summary),('events',events),('targets',df),('event_pairs',pd.DataFrame(event_pairs)),
                           ('event_joints',pd.DataFrame(event_joints)),('event_pixels',pixel_df),('pixel_summary',pixel_summary),
                           ('runs',pd.DataFrame([{k:v for k,v in r.items() if k!='anchor'} for r in run_meta])),('dictionary',definitions)]:
            table.to_excel(writer,sheet_name=name,index=False)
            ws=writer.book[name]; ws.freeze_panes='A2'; ws.auto_filter.ref=ws.dimensions
            for cell in ws[1]: cell.font=Font(name='Arial',bold=True,color='FFFFFF'); cell.fill=PatternFill('solid',fgColor='234D66')
            for column in ws.columns:
                ws.column_dimensions[column[0].column_letter].width=min(34,max(14,len(str(column[0].value))+2))
                for cell in column[1:]:
                    cell.font=Font(name='Arial',size=10)
                    if isinstance(cell.value,float): cell.number_format='0.0000'
    # Overview: world-frame display of fixed-node local maps. Gray is known swept free space.
    fig,axs=plt.subplots(4,2,figsize=(12,15),constrained_layout=True)
    for i,snap in enumerate([s for s in snapshots if s['case']!='no_wall_control']):
        ax=axs.flat[i]
        for wall in snap['wall_shapes'].values(): ax.add_patch(Patch(np.array(wall.exterior.coords),color='#5e6978',alpha=.75))
        free=transform(snap['grid'].points(snap['maps'].occ),snap['anchor'])
        if len(free): ax.scatter(*free.T,s=1,color='#c7e0e4',alpha=.5,rasterized=True)
        pixels=transform(snap['grid'].points(snap['maps'].obstacle),snap['anchor'])
        if len(pixels): ax.scatter(*pixels.T,s=4,color='#c52d37',marker='s',rasterized=True)
        for ev in snap['events']:
            ax.add_patch(Patch(ev['quad'],fill=False,edgecolor='#dc8b2b',alpha=.35,lw=.65))
            if len(ev['points']): ax.scatter(*ev['points'].T,s=10,c='#203b92',zorder=5)
        x,y=snap['anchor'][:2]; ax.set_xlim(x-1.15,x+1.15); ax.set_ylim(y-.55,y+1.15)
        ax.set_aspect('equal'); ax.set_title(f"{snap['case']} · {snap['arm']}"); ax.set_xlabel('world x (m)'); ax.set_ylabel('world y (m)')
    fig.suptitle('Swept free space (cyan), native contacts (blue), tip quads (orange), retained obstacle pixels (red)',fontsize=11)
    fig.savefig(out/'contact_location_overlays.png',dpi=170); plt.close(fig)
    matched=events[events.active_wall_recent]
    fig,axs=plt.subplots(1,3,figsize=(13,4),constrained_layout=True)
    for name,g in matched.groupby('case'):
        axs[0].scatter(g.tip_to_contact_m,g.quad_to_contact_m,s=18,alpha=.65,label=name)
        axs[1].scatter(g.onset_delay_s,g.tip_to_contact_m,s=18,alpha=.65)
    axs[0].set(xlabel='Tip to nearest contact (m)',ylabel='Tip quad to nearest contact (m)')
    axs[1].set(xlabel='Time since first contact in target (s)',ylabel='Tip to nearest contact (m)')
    axs[0].legend(fontsize=7)
    vals=[matched.loc[matched.intermediate_only==b,'tip_to_contact_m'].to_numpy() for b in [False,True]]
    axs[2].boxplot(vals,tick_labels=['Includes distal link','Intermediate only'],showmeans=True)
    axs[2].set_ylabel('Tip to nearest contact (m)')
    fig.savefig(out/'contact_displacement.png',dpi=180); plt.close(fig)
    # Largest misses: actual robot link rectangles + declaration footprint and native contact.
    ranked=sorted([(ev,s) for s in snapshots for ev in s['events'] if len(ev['points'])],key=lambda v:v[0]['row']['quad_to_contact_m'],reverse=True)
    worst=[]; seen=set()
    for ev,s in ranked:
        signature=(s['case'],s['arm'],ev['row']['intermediate_only'])
        if signature not in seen:
            worst.append((ev,s));seen.add(signature)
        if len(worst)==4: break
    fig,axs=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
    for ax,(ev,s) in zip(axs.flat,worst):
        for wall in s['wall_shapes'].values(): ax.add_patch(Patch(np.array(wall.exterior.coords),color='#79828c',alpha=.6))
        for j,(x,y,a) in enumerate(ev['links']):
            L=.15; w=.0375/2; c=np.cos(a); z=np.sin(a)
            q=np.array([[x+w*z,y-w*c],[x+L*c+w*z,y+L*z-w*c],[x+L*c-w*z,y+L*z+w*c],[x-w*z,y+w*c]])
            ax.add_patch(Patch(q,facecolor='#6eafc1' if j<6 else '#9cb7d0',edgecolor='white',lw=.4))
            ax.text(x,y,str(j%6),fontsize=7)
        ax.add_patch(Patch(ev['quad'],fill=False,edgecolor='#dc8b2b',lw=2))
        ax.scatter(*ev['points'].T,c='#203b92',s=35,zorder=5)
        ax.scatter([ev['row']['tip_x_m']],[ev['row']['tip_y_m']],c='#dc8b2b',marker='x',s=40,zorder=5)
        x,y=s['anchor'][:2];ax.set_xlim(x-1.1,x+1.1);ax.set_ylim(y-.6,y+1.1);ax.set_aspect('equal')
        ax.set_title(f"{s['case']} {s['arm']} target {ev['row']['target']}\nquad-contact gap {ev['row']['quad_to_contact_m']:.3f} m")
        ax.set_xlabel('world x (m)');ax.set_ylabel('world y (m)')
    fig.savefig(out/'largest_contact_misses.png',dpi=180);plt.close(fig)
    versions={m:__import__(m).__version__ for m in ['numpy','pandas','shapely','numba','openpyxl','matplotlib','mujoco']}
    hashes={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),args.config,*[ROOT/p for p in ['src/darkmapper/robots/arm/behaviors.py','src/darkmapper/robots/arm/body.py','src/darkmapper/perception/local_maps.py','src/darkmapper/sim/mujoco_arm.py']]]}
    manifest=dict(upstream_commit=cfg['upstream_commit'],python=sys.version,platform=platform.platform(),versions=versions,
        parameters=asdict(ArmParams(odom_noise=.02)),config=cfg,source_sha256=hashes,runs=run_meta,
        truth='Native MuJoCo contact points refreshed at control endpoints with mj_forward; no truth in SensorOnly',
        grid_note='Grid pixel_size parameter .05 m gives .025 m centre spacing in the current legacy grid implementation')
    (out/'run_manifest.json').write_text(json.dumps(manifest,indent=2))
    summary.to_json(out/'analysis_summary.json',orient='records',indent=2)
    print(summary.to_string(index=False),flush=True)

if __name__=='__main__': main()
