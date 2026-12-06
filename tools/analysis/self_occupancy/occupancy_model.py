"""Proprioceptive self-occupancy replay; geometry referenced to jacobeverist/opaque.
Reference source is fetched separately by fetch_reference.py, pinned to COMMIT.
No environment model, simulator truth pose, inferred contact or wall oracle is used.
"""
from pathlib import Path
import sys, json, math, random, hashlib, zipfile
import numpy as np
import pandas as pd
from scipy.spatial import QhullError
from shapely.geometry import Polygon, mapping
from shapely import contains_xy
from shapely.ops import unary_union

COMMIT = '12e51e1778b6aa0387a200ba4b0f57964aca322e'
BASE = 'https://github.com/jacobeverist/opaque'
APP = Path(__file__).resolve().parent
sys.path.insert(0, str(APP / 'reference'))
from darkmapper.perception.local_maps import free_space_quads
from darkmapper.geometry.polygons import alpha_shape, in_convex_quad
from darkmapper.perception.posture import stabilized_root_pose
DEFAULTS = dict(useRecordedDemo=True, linkLength=.15, linkWidth=.15, rootJoint=19,
                anchorMode='stable', gridSpacing=.03, alphaSquared=.2,
                sampleStart=0, sampleStop=180, sampleStride=1, angleUnits='radians')


def local_posture(q, length, root):
    """NumPy equivalent of ChainFrames.joint_poses([0,0,0],root), joints 0..n-2."""
    h = np.r_[0., -np.cumsum(q)]
    xy = np.vstack([np.zeros(2), np.cumsum(length*np.c_[np.cos(h),np.sin(h)], axis=0)])
    headings = np.r_[h, h[-1]]
    k = root + 1
    a = -headings[k]
    rot = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    p = (xy[1:-1] - xy[k]) @ rot.T
    return np.c_[p, (headings[1:-1]-headings[k]+np.pi)%(2*np.pi)-np.pi].tolist()


def load_input(path, config):
    if path is None:
        path = APP / 'reference' / 'posture_sequence.npz'
        source = 'opaque recorded simulator fixture: tests/fixtures/posture_sequence.npz'
    else:
        path = Path(path)
        source = path.name
    if not path.exists():
        raise ValueError('Choose a joint-history file, or select the recorded simulator demo.')
    if path.stat().st_size > 30_000_000:
        raise ValueError('Input exceeds 30 MB. Select a shorter local episode.')
    ext = path.suffix.lower()
    if ext == '.npz':
        with np.load(path, allow_pickle=False) as f:
            q = np.asarray(f['joints'], float)
            t = np.asarray(f['frame'], float) if 'frame' in f else np.arange(len(q))
            poses = np.asarray(f['root_poses'], float) if 'root_poses' in f else None
            # gnd_poses and commands are intentionally never accessed.
    elif ext == '.json':
        obj = json.loads(path.read_text())
        q = np.asarray(obj['joints'], float)
        t = np.asarray(obj.get('frame', list(range(len(q)))), float)
        poses = np.asarray(obj['root_poses'], float) if 'root_poses' in obj else None
    elif ext in ('.csv', '.xlsx'):
        df = pd.read_excel(path) if ext == '.xlsx' else pd.read_csv(path)
        cols = [c for c in df if str(c).startswith('q') and str(c)[1:].isdigit()]
        cols.sort(key=lambda c: int(str(c)[1:]))
        if not cols or [str(c) for c in cols] != [f'q{i}' for i in range(len(cols))]:
            raise ValueError('Angle columns must be consecutive: q0,q1,...,q38 (no gaps).')
        q = df[cols].to_numpy(float)
        t = df['frame'].to_numpy(float) if 'frame' in df else np.arange(len(q))
        poses = df[['root_x','root_y','root_heading']].to_numpy(float) if all(k in df for k in ['root_x','root_y','root_heading']) else None
    else:
        raise ValueError('Use NPZ, JSON, CSV or XLSX joint histories.')
    if q.ndim != 2 or not (1 <= q.shape[1] <= 79) or not (1 <= len(q) <= 10000):
        raise ValueError('joints must have shape [1..10000 samples, 1..79 joint angles].')
    if t.shape != (len(q),) or not np.isfinite(t).all() or (np.diff(t) <= 0).any():
        raise ValueError('frame must contain one finite, strictly increasing value per sample.')
    if not np.isfinite(q).all():
        raise ValueError('All joint angles must be finite.')
    # The recorded NPZ is radians regardless of the upload selector.
    units = 'radians' if config['useRecordedDemo'] else config['angleUnits']
    if units == 'degrees': q = np.deg2rad(q)
    if np.max(np.abs(q)) > 2*np.pi:
        raise ValueError('Angles exceed 2π radians. Check the angle-unit selector.')
    if poses is not None and (poses.shape != (len(q),3) or not np.isfinite(poses).all()):
        raise ValueError('root_poses must be a finite [samples,3] array (x metres,y metres,heading radians).')
    return q, t, poses, source, hashlib.sha256(path.read_bytes()).hexdigest()


def polygons(g):
    if g.is_empty: return []
    if g.geom_type == 'Polygon': return [g]
    return [p for child in getattr(g,'geoms',[]) for p in polygons(child)]


def loops(g, spacing=None):
    """Full polygon topology retained in exports. Only display geometry is simplified."""
    if spacing: g = g.simplify(spacing, preserve_topology=True)
    return [dict(outer=np.round(np.asarray(p.exterior.coords),5).tolist(),
                 holes=[np.round(np.asarray(r.coords),5).tolist() for r in p.interiors]) for p in polygons(g)]


def alpha_polygon(points, value):
    if len(points) < 3: return Polygon()
    # Same seeded Python Gaussian jitter as perception/hull.py.
    rng = random.Random(0)
    pts = np.array([[x+rng.gauss(0,1e-6), y+rng.gauss(0,1e-6)] for x,y in points])
    try: boundary = alpha_shape(float(value), pts)
    except QhullError: return Polygon()
    if len(boundary)<4: return Polygon()
    g = Polygon(boundary)
    return g if g.is_valid else g.buffer(0)


def run_analysis(settings, input_path=None, progress=print):
    c = {**DEFAULTS, **{k:v for k,v in settings.items() if k in DEFAULTS}}
    for k in ['linkLength','linkWidth','gridSpacing','alphaSquared']:
        c[k] = float(c[k])
        if not math.isfinite(c[k]) or c[k] <= 0: raise ValueError(k+' must be positive and finite.')
    if not (.02 <= c['linkLength'] <= .5 and .005 <= c['linkWidth'] <= .5):
        raise ValueError('Use link lengths 0.02–0.5 m and widths 0.005–0.5 m.')
    if not (.01 <= c['gridSpacing'] <= .15): raise ValueError('Grid spacing must be 0.01–0.15 m.')
    for k in ['rootJoint','sampleStart','sampleStop','sampleStride']: c[k] = int(c[k])
    if c['sampleStart']<0 or c['sampleStop']<c['sampleStart'] or c['sampleStride']<1:
        raise ValueError('Choose 0 ≤ first sample ≤ last sample and stride ≥ 1.')
    if c['anchorMode'] not in ['stable','fixed','provided']: raise ValueError('Unknown anchoring method.')
    if c['angleUnits'] not in ['radians','degrees']: raise ValueError('Unknown angle units.')
    if not c['useRecordedDemo'] and not input_path:
        raise ValueError('Choose a joint-history file, or select the recorded simulator demo.')
    q, t, root_poses, source, sha = load_input(None if c['useRecordedDemo'] else input_path, c)
    available = len(q)
    if c['sampleStart'] >= available: raise ValueError(f'First sample exceeds input length ({available}).')
    ids = np.arange(c['sampleStart'], min(c['sampleStop']+1,available), c['sampleStride'])
    if len(ids)>600: raise ValueError('At most 600 selected samples; shorten the window or increase stride.')
    if not 0 <= c['rootJoint'] < q.shape[1]: raise ValueError(f'Root joint must be between 0 and {q.shape[1]-1}.')
    if c['anchorMode']=='stable' and q.shape[1]!=39:
        raise ValueError('Repository StableCurve requires 39 joints. Use a fixed anchor or supplied root poses for other robots.')
    if c['anchorMode']=='provided' and root_poses is None:
        raise ValueError('Supplied-pose mode requires root_poses or root_x,root_y,root_heading. Demo gnd_poses are deliberately not used.')
    selected_q = q[ids]
    origin = local_posture(selected_q[0],c['linkLength'],c['rootJoint'])
    def validate_stable_posture(posture):
        # Upstream NIPALS has no iteration cap and degenerates on straight bodies.
        eig = np.linalg.eigvalsh(np.cov(np.asarray(posture)[:,:2].T))
        if eig[-1] <= 0 or eig[0] <= 1e-10*eig[-1]:
            raise ValueError('StableCurve is degenerate for a straight/collinear posture. Use fixed or supplied-pose registration, or select a curved anchored episode.')
    if c['anchorMode']=='stable': validate_stable_posture(origin)
    frames, all_polys = [], []
    progress(f'Replaying {len(ids)} measured simulator samples' if c['useRecordedDemo'] else f'Replaying {len(ids)} uploaded joint samples')
    for j, row in enumerate(selected_q):
        pose = [0.,0.,0.]
        if c['anchorMode']=='stable':
            current_posture = local_posture(row,c['linkLength'],c['rootJoint'])
            validate_stable_posture(current_posture)
            pose = stabilized_root_pose(origin, current_posture)
            if not np.isfinite(pose).all(): raise ValueError('StableCurve returned a non-finite anchor. Shorten the episode or use a fixed/supplied anchor.')
        elif c['anchorMode']=='provided': pose = root_poses[ids[j]].tolist()
        quads = [quad for _,quad in free_space_quads(row,c['rootJoint'],pose,c['linkLength'],c['linkWidth'])]
        all_polys.extend(Polygon(quad) for quad in quads)
        frames.append(dict(sample=int(ids[j]),frame=float(t[ids[j]]),root=np.round(pose,6).tolist(),quads=np.round(quads,6).tolist()))
    progress('Accumulating sampled link footprints; unknown space remains unknown.')
    coordinates = np.concatenate([np.asarray(f['quads']).reshape(-1,2) for f in frames])
    step = c['gridSpacing']
    lo = np.floor((coordinates.min(axis=0)-2*step)/step)*step
    hi = np.ceil((coordinates.max(axis=0)+2*step)/step)*step
    xs = np.arange(lo[0]+step/2,hi[0],step)
    ys = np.arange(lo[1]+step/2,hi[1],step)
    if len(xs)*len(ys)>350000: raise ValueError('Map exceeds 350,000 cells. Increase grid spacing or shorten the window.')
    first = np.full((len(ys),len(xs)),-1,dtype=np.int32)
    growth = []
    for j, f in enumerate(frames):
        for quad in f['quads']:
            a=np.asarray(quad)
            x0,x1 = np.searchsorted(xs,[a[:,0].min()-1e-9,a[:,0].max()+1e-9])
            y0,y1 = np.searchsorted(ys,[a[:,1].min()-1e-9,a[:,1].max()+1e-9])
            if x1<=x0 or y1<=y0: continue
            px,py=np.meshgrid(xs[x0:x1],ys[y0:y1])
            mask=in_convex_quad(quad,np.stack([px,py],axis=-1))
            block=first[y0:y1,x0:x1]
            block[mask & (block<0)]=j
        area=float(np.count_nonzero(first>=0)*step**2)
        growth.append(dict(sample=f['sample'],frame=f['frame'],raster_area=area,new_area=area-(growth[-1]['raster_area'] if growth else 0.)))
    raw = unary_union(all_polys)
    yy,xx=np.where(first>=0)
    pts=np.c_[xs[xx],ys[yy]]
    if len(pts)>45000: raise ValueError('More than 45,000 free-cell centers; increase grid spacing for alpha extraction.')
    progress(f'Extracting alpha hypotheses from {len(pts)} observed cell centers (no wall data).')
    values=sorted(set([.001,.01,.04,.12,.2,.4,c['alphaSquared']]))
    sensitivity=[]
    chosen=None
    for value in values:
        hull=alpha_polygon(pts,value)
        added=hull.difference(raw)
        omitted=raw.difference(hull)
        sensitivity.append(dict(alpha_squared=value,alpha_radius=math.sqrt(value),hull_area=float(hull.area),unsupported_area=float(added.area),omitted_free_area=float(omitted.area),has_contour=not hull.is_empty))
        if value==c['alphaSquared']: chosen=hull
    hull=chosen
    unsupported=hull.difference(raw)
    omitted=raw.difference(hull)
    grid_x,grid_y=np.meshgrid(xs,ys)
    alpha_unknown=contains_xy(unsupported,grid_x,grid_y)
    metrics=dict(exact_free_area=float(raw.area),raster_free_area=growth[-1]['raster_area'],
                 alpha_area=float(hull.area),unsupported_area=float(unsupported.area),omitted_free_area=float(omitted.area),
                 components=len(polygons(raw)),holes=sum(len(p.interiors) for p in polygons(raw)),
                 free_cells=int(len(pts)),selected_samples=len(ids),total_samples=available,joints=q.shape[1],links=q.shape[1]+1)
    warnings=[
        'Free space is conditional on accurate link geometry, angles and registration; a free/unknown frontier is not a measured wall.',
        'Only recorded sample footprints are accumulated. Between-sample motion is not interpolated or claimed free.',
        'Alpha is a squared circumradius in m². Its single longest loop can discard components or fill unknown holes; added area is never counted as observed free space.',
        'The demo is a committed simulator recording, not a physical-robot experiment. No environment geometry, command angles, contact events or gnd_poses are consumed.',
    ]
    if c['anchorMode']=='stable': warnings.append('Stable-half anchoring holds the better-matching half to the FIRST selected posture. This is a local anchoring assumption, not global odometry or a guarantee against slip; select a single anchored episode.')
    elif c['anchorMode']=='fixed': warnings.append('The selected root joint is held at (0,0,0) throughout. This is an assumed fixed-anchor local replay, not recovered robot translation.')
    else: warnings.append('Root registration is supplied by the input. Its provenance and accuracy are the user’s responsibility; it may be externally measured rather than proprioceptive.')
    if not metrics['alpha_area']: warnings.append('No regularized alpha contour at the selected value. Increase alpha or reduce cell spacing.')
    provenance=dict(repository=BASE,commit=COMMIT,input_source=source,input_sha256=sha,
        source_kind='recorded simulator fixture' if c['useRecordedDemo'] else 'user-supplied joint history',
        geometry='Unmodified pinned free_space_quads and alpha_shape; pinned StableCurve for optional stabilization.',
        raster='Regular metric cell centers with actual spacing gridSpacing. Deliberately NOT the legacy Grid half-spacing convention.',
        default_width='0.15 m from pinned config.RobotConfig; not stored in fixture; user-adjustable.',
        angles='q0..qN in repository servo order; forward headings subtract q; root is an internal joint; supplied root headings always radians.',
        alpha='Pinned alpha_shape with seeded jitter. Longest loop only, no uniform_loop resampling. Exact union retains every component and hole.')
    result=dict(schema='opaque-self-occupancy-v1',config=c,provenance=provenance,metrics=metrics,warnings=warnings,
        frames=frames,angles_deg=np.round(np.rad2deg(selected_q),4).tolist(),growth=growth,sensitivity=sensitivity,
        grid=dict(x=np.round(xs,5).tolist(),y=np.round(ys,5).tolist(),first_seen=first.tolist(),alpha_unknown=alpha_unknown.astype(int).tolist(),spacing=step),
        raw_boundary=loops(raw,step/6),alpha_boundary=loops(hull,step/6),unsupported=loops(unsupported,step/6),
        export_geometry=dict(type='FeatureCollection',features=[dict(type='Feature',properties=dict(layer=label,area_m2=float(g.area),interpretation=meaning),geometry=mapping(g)) for label,g,meaning in [
            ('observed_sampled_free_space',raw,'Conditional on anchoring; no between-sample interpolation'),
            ('alpha_hypothesis',hull,'Derived shape; not observed free space or wall evidence'),
            ('unsupported_alpha_fill',unsupported,'Unknown: outside observed footprint union'),
            ('free_space_omitted_by_alpha',omitted,'Observed footprint area outside longest-loop alpha hypothesis')]]))
    return result


def save_results(r, output):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as Patch
    output=Path(output);output.mkdir(parents=True,exist_ok=True)
    payload={k:v for k,v in r.items() if k!='export_geometry'}
    (output/'occupancy_results.json').write_text(json.dumps(payload,separators=(',',':'),allow_nan=False))
    (output/'occupancy_contours.geojson').write_text(json.dumps(r['export_geometry'],allow_nan=False))
    (output/'occupancy_config.json').write_text(json.dumps(r['config'],indent=2))
    angles=pd.DataFrame(r['angles_deg'],columns=[f'q{i}' for i in range(r['metrics']['joints'])])
    angles.insert(0,'frame',[f['frame'] for f in r['frames']])
    with pd.ExcelWriter(output/'occupancy_metrics.xlsx',engine='openpyxl') as writer:
        pd.DataFrame([r['metrics']]).T.rename(columns={0:'value'}).to_excel(writer,sheet_name='metrics')
        pd.DataFrame(r['growth']).to_excel(writer,sheet_name='accumulation',index=False)
        pd.DataFrame(r['sensitivity']).to_excel(writer,sheet_name='alpha_sensitivity',index=False)
        angles.to_excel(writer,sheet_name='angles_degrees',index=False)
        pd.DataFrame([f['root'] for f in r['frames']],columns=['x_m','y_m','heading_rad']).to_excel(writer,sheet_name='registration',index=False)
        pd.DataFrame(list(r['provenance'].items()),columns=['field','value']).to_excel(writer,sheet_name='provenance',index=False)
        pd.DataFrame({'limitations':r['warnings']}).to_excel(writer,sheet_name='limitations',index=False)
        for ws in writer.book.worksheets:
            ws.freeze_panes='B2'
            ws.auto_filter.ref=ws.dimensions
            for col in ws.columns:
                ws.column_dimensions[col[0].column_letter].width=min(65,max(15,max(len(str(c.value or '')) for c in col[:25])+2))
    fig,ax=plt.subplots(figsize=(9,5.6),layout='constrained')
    ax.set_facecolor('#f0f1f3')
    def plot_loops(data,color,edge=None,fill=True,z=1):
        for p in data:
            ax.add_patch(Patch(p['outer'],facecolor=color if fill else 'none',edgecolor=edge or color,lw=.8,zorder=z))
            for hole in p['holes']:
                ax.add_patch(Patch(hole,facecolor='#f0f1f3' if fill else 'none',edgecolor=edge or color,lw=.7,zorder=z+.1))
    plot_loops(r['unsupported'],'#efb078',z=1)
    plot_loops(r['raw_boundary'],'#81cbc5',z=2)
    plot_loops(r['alpha_boundary'],'#bc6940',fill=False,z=3)
    for q in r['frames'][-1]['quads']: ax.add_patch(Patch(q,facecolor='#253747',edgecolor='white',lw=.4,zorder=4))
    ax.autoscale();ax.set_aspect('equal');ax.set_xlabel('x (m)');ax.set_ylabel('y (m)')
    ax.set_title('Sampled robot self-occupancy → free-space frontier\nTeal: observed footprints · orange: unsupported alpha fill · dark: final robot',fontsize=11)
    ax.text(.01,.01,'Unknown background; no measured walls. Registration: '+r['config']['anchorMode'],transform=ax.transAxes,fontsize=8,color='#444')
    fig.savefig(output/'occupancy_map.png',dpi=190);plt.close(fig)
    m=r['metrics'];c=r['config'];prov=r['provenance']
    report=f'''# Proprioceptive self-occupancy replay

This rebuild supersedes the earlier synthetic tube-contour/Morris demonstration. The earlier report.md, sensitivity_results.xlsx and termination-error figures are historical and do not validate this occupancy workflow.

## Reference and input
- Repository: {BASE}, pinned commit `{COMMIT}`.
- Input: {prov['input_source']}; SHA-256 `{prov['input_sha256']}`.
- {m['selected_samples']} selected samples from {m['total_samples']}; {m['links']} links; {m['joints']} measured servo angles.
- Inclusive sample window {c['sampleStart']}–{c['sampleStop']}, stride {c['sampleStride']}; coordinates in metres, root heading in radians.
- Link dimensions {c['linkLength']} × {c['linkWidth']} m. Demo length is in the fixture; width {c['linkWidth']} m is a configurable assumption (repository config default 0.15 m), not fixture metadata.

## Implemented pipeline
1. Load only joint observations and sample IDs (optional user-supplied root poses). Never load simulator `gnd_poses`, commands, environment walls or synthetic contact events.
2. Register the selected local episode using **{c['anchorMode']}** anchoring. Stable mode uses the pinned repository's `stabilized_root_pose`/`StableCurve` to hold the better-matching half to the first selected posture. This is conditional local registration, not a global SLAM recreation.
3. Use unmodified pinned `free_space_quads` to construct every rectangular link from the internal root joint; union the sampled footprints exactly with Shapely. No interpolation between records is assumed.
4. Rasterize cell centers on a regular {c['gridSpacing']} m grid; record the first-observed sample of each cell. This explicitly differs from the repository's legacy `Grid` half-spacing and offset; no raster bitwise-parity claim is made.
5. Apply pinned `alpha_shape` with seeded 10⁻⁶ m jitter to all free-cell centers; selected alpha = {c['alphaSquared']} m² (squared circumradius). Preserve the source function's longest-loop convention. Do not count alpha-only fill as measured free space. The app does not run full local-node segmentation, contact probing, GPAC, ICP or global mapping.

## Results
| Quantity | Value |
|---|---:|
| Exact sampled footprint union | {m['exact_free_area']:.5f} m² |
| Raster center estimate | {m['raster_free_area']:.5f} m² |
| Alpha hypothesis area | {m['alpha_area']:.5f} m² |
| Unsupported alpha fill (still unknown) | {m['unsupported_area']:.5f} m² |
| Observed footprint area omitted by alpha | {m['omitted_free_area']:.5f} m² |
| Exact-union components / holes | {m['components']} / {m['holes']} |

The area estimates are deterministic geometry, not uncertainty bounds. The alpha sweep varies only squared circumradius while holding observed cell centers fixed; it is not a physical sensitivity analysis. Display boundaries are simplified by gridSpacing/6 with topology preservation; GeoJSON retains unsimplified union geometry in a local metric frame (not longitude/latitude).

## Interpretation limits
'''+''.join('- '+w+'\n' for w in r['warnings'])+'''
## Your data
Use NPZ or JSON with `joints` (samples × joints), optional `frame` (strictly increasing), optional `root_poses` (samples × 3: x m, y m, heading rad). Alternatively use CSV/XLSX with consecutive q0,q1,... columns, optional frame, and optional root_x,root_y,root_heading. The controls specify angle units and link geometry; input metadata does not override them. Demo angles are always radians. StableCurve mode requires exactly 39 joints. For other link counts choose fixed or supplied-pose registration. The JSON template is deliberately straight/zero, for schema illustration only.

Repository lineage: the modern port includes the dissertation-era free/unknown occupancy and alpha-shape approach. It is not equivalent to the 2009 paper's stable-pose peak/trough spline contour pipeline. The frontier here is not called a wall. No explicit repository license was found at the pinned revision; the download bundle contains this adapter and a pinned source fetcher, not a relicensed copy of the repository.
'''
    (output/'occupancy_report.md').write_text(report)
    template=dict(joints=[[0.]*39 for _ in range(3)],frame=[0,1,2],note='FORMAT TEMPLATE ONLY: zero angles; set upload units and dimensions in the controls. Optional root_poses contain x,y,heading in metres/metres/radians.')
    (output/'joint_history_template.json').write_text(json.dumps(template,indent=2))
    with zipfile.ZipFile(output/'self_occupancy_code.zip','w',zipfile.ZIP_DEFLATED) as z:
        z.write(APP/'occupancy_model.py','occupancy_model.py')
        z.write(APP/'fetch_reference.py','fetch_reference.py')
        z.writestr('requirements.txt','numpy\nscipy\nshapely>=2\npandas\nmatplotlib\nopenpyxl\nrequests\n')
        z.writestr('README.md','# Self-occupancy replay adapter\n\nReference: '+BASE+'/tree/'+COMMIT+'\n\nInstall requirements in your environment; run `python fetch_reference.py` to fetch the pinned geometry and recorded simulator fixture (the upstream repository has no explicit license; this does not grant redistribution rights). Then run `python occupancy_model.py --output results`. For your input use `--input joints.json --config occupancy_config.json`. Joint-angle units and link dimensions are controls, not inferred. See occupancy_report.md for assumptions.\n')
        z.write(output/'occupancy_config.json','occupancy_config.json')
        z.write(output/'occupancy_report.md','occupancy_report.md')
    return ['occupancy_report.md','occupancy_map.png','occupancy_metrics.xlsx','occupancy_results.json','occupancy_contours.geojson','occupancy_config.json','joint_history_template.json','self_occupancy_code.zip']

if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser();a.add_argument('--input');a.add_argument('--config');a.add_argument('--output',default='results');args=a.parse_args()
    c=json.loads(Path(args.config).read_text()) if args.config else {}
    if args.input: c['useRecordedDemo']=False
    result=run_analysis(c,args.input);save_results(result,args.output)
