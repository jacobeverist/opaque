"""Paper-grounded kinematic stress test; not a reproduction of ODE dynamics.
Everist & Shen (2009), doi:10.1109/ROBOT.2009.5152592.
Only numpy/scipy/pandas/matplotlib/openpyxl are required.
Run: python tube_mapping_model.py --out <directory> [--config config.json]
"""
from pathlib import Path
import json, argparse, math, shutil
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.spatial.distance import cdist

PARAMS = [
    dict(key='length', label='Segment length', unit='m', low=.12, high=.18, nominal=.15, source='Figure 10 axis; 0.12 m failure discussed in §VII'),
    dict(key='width', label='Segment width', unit='m', low=.01, high=.10, nominal=.05, source='Figure 10 axis (approximate bounds); nominal assumed'),
    dict(key='friction', label='Wall friction', unit='–', low=.1, high=10., nominal=1., source='Figure 10 logarithmic axis (approximate bounds); log-uniform sweep'),
    dict(key='tube', label='Tube width', unit='m', low=.40, high=.45, nominal=.425, source='§VII reported 0.40–0.45 m width envelope; uniform-width test tubes'),
    dict(key='amplitude', label='Joint amplitude', unit='deg', low=60., high=80., nominal=70., source='§III reports 70°; ±10° is an assumed stress range'),
    dict(key='noise', label='Joint noise SD', unit='deg', low=0., high=1., nominal=.25, source='Assumed sensor stress range; not reported'),
    dict(key='slip', label='Slip multiplier', unit='×', low=.5, high=1.5, nominal=1., source='Assumed multiplier on explicit synthetic slip law; not reported'),
]
DEFAULTS = dict(trajectories=8, seed=2009, tolerance=1., grid=7, length=.15, width=.05,
                friction=1., tube=.425, amplitude=70., noise=.25, slip=1.,
                xAxis='length', yAxis='friction')


def gait(n=40, amplitude=70., t=None):
    i = np.arange(n-1, dtype=float)
    q = np.deg2rad(amplitude)*np.sin(i*2*np.pi/8)
    if t is not None:
        a = 1.5*np.exp(-.5*((i-(t-.9*n))/5.)**2)
        b = 1.5*np.exp(-.5*((i-t)/9.)**2)
        mask = np.where((i<t-.9*n)|(i>t),1.,np.minimum(1.,np.maximum(a,b)))
        q *= mask
    return q


def forward(q, length, width=0.):
    theta = np.r_[0., np.cumsum(q)]
    theta -= np.mean(theta)
    nodes = np.vstack([np.zeros(2), np.cumsum(length*np.c_[np.cos(theta),np.sin(theta)],axis=0)])
    # Rectangle corners projected onto the transverse axis; more precise than +W.
    lo = np.minimum(nodes[:-1,1],nodes[1:,1])-width/2*np.abs(np.cos(theta))
    hi = np.maximum(nodes[:-1,1],nodes[1:,1])+width/2*np.abs(np.cos(theta))
    return nodes, float(hi.max()-lo.min())


def reach(p):
    return forward(gait(amplitude=p['amplitude']),p['length'],p['width'])[1]


def rot(a):
    return np.array([[np.cos(a),-np.sin(a)],[np.sin(a),np.cos(a)]])


def tube_curve(s, seed):
    # Reproducible family of smooth, non-branching tubes; not the authors' environments.
    phase = np.random.default_rng(int(seed)).uniform(-np.pi,np.pi,2)
    s = np.atleast_1d(s)
    y = 1.1*np.sin(s/4+phase[0])+.35*np.sin(s/1.7+phase[1])
    yp = 1.1/4*np.cos(s/4+phase[0])+.35/1.7*np.cos(s/1.7+phase[1])
    # x is a longitudinal parameter; arclength normalization is applied in run_case.
    return np.c_[s,y], np.arctan(yp)


def scan(s0,p,seed,span,deficit):
    # Contact locations sampled at roughly one stable-gait wavelength per side.
    count = max(4, int(np.ceil(40/8))+1)
    offsets = np.linspace(0,span,count)
    center, angle = tube_curve(s0,seed)
    center=center[0]; angle=float(angle[0])
    cp, ca = tube_curve(s0+offsets,seed)
    normals=np.c_[-np.sin(ca),np.cos(ca)]
    # When reach is insufficient, the inferred hull follows robot posture, not walls.
    lack=np.clip(deficit/.10,0,1)
    straight = center+np.c_[offsets,np.zeros_like(offsets)]@rot(angle).T
    cp=(1-lack)*cp+lack*straight
    normals=(1-lack)*normals+lack*np.tile([-np.sin(angle),np.cos(angle)],(count,1))
    contactwidth=min(p['tube'],reach(p))
    # Common-random-number perturbations: joint errors integrated along a chain.
    rng=np.random.default_rng(int(seed)+int(round(s0*10000))+719)
    q=gait(amplitude=p['amplitude'])
    e=rng.normal(0,np.deg2rad(p['noise']),len(q))
    true_nodes,_=forward(q,p['length'])
    noisy_nodes,_=forward(q+e,p['length'])
    drift=noisy_nodes-true_nodes
    inds=np.linspace(0,len(drift)-1,count).astype(int)
    perturb=drift[inds]@rot(angle).T
    dense=np.linspace(0,span,48)
    curves=[]
    for sign in [1,-1,0]:
        pts=cp+sign*contactwidth/2*normals+perturb
        local=(pts-center)@rot(angle)
        curves.append(CubicSpline(offsets,local,axis=0)(dense))
    return np.array(curves),center,angle


def curve_cost(z, previous, current):
    """§V: front/back endpoint clipping; k=10 uniform samples each way.
    Cubic curves are discretized at 48 points for nearest-curve queries.
    Curve order is front=current and back=previous; cost sums all 3 pairs.
    """
    moving=current@rot(z[2]).T+z[:2]
    total=0.
    for back,front in zip(previous,moving):
        # back terminates nearest the front origin; front terminates near back end.
        end=int(np.argmin(np.sum((front-back[-1])**2,axis=1)))
        start=int(np.argmin(np.sum((back-front[0])**2,axis=1)))
        if end<2 or start>len(back)-3:
            total += 100.+10.*np.linalg.norm(front[0]-back[-1]); continue
        f=front[:end+1]; b=back[start:]
        def uniform(v):
            ds=np.r_[0,np.cumsum(np.linalg.norm(np.diff(v,axis=0),axis=1))]
            u=np.linspace(0,ds[-1],10)
            return np.c_[np.interp(u,ds,v[:,0]),np.interp(u,ds,v[:,1])]
        # Algorithm 2: minimum distance to a piecewise-linear approximation
        # of the original opposing spline, not just nearest sampled vertices.
        def distances(points, curve):
            nearest=cdist(points,curve).argmin(axis=1)
            indices=np.clip(np.c_[nearest-1,nearest],0,len(curve)-2)
            a=curve[indices]; v=curve[indices+1]-a
            dif=points[:,None,:]-a
            t=np.clip(np.sum(dif*v,axis=2)/np.maximum(np.sum(v*v,axis=2),1e-15),0,1)
            return np.sqrt(np.min(np.sum((dif-t[:,:,None]*v)**2,axis=2),axis=1))
        total+=distances(uniform(f),back).sum()+distances(uniform(b),front).sum()
    return float(total)


def run_case(p, seed=2009, detail=False):
    """Chain self-posture transforms and contour-corrected transforms over 20 m.
    Dynamics are substituted by an explicitly assumed stochastic odometry law.
    """
    nodes,r=forward(gait(amplitude=p['amplitude']),p['length'],p['width'])
    span=float(nodes[-1,0]); span=max(span,2.0)
    # 20 m of centerline arclength; keyframes keep at least 40% local overlap.
    ss=np.linspace(0,22,1001); xy,_=tube_curve(ss,seed)
    arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xy,axis=0),axis=1))]
    final=float(np.interp(20.,arc,ss))
    steps=max(10,int(np.ceil(final/(span*.55))))
    starts=np.linspace(0,final,steps+1)
    deficit=max(0.,p['tube']-r)
    rng=np.random.default_rng(int(seed)+917)
    raw=np.zeros(3); corrected=np.zeros(3)
    raws=[raw.copy()]; corrs=[corrected.copy()]; truths=[]
    all_scans=[]
    previous=None; old_center=None; old_angle=None; fitcost=[]
    # Transparent phenomenological closure, deliberately not fitted to Figure 9/10:
    # low mu -> slip, high mu -> impaired progress, missing anchor -> catastrophic slip.
    slip_fraction=p['slip']*(.025/(p['friction']+.08)+.007*p['friction']+2.5*deficit/p['tube'])
    for j,s in enumerate(starts):
        cur,center,angle=scan(float(s),p,seed,span,deficit)
        if j==0:
            origin=center.copy(); origin_angle=angle
        truths.append(np.r_[(center-origin)@rot(origin_angle),angle-origin_angle])
        if j:
            relative=(center-old_center)@rot(old_angle)
            da=angle-old_angle
            distance=np.linalg.norm(relative)
            # Self-posture integration with synthetic translational/rotational anchor slip.
            z=np.r_[relative,da]
            # Proprioceptive error in the anchor-to-anchor kinematic displacement.
            noise_rng=np.random.default_rng(int(seed)+j*731+371)
            joint_error=noise_rng.normal(0,np.deg2rad(p['noise']),39)
            noisy_nodes,_=forward(gait(amplitude=p['amplitude'])+joint_error,p['length'])
            z[:2]+=(noisy_nodes[-1]-nodes[-1])*distance/span
            z[2]+=float(np.mean(joint_error))
            z[:2]+=distance*slip_fraction*np.array([.65+.25*rng.normal(),.45*rng.normal()])
            z[2]+=slip_fraction*(.045+.055*rng.normal())
            raw[:2]+=z[:2]@rot(raw[2]).T; raw[2]+=z[2]
            # General local optimizer as described by §V; bound search to minor-slip basin.
            bounds=[(z[0]-.65,z[0]+.65),(z[1]-.45,z[1]+.45),(z[2]-.18,z[2]+.18)]
            fit=minimize(curve_cost,z,args=(previous,cur),method='Powell',bounds=bounds,
                         options={'maxiter':6,'maxfev':90,'xtol':.002,'ftol':.002})
            zz=fit.x
            corrected[:2]+=zz[:2]@rot(corrected[2]).T; corrected[2]+=zz[2]
            raws.append(raw.copy()); corrs.append(corrected.copy()); fitcost.append(float(fit.fun))
        if detail:
            all_scans.append(cur.tolist())
        previous=cur; old_center=center; old_angle=angle
    truths=np.array(truths); raws=np.array(raws); corrs=np.array(corrs)
    result=dict(raw=float(np.linalg.norm(raws[-1,:2]-truths[-1,:2])),
                corrected=float(np.linalg.norm(corrs[-1,:2]-truths[-1,:2])),
                reach=r,margin=r-p['tube'],slip_fraction=slip_fraction,
                mean_cost=float(np.mean(fitcost)), steps=steps)
    if detail:
        walls=[]
        xy,a=tube_curve(np.linspace(0,final+span,250),seed)
        for sign in [1,-1]:
            pts=xy+sign*p['tube']/2*np.c_[-np.sin(a),np.cos(a)]
            walls.append(((pts-origin)@rot(origin_angle)).tolist())
        # Corrected scans give a map illustration; no contact detector is claimed.
        mapped=[]
        for pose,cur in zip(corrs,all_scans):
            cur=np.asarray(cur)
            mapped.append((cur@rot(pose[2]).T+pose[:2]).tolist())
        result.update(truth=truths.tolist(),odometry=raws.tolist(),estimated=corrs.tolist(),walls=walls,
                      scans=mapped,body=nodes.tolist())
    return result


def decode(u, ranges):
    p={}
    for value,d in zip(u,ranges):
        p[d['key']]=float(np.exp(np.log(d['low'])+value*np.log(d['high']/d['low']))) if d['key']=='friction' else float(d['low']+value*(d['high']-d['low']))
    return p


def run_analysis(config=None, progress=print):
    cfg={**DEFAULTS,**(config or {})}
    ranges=[{**p} for p in PARAMS]
    for p in ranges:
        p['low']=float(cfg.get(p['key']+'Low',p['low']))
        p['high']=float(cfg.get(p['key']+'High',p['high']))
        if not np.isfinite([p['low'],p['high']]).all() or p['high']<=p['low']:
            raise ValueError('Each parameter range must have finite low < high: '+p['label'])
        if p['low']<0 or (p['key']!='noise' and p['low']==0):
            raise ValueError('Positive ranges required (noise may start at zero).')
    nominal={p['key']:float(cfg[p['key']]) for p in ranges}
    if any(not np.isfinite(v) or v<=0 for k,v in nominal.items() if k!='noise') or nominal['noise']<0:
        raise ValueError('Nominal parameters must be positive; noise must be nonnegative.')
    seed=int(cfg['seed']); r=int(cfg['trajectories']); d=len(ranges)
    if not 0<=seed<2**32-1: raise ValueError('Seed must be an integer in [0, 2^32−2].')
    if not 3<=int(cfg['grid'])<=15: raise ValueError('Use a grid resolution from 3 to 15.')
    if not np.isfinite(float(cfg['tolerance'])) or float(cfg['tolerance'])<=0: raise ValueError('Error tolerance must be positive and finite.')
    if not 2<=r<=32: raise ValueError('Use 2–32 Morris trajectories.')
    progress('Computing the selected 20 m trajectory…')
    selected=run_case(nominal,seed,True)
    effects={m:np.zeros((r,d)) for m in ['raw','corrected']}; samples=[]
    rng=np.random.default_rng(seed); delta=.6
    # Morris six-level grid, randomized orientations, step delta=p/[2(p-1)].
    for t in range(r):
        u=rng.choice([0.,.2,.4],d)
        signs=rng.choice([-1,1],d)
        u=np.where(signs>0,u,1-u)
        order=rng.permutation(d)
        p=decode(u,ranges); before=run_case(p,seed)
        samples.append(dict(trajectory=t,step=0,**p,raw=before['raw'],corrected=before['corrected']))
        for step,k in enumerate(order):
            v=u.copy(); v[k]+=signs[k]*delta
            after=run_case(decode(v,ranges),seed)
            for metric in effects:
                effects[metric][t,k]=(after[metric]-before[metric])/(signs[k]*delta)
            samples.append(dict(trajectory=t,step=step+1,**decode(v,ranges),raw=after['raw'],corrected=after['corrected']))
            u=v; before=after
        progress(f'Morris trajectory {t+1}/{r} complete')
    ranked=[]
    boot=np.random.default_rng(seed+1).integers(0,r,(600,r))
    for k,p in enumerate(ranges):
        e=effects['corrected'][:,k]; b=np.abs(e)[boot].mean(axis=1)
        ranked.append(dict(parameter=p['label'],key=p['key'],mu_star=float(np.abs(e).mean()),
                           mu=float(e.mean()),sigma=float(e.std(ddof=1)),
                           ci_low=float(np.quantile(b,.025)),ci_high=float(np.quantile(b,.975)),
                           raw_mu_star=float(np.abs(effects['raw'][:,k]).mean()),unit=p['unit']))
    ranked.sort(key=lambda x:x['mu_star'],reverse=True)
    progress('Mapping the two-parameter failure surface…')
    xd=next(p for p in ranges if p['key']==cfg['xAxis']); yd=next(p for p in ranges if p['key']==cfg['yAxis'])
    if xd['key']==yd['key']: raise ValueError('Choose different heat-map axes.')
    def axis(d):
        return np.geomspace(d['low'],d['high'],int(cfg['grid'])) if d['key']=='friction' else np.linspace(d['low'],d['high'],int(cfg['grid']))
    xs,ys=axis(xd),axis(yd)
    grid=[]; margins=[]; heatrows=[]
    for y in ys:
        row=[]; mr=[]
        for x in xs:
            p={**nominal,xd['key']:float(x),yd['key']:float(y)}
            out=run_case(p,seed)
            row.append(out['corrected']); mr.append(out['margin'])
            heatrows.append({**p,'corrected_error_m':out['corrected'],'raw_error_m':out['raw'],'anchor_margin_m':out['margin']})
        grid.append(row); margins.append(mr)
    # Direct geometric reach threshold for length; fixed joint geometry means span ∝ L.
    nodes,_=forward(gait(amplitude=nominal['amplitude']),1.,0.)
    from scipy.optimize import brentq
    f=lambda length: reach({**nominal,'length':length})-nominal['tube']
    critical=float(brentq(f,.001,1.)) if f(.001)*f(1.)<0 else None
    threshold=[]
    for j in range(len(ys)):
        for i in range(len(xs)-1):
            a,b=grid[j][i]-cfg['tolerance'],grid[j][i+1]-cfg['tolerance']
            if a*b<0:
                threshold.append(dict(y=float(ys[j]),x_low=float(xs[i]),x_high=float(xs[i+1])))
    return dict(config=cfg,ranges=ranges,nominal=nominal,selected=selected,ranking=ranked,
                morris_samples=samples,heat_rows=heatrows,
                heat=dict(x=xs.tolist(),y=ys.tolist(),z=grid,margin=margins,xkey=xd['key'],ykey=yd['key'],
                          xlabel=xd['label']+' ('+xd['unit']+')',ylabel=yd['label']+' ('+yd['unit']+')'),
                thresholds=threshold,critical_length=critical,evaluations=1+r*(d+1)+len(xs)*len(ys),
                provenance='Kinematic reconstruction with assumed slip/contact closure; not ODE replication or observed data.')


def report(result):
    r=result; p=r['nominal']; s=r['selected']; top=r['ranking'][0]
    lines=['# Stress-test tube mapping — computational report','',
    '**Scope:** paper-grounded kinematic reconstruction with synthetic slip and contact contours; not a replication of the original Open Dynamics Engine experiments. No original trajectories or code were supplied. All tool-generated trajectories and errors are simulated.', '',
    '## Selected scenario',
    f"- Corrected termination error: **{s['corrected']:.3f} m**; self-posture odometry: **{s['raw']:.3f} m** over 20 m of true centerline arclength.",
    f"- Transverse body-envelope reach: **{s['reach']:.3f} m**; tube width {p['tube']:.3f} m; geometric anchor margin **{1000*s['margin']:.1f} mm**.",
    f"- At this amplitude, body width and tube width, the first reach ≥ width crossing is at **L ≈ {r['critical_length']:.4f} m**. This is a geometric necessary condition, not a dynamic guarantee of stable anchoring.",
    f"- Highest corrected-error Morris μ*: **{top['parameter']}**, {top['mu_star']:.3f} m per unit normalized factor. Rankings depend on the specified ranges and assumed closure.",'',
    ('**Validation flag:** contour correction worsens the selected error. This reconstruction does not recover the paper’s reported improvement in this scenario; treat all error sensitivities as provisional.' if s['corrected']>s['raw'] else '**Validation flag:** correction improves this synthetic scenario, but this is not validation against the original simulation data.'), '',
    '## What is reconstructed from the paper',
    '- §III / Algorithm 1: qᵢ = jointAmp sin(i·2π/8) fmask(i,t), with n=40, jointAmp=70°, T=36, σ₁=5, σ₂=9. The two clamped Gaussians and padded unit steps are implemented. Stable-pose kinematics use mask=1.',
    '- §IV: reference-frame changes are composed in SE(2). The no-slip limit is computed from geometry; physical reference-point activation based on a variance window is not reproduced, because its threshold and window are unspecified.',
    '- §V / Algorithm 2: peak, trough and centerline cubic splines; front/back comparable sections; k=10 samples each direction; sum of nearest-curve distances; local (x,y,θ) optimization initialized by odometry. Nearest-curve queries use continuous point-to-segment distances on 48-point spline discretizations. Powell optimization (maximum 90 objective evaluations / six iterations per fit) and bounds are implementation assumptions; budget-limited fits need not converge.',
    '- §VII: 20 m tube, 40 segments, 0.40–0.45 m width envelope, termination error (Euclidean endpoint position error) as the principal outcome. Tool tubes have constant width per run within that reported envelope, unlike the original varying-width environments.', '',
    '## Explicit substitutions and limits',
    '- No rigid-body/contact dynamics engine is run. Friction-to-slip response is an assumed closure, not inferred from the paper: slip_fraction = multiplier · [0.025/(μ+0.08) + 0.007μ + 2.5 max(0,D−reach)/D]. The constants have no empirical calibration. This imposes low-friction slipping and high-friction impairment qualitatively; it does not validate either effect quantitatively.',
    '- Each keyframe odometry increment adds translation d·slip_fraction·(0.65+0.25Z₁, 0.45Z₂) and rotation slip_fraction·(0.045+0.055Z₃), with common seeded standard-normal draws. Joint-angle noise also perturbs the anchor-to-anchor displacement: the difference of noisy and nominal forward-kinematic endpoints is scaled by keyframe step / body span; the mean joint error perturbs orientation. This is a kinematic error approximation, not a simulated variance-window anchor detector.',
    '- Synthetic contact hulls are sampled from smooth analytic tube walls at six contact stations per side and interpolated with cubic splines. These are not contact points recovered by solving constrained robot dynamics. For deficient reach, the hull blends toward the straight body frame by clip((D−reach)/0.10,0,1). Joint noise is propagated using differences of noisy and true forward kinematics.',
    '- The stable-pose reach uses the transverse envelope of rectangular links in the mean-heading frame. It tests whether the calibrated shape can span a straight tube; it ignores force balance, compliance, collision feasibility and curved-wall anchoring.',
    '- The tube is generated by y=1.1 sin(s/4+φ₁)+0.35 sin(s/1.7+φ₂), with phases drawn from the seed. The 20 m interval is set by numerical arclength. The scanned body extends beyond the terminal reference point.',
    '- The map view shows true walls, raw/corrected reference points and inferred contact contours. Active contact detection and swept-polygon free-space occupancy (§VI) are not implemented; no occupancy accuracy is asserted.',
    '- Model ranking and thresholds are conditional exploratory results, not measured robot performance or statistical confirmation of the paper. Optimizer ambiguity can worsen correction in weakly informative or non-overlapping contours.', '',
    '## Global sensitivity and threshold method',
    f"Morris screening: {r['config']['trajectories']} randomized trajectories, six-level starting grid, normalized step Δ=0.6, {len(r['ranges'])} independent factors. Friction is log-uniform; other factors are uniform. μ* is mean absolute elementary effect, σ is effect standard deviation (nonlinearity/interaction indicator), μ is signed mean. 95% intervals bootstrap trajectories 600 times and quantify screening variability only, not model uncertainty. All evaluations use one common tube/noise seed ({r['config']['seed']}) to isolate parameter effects. This is not a Sobol variance decomposition. Multi-seed validation is needed before prioritizing hardware changes.",
    f"The {r['config']['grid']}×{r['config']['grid']} error heat map holds non-axis factors at the selected nominal values. White/black contours in exports indicate the user-selected {r['config']['tolerance']:.2f} m tolerance where crossed; separate zero-margin boundaries indicate loss of geometric reach. Tolerance crossings are reported as grid brackets, not precise bifurcations. Non-monotonicity may arise from local contour fits.", '',
    '## Parameter provenance','', '| Factor | Range | Nominal | Basis |','|---|---:|---:|---|']
    for d in r['ranges']:
        lines.append(f"| {d['label']} ({d['unit']}) | {d['low']:g}–{d['high']:g} | {p[d['key']]:g} | {d['source']} |")
    lines += ['', '## Corrected termination-error screening','', '| Rank | Factor | μ* (m) | Bootstrap 95% interval | σ (m) | Raw μ* (m) |','|---:|---|---:|---:|---:|---:|']
    for i,d in enumerate(r['ranking']):
        lines.append(f"| {i+1} | {d['parameter']} | {d['mu_star']:.3f} | {d['ci_low']:.3f}–{d['ci_high']:.3f} | {d['sigma']:.3f} | {d['raw_mu_star']:.3f} |")
    lines += ['', '## Comparison with reported outcomes',
    'The paper reports one illustrative endpoint error decreasing from 4.57 m to 0.516 m (Figure 9 / §VII). It reports severe degradation at L=0.12 m, little segment-width effect, and correction of low-friction drift. These values and conclusions are source context, not calibration targets or generated results. Figure 10 bounds were read visually; individual scatter values were not digitized. The tool can test qualitative consistency but cannot reproduce the original ten-environment statistics without the original ODE setup, friction/contact parameters, world seeds and trajectories.', '',
    '## Reproducibility',
    'Run `python tube_mapping_model.py --out results --config run_config.json` after installing numpy, scipy, pandas, matplotlib and openpyxl. Default runs use eight Morris trajectories and a 7×7 conditional grid. The workbook includes every evaluation and parameter provenance. The JSON contains full plotting data and configuration. Pass a JSON configuration with `--config` to change factor ranges using keys such as lengthLow/lengthHigh. Change the seed to check environment dependence.', '',
    '## Source',
    'Everist, J. & Shen, W.-M. (2009). Mapping opaque and confined environments using proprioception. IEEE ICRA. DOI: https://doi.org/10.1109/ROBOT.2009.5152592',
    'Author-hosted full text: https://robots.isi.edu/prl/everist2009_mapping_opaque_environments.pdf']
    return '\n'.join(lines)+'\n'


def save_results(result, out):
    import pandas as pd
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    (out/'results.json').write_text(json.dumps(result,allow_nan=False))
    (out/'run_config.json').write_text(json.dumps(result['config'],indent=2))
    (out/'report.md').write_text(report(result))
    with pd.ExcelWriter(out/'sensitivity_results.xlsx',engine='openpyxl') as w:
        pd.DataFrame(result['ranking']).to_excel(w,sheet_name='Morris ranking',index=False)
        pd.DataFrame(result['morris_samples']).to_excel(w,sheet_name='Morris evaluations',index=False)
        pd.DataFrame(result['heat_rows']).to_excel(w,sheet_name='Heat map',index=False)
        pd.DataFrame(result['ranges']).to_excel(w,sheet_name='Parameter provenance',index=False)
        pd.DataFrame(result['thresholds'],columns=['y','x_low','x_high']).to_excel(w,sheet_name='Tolerance crossings',index=False)
        pd.DataFrame([dict(key=k,value=v) for k,v in result['config'].items()]).to_excel(w,sheet_name='Run config',index=False)
        for sheet in w.sheets.values():
            sheet.freeze_panes='A2'; sheet.auto_filter.ref=sheet.dimensions
            for col in sheet.columns:
                width=min(70,max(14,max(len(str(c.value or '')) for c in col)+2))
                sheet.column_dimensions[col[0].column_letter].width=width
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    h=result['heat']; s=result['selected']; z=np.array(h['z']); mar=np.array(h['margin'])
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    im=ax.pcolormesh(h['x'],h['y'],z,cmap='magma_r',shading='nearest')
    tol=result['config']['tolerance']
    if z.min()<tol<z.max(): ax.contour(h['x'],h['y'],z,levels=[tol],colors=['white'],linewidths=1.8)
    if mar.min()<0<mar.max(): ax.contour(h['x'],h['y'],mar,levels=[0],colors=['cyan'],linewidths=1.5,linestyles='--')
    if h['xkey']=='friction': ax.set_xscale('log')
    if h['ykey']=='friction': ax.set_yscale('log')
    ax.set(xlabel=h['xlabel'],ylabel=h['ylabel'],title='Conditional corrected termination error · synthetic model')
    fig.colorbar(im,ax=ax,label='Termination error (m)')
    fig.savefig(out/'termination_error_heatmap.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    ranking=list(reversed(result['ranking']))
    vals=np.array([v['mu_star'] for v in ranking]); low=np.array([v['ci_low'] for v in ranking]); high=np.array([v['ci_high'] for v in ranking])
    ax.barh([v['parameter'] for v in ranking],vals,color='#117d8a')
    ax.errorbar(vals,np.arange(len(vals)),xerr=np.maximum(0,np.vstack([vals-low,high-vals])),fmt='none',color='#24313c',capsize=3)
    ax.set(xlabel='Morris μ* (m / normalized factor)',title='Global sensitivity · corrected termination error')
    fig.savefig(out/'sensitivity_ranking.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for wall in s['walls']:
        a=np.array(wall); ax.plot(a[:,0],a[:,1],color='#b9c8cf',lw=2)
    for key,label,color in [('truth','True reference trajectory','#253440'),('odometry','Self-posture + synthetic slip','#df8e43'),('estimated','Contour-corrected','#008c91')]:
        a=np.array(s[key]); ax.plot(a[:,0],a[:,1],'.-',label=label,color=color)
    ax.set(xlabel='x (m)',ylabel='y (m)',title='20 m proprioceptive mapping · synthetic · unequal axis scales'); ax.set_aspect('auto'); ax.legend(loc='best',fontsize=8)
    fig.savefig(out/'trajectory_comparison.png',dpi=180); plt.close(fig)
    from zipfile import ZipFile, ZIP_DEFLATED
    with ZipFile(out/'tube_mapping_code.zip','w',ZIP_DEFLATED) as z:
        z.write(Path(__file__),arcname='tube_mapping_model.py')
        z.write(out/'run_config.json',arcname='run_config.json')
        z.write(out/'report.md',arcname='report.md')
        z.writestr('README.md', '# Reproduce the tube mapping stress test\n\nRequires Python 3 with numpy, scipy, pandas, matplotlib and openpyxl.\n\nRun: `python tube_mapping_model.py --out results --config run_config.json`\n\nThe default calculation runs 114 model cases. Slip and contact dynamics are assumed, not an ODE replication. See report.md for provenance and validation limitations.\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__); ap.add_argument('--out',required=True); ap.add_argument('--config')
    args=ap.parse_args(); cfg=json.loads(Path(args.config).read_text()) if args.config else {}
    save_results(run_analysis(cfg),args.out)
