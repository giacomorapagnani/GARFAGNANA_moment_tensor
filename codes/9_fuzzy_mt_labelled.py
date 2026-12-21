#!/opt/homebrew/opt/python@3.11/bin/python3.11
'''
Fuzzy MT plot (as in the grond report) with station names on the polarity dots.

Grond's "Fuzzy MT" plot draws the P polarity picks used in the inversion
(PhasePickTargets) on the focal sphere, but without labels. This script
redraws the same figure and writes the station code next to every dot.

Dots are placed exactly as grond does: azimuth and takeoff angle of the
P ray (from the GF store, '{stored:P}') for the MEAN model of the ensemble,
lower hemisphere (rays going up are mirrored).

  filled dot  = observed polarity +1 (compression, first motion up)
  open dot    = observed polarity -1 (dilatation, first motion down)
  (as in grond: on a black background a filled dot looks like a ring, so
   the sign is also written in the label: 'STA +' / 'STA -')
  red edge    = observed polarity disagrees with the mean model

Most rays to the near stations go UP (takeoff > 90 deg): grond plots them
on the lower hemisphere at azimuth + 180, so a dot is often on the opposite
side from the station on the map.

NOTE: observed polarities are read from the CURRENT markers file
(MARKERS/<event_name>), not from the state at run time. If a pick was
changed after the run, its fill here differs from the report.

Usage (from the project root or from codes/):
  ./9_fuzzy_mt_labelled.py runs/<run1>.grun [runs/<run2>.grun ...]
Output: PLOTS/FUZZY_MT_LABELLED/<run name>.png and a table on stdout.
'''

import os
import sys

import numpy as num
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

from pyrocko import marker as pmarker
from pyrocko.plot import beachball, mpl_color

import grond
from grond import stats
from grond.targets.phase_pick.target import PhasePickTarget

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)
OUTDIR = os.path.join(PROJECT, 'PLOTS', 'FUZZY_MT_LABELLED')


def read_polarities(markers_path, phasename):
    '''{(net, sta, loc): polarity} from a snuffler markers file.'''
    pol = {}
    for m in pmarker.load_markers(markers_path):
        if isinstance(m, pmarker.PhaseMarker) \
                and m.get_phasename() == phasename:
            p = m.get_polarity()
            if p in (1, -1):
                net, sta, loc, _ = m.one_nslc()
                pol[(net, sta, loc)] = p
    return pol


def project_lower(azi, takeoff, scale):
    '''Same projection grond uses for the dots.'''
    azi = num.array(azi, dtype=float)
    takeoff = num.array(takeoff, dtype=float)
    upper = takeoff > 90.
    azi[upper] += 180.
    takeoff[upper] = 180. - takeoff[upper]
    rtp = num.ones((azi.size, 3))
    rtp[:, 1] = num.deg2rad(takeoff)
    rtp[:, 2] = num.deg2rad(90. - azi)
    points = beachball.numpy_rtp2xyz(rtp)
    return (0.5 * scale * beachball.project(points)).T


def place_labels(x, y, r_ball, min_dist):
    '''
    Simple label placement: start radially outward from each dot, then push
    overlapping labels apart a few times.
    '''
    ang = num.arctan2(y, x)
    r = num.hypot(x, y)
    # dots near the centre: push label to the right
    ang[r < 0.05 * r_ball] = 0.
    d = 0.09 * 2 * r_ball
    lx = x + d * num.cos(ang)
    ly = y + d * num.sin(ang)
    for _ in range(200):
        moved = False
        for i in range(lx.size):
            for j in range(i + 1, lx.size):
                dx, dy = lx[j] - lx[i], ly[j] - ly[i]
                dist = num.hypot(dx, dy)
                if dist < min_dist:
                    if dist < 1e-9:
                        dx, dy, dist = 0., 1., 1.
                    push = 0.5 * (min_dist - dist)
                    lx[i] -= push * dx / dist
                    ly[i] -= push * dy / dist
                    lx[j] += push * dx / dist
                    ly[j] += push * dy / dist
                    moved = True
        if not moved:
            break
    return lx, ly


def make_plot(rundir):
    env = grond.Environment([rundir])
    config = env.get_config()
    problem = env.get_problem()
    history = env.get_history(subset='harvest')
    engine = config.engine_config.get_engine()

    event_name = problem.base_source.name
    targets = [t for t in problem.targets
               if isinstance(t, PhasePickTarget) and t.weight_polarity > 0.]
    if not targets:
        print('%s: no polarity targets, skipping' % rundir)
        return

    markers_path = os.path.join(PROJECT, 'MARKERS', event_name)
    pol_obs = read_polarities(markers_path, targets[0].pick_phasename)

    models = history.models
    misfits = history.misfits
    best_mt = problem.get_source(
        stats.get_best_x(problem, models, misfits)).pyrocko_moment_tensor()
    mean_source = problem.get_source(stats.get_mean_x(models))
    mean_mt = mean_source.pyrocko_moment_tensor()
    mts = [problem.get_source(x).pyrocko_moment_tensor() for x in models]

    rows = []
    for t in targets:
        store = engine.get_store(t.store_id)
        _, takeoff = store.t(t.pick_synthetic_traveltime, mean_source, t,
                             attributes=['takeoff_angle'])
        azi = mean_source.azibazi_to(t)[0] % 360.
        dist = mean_source.distance_to(t)
        amp = beachball.amplitudes(mean_mt, [azi], [takeoff])[0]
        syn = -1 if amp < 0. else 1
        obs = pol_obs.get(tuple(t.codes[:3]))
        rows.append((t.codes[1], azi, takeoff, dist, obs, syn))

    scale = 10.
    rb = 0.5 * scale
    fig = plt.figure(figsize=(8., 8.))
    ax = fig.add_axes([0.05, 0.05, 0.9, 0.86], aspect=1.0)

    beachball.plot_fuzzy_beachball_mpl_pixmap(
        mts, ax, best_mt, beachball_type='full', size=scale,
        size_units='data', position=(0., 0.), color_t='black',
        edgecolor='black', best_color=mpl_color('scarletred2'))

    x, y = project_lower([r[1] for r in rows], [r[2] for r in rows], scale)
    lx, ly = place_labels(x, y, rb, min_dist=0.075 * scale)

    for (sta, azi, tko, dist, obs, syn), xi, yi, lxi, lyi in zip(
            rows, x, y, lx, ly):
        mismatch = obs is not None and obs != syn
        if obs is None:
            mfc, mec = 'grey', 'black'
        elif obs > 0:
            mfc, mec = 'black', 'white'
        else:
            mfc, mec = 'white', 'black'
        if mismatch:
            mec = 'red'
        ax.plot(xi, yi, 'o', ms=9., mew=2. if mismatch else 1.,
                mfc=mfc, mec=mec, zorder=10)
        ax.plot([xi, lxi], [yi, lyi], '-', color='tab:blue', lw=0.7,
                zorder=9)
        sign = {1: ' +', -1: ' \u2212'}.get(obs, ' ?')
        ax.text(lxi, lyi, sta + sign, ha='center', va='center', fontsize=9,
                color='red' if mismatch else 'black', zorder=11,
                bbox=dict(boxstyle='round,pad=0.15', fc='white',
                          ec='tab:blue', lw=0.6, alpha=0.9))

    for lab, (tx, ty) in (('N', (0, 1.06)), ('E', (1.06, 0)),
                          ('S', (0, -1.06)), ('W', (-1.06, 0))):
        ax.text(tx * rb, ty * rb, lab, ha='center', va='center',
                fontsize=10, color='grey')

    lim = 1.35 * rb
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_axis_off()
    run_name = os.path.basename(os.path.normpath(rundir)).replace('.grun', '')
    fig.suptitle(run_name + '\n'
                 'label sign = observed P polarity   '
                 'red: obs != mean model', fontsize=10)

    os.makedirs(OUTDIR, exist_ok=True)
    fn = os.path.join(OUTDIR, run_name + '.png')
    fig.savefig(fn, dpi=150)
    plt.close(fig)

    print('\n' + run_name)
    print('  %-6s %7s %8s %8s %4s %4s' % (
        'sta', 'azi', 'takeoff', 'dist_km', 'obs', 'syn'))
    for sta, azi, tko, dist, obs, syn in sorted(rows, key=lambda r: r[1]):
        print('  %-6s %7.1f %8.1f %8.1f %4s %4s%s' % (
            sta, azi, tko, dist / 1e3,
            '%+d' % obs if obs is not None else '?', '%+d' % syn,
            '   <-- mismatch' if obs is not None and obs != syn else ''))
    print('  saved: %s' % fn)


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for rundir in sys.argv[1:]:
        make_plot(os.path.abspath(rundir))
