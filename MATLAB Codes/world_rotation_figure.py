"""world_rotation_figure.py -- Fig. 1 of the manuscript: Coriolis parameter and rotation ratio f/N.

usage: python3 world_rotation_figure.py [OUT.jpg]   (default: ../figs/WorldRotation.jpg)

World map of |f| = 2 Omega |sin(latitude)|, with the latitudes at which f/N = 0.1 for a
deep-ocean buoyancy frequency N = 0.001 1/s (solid) and f/N = 0.012 for a pycnocline value
N = 0.01 1/s (dashed); poleward of these lines the rotation ratio exceeds the values used in the
study; the dependence of f/N on the latitude is described in the text.  Needs matplotlib and
basemap (coastlines).
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['STIXGeneral', 'DejaVu Serif'], 'mathtext.fontset': 'stix',
                     'font.size': 9, 'axes.linewidth': 0.6, 'xtick.direction': 'out', 'ytick.direction': 'out'})
OM = 7.2921159e-5
lat_deep = np.degrees(np.arcsin(0.1 * 1e-3 / (2 * OM)))      # f/N = 0.1,   N = 0.001 1/s
lat_pyc = np.degrees(np.arcsin(0.012 * 1e-2 / (2 * OM)))     # f/N = 0.012, N = 0.01 1/s
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figs', 'WorldRotation.jpg')

fig = plt.figure(figsize=(3.4, 2.85))
ax = fig.add_axes([0.02, 0.27, 0.96, 0.72])
m = Basemap(projection='robin', lon_0=0, resolution='c', ax=ax)
lon, lat = np.meshgrid(np.linspace(-180, 180, 721), np.linspace(-90, 90, 361))
X, Y = m(lon, lat)
pc = m.pcolormesh(X, Y, 1e4 * 2 * OM * np.abs(np.sin(np.radians(lat))), cmap='viridis', shading='gouraud', rasterized=True)
m.drawcoastlines(linewidth=0.35, color='k')
m.drawmapboundary(linewidth=0.6)
ll = np.linspace(-180, 180, 361)
for la, ls in ((lat_deep, '-'), (lat_pyc, '--')):
    for s in (1, -1):
        x, y = m(ll, np.full_like(ll, s * la)); m.plot(x, y, ls, color='w', lw=1.1)
cb = fig.colorbar(pc, ax=ax, orientation='horizontal', fraction=0.06, pad=0.03, aspect=35)
cb.set_label('$|f|$ $(10^{-4}\\,\\mathrm{s^{-1}})$', labelpad=1); cb.ax.tick_params(labelsize=8, length=2)
# legend for the two lines, outside the map
from matplotlib.lines import Line2D
h = [Line2D([], [], color='k', lw=1.1, ls='-'), Line2D([], [], color='k', lw=1.1, ls='--')]
ax.legend(h, ['$f/N=0.1$, $N=10^{-3}\\,\\mathrm{s^{-1}}$ (deep ocean, $\\pm%.0f^{\\circ}$)' % lat_deep,
              '$f/N=0.012$, $N=10^{-2}\\,\\mathrm{s^{-1}}$ (pycnocline, $\\pm%.0f^{\\circ}$)' % lat_pyc],
          loc='upper center', bbox_to_anchor=(0.5, -0.22), frameon=False, fontsize=8, handlelength=2.2)

fig.savefig(out, dpi=600, pil_kwargs={'quality': 95})
print('f/N = 0.1 for N = 0.001 at %.1f deg; f/N = 0.012 for N = 0.01 at %.1f deg' % (lat_deep, lat_pyc))
