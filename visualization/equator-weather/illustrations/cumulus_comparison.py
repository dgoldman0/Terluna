"""Compare the saved lunar and terrestrial CM1 clouds on the same distance scale."""
import json
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from climate.crm import cm1_files, cm1_output, elec_analysis, ring_analysis


def snapshot(case_name, number, expected):
    case = ring_analysis.RUNS / case_name
    raw = case / f'cm1out_t{number:06d}_s.dat'
    digest = cm1_files.sha256(raw)
    if digest != expected:
        raise ValueError(f'Unexpected SHA-256 for {raw}: {digest}')
    return case, ring_analysis.read_snapshot(case, number), digest


ink = '#173d45'
water = '#3a858c'
grey = '#536c70'

def panel(ax, data, z, interfaces, center, indices, x, dx, title, when, top_precision, base_precision):
    cloud = (data['qc'] + data['qi']) >= ring_analysis.CLOUD_KG_KG
    levels = np.flatnonzero(cloud[:,center])
    top,base = z[levels[-1]],z[levels[0]]
    temp = cm1_output.temperature({'th':data['th'][:,center], 'prs':data['prs'][:,center]}) - 273.15
    assert (data['qi'][:,indices][cloud[:,indices]] == 0).all()
    assert data['prate'][center] == 0
    ax.set_aspect('equal', adjustable='box')
    ax.set(xlim=(-12,12), ylim=(0,20), xticks=[-10,-5,0,5,10], yticks=[0,4,8,12,16,20])
    ax.set_facecolor('#f4f7f6')
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color('#8d9991')
    ax.tick_params(length=0,pad=5, labelsize=9.5)
    ax.grid(axis='y',color='#d5e0de',lw=.8)
    ax.set_axisbelow(True)
    ax.text(0,1.17,title,transform=ax.transAxes,fontsize=15.5,weight='bold')
    ax.text(0,1.085,when,transform=ax.transAxes,fontsize=10,color=grey)
    for offset, column in zip(x, indices):
        if -12 - dx / 2 <= offset <= 12 + dx / 2:
            for k in np.flatnonzero(cloud[:,column] & (z<=20)):
                ax.add_patch(Rectangle((offset-dx/2,interfaces[k]), dx,interfaces[k+1]-interfaces[k],
                                       facecolor=water,edgecolor='#fcfbf7',lw=.8,zorder=3))
    center_x = x[list(indices).index(center)]
    ax.scatter([center_x],[top],s=24,facecolor=ink,edgecolor='white',linewidth=.75,zorder=5)
    ax.annotate(f'Top {top:.{top_precision}f} km   {temp[levels[-1]]:+.1f} °C',
                xy=(center_x,top),xytext=(center_x-1.0,top+2.05),ha='center',fontsize=10.5,
                color=ink,weight='bold',arrowprops={'arrowstyle':'-','lw':.8,'color':grey,'shrinkA':2,'shrinkB':3},
                zorder=6)
    ax.text(.012,-.202,f'Lowest cloudy level   {base:.{base_precision}f} km', transform=ax.transAxes,
            fontsize=10,color=grey)
    return base, top, temp[levels[-1]]


def main():
    moon_case, moon, moon_sha = snapshot(
        'ring', 439, 'ecc25188feb599557e553afaa277b5087856e92f546923ef6d54f4bf65f2579d')
    earth_case, earth, earth_sha = snapshot(
        'supercell_elec', 3, 'e38b28a5a619576457e8f1230c2247a109ba217243fb22e8c704954baac24544')
    moon_grid = ring_analysis.case_geometry(moon_case)
    earth_grid = json.loads((earth_case / 'case.json').read_text())['grid']
    earth_y = 61
    earth_x = 56
    earth_center = earth_y * earth_grid['nx'] + earth_x
    earth_z = elec_analysis.heights_km(earth_case / 'cm1out_s.ctl')
    earth_dz = earth_grid['dz_m'] / 1000
    earth_interfaces = np.r_[earth_z - earth_dz / 2, earth_z[-1] + earth_dz / 2]

    plt.rcParams.update({'font.family': 'DejaVu Sans','font.size':10.5, 'text.color':'#1e363b',
                         'axes.labelcolor':'#30474a', 'xtick.color':'#4c6568', 'ytick.color':'#4c6568'})
    fig, panels = plt.subplots(1, 2, sharey=True, figsize=(10.6,6.9))
    fig.patch.set_facecolor('#fcfbf7')
    fig.subplots_adjust(left=.084, right=.965, top=.73, bottom=.235, wspace=.12)
    fig.text(.084,.933,'Two warm cumulus clouds in CM1',fontsize=23,weight='bold')
    fig.text(.084,.875,'Both contained liquid droplets. Surface rain directly beneath each cloud was 0 mm/h.',fontsize=12.1,color='#456064')
    moon_indices = np.arange(718,724)
    moon_dx = moon_grid['dx'] / 1000
    moon_x = (moon_indices - 720.5) * moon_dx
    earth_row = earth_y * earth_grid['nx']
    earth_indices = earth_row + np.arange(42,70)
    earth_dx = earth_grid['dx_m'] / 1000
    earth_h = (earth_indices - earth_row - 55) * earth_dx
    lm = panel(panels[0], moon, moon_grid['zh']/1000, moon_grid['zw']/1000, 721,
               moon_indices, moon_x, moon_dx, 'Open Moon',
               'Equatorial land, 56 Earth minutes after local noon', 1, 1)
    le = panel(panels[1], earth, earth_z, earth_interfaces, earth_center, earth_indices, earth_h,
               earth_dx, 'Earth', 'First cloud in the supercell simulation, 10 minutes in', 2, 2)
    assert np.allclose(lm,[13.778,16.129,7.664],atol=.003)
    assert np.allclose(le,[1.75,2.75,6.4],atol=.05)
    panels[0].set_ylabel('Altitude above the ground (km)',labelpad=8)
    for ax in panels:
        ax.set_xlabel('Distance across the cloud (km)',labelpad=5,fontsize=10)
    fig.text(.084,.085,'Teal shows the original model cells on a common kilometre scale. Each height label marks a cell centre.',
             fontsize=10,color=ink)
    fig.text(.084,.046,'Horizontal grid spacing was 6 km on the Open Moon and 1 km on Earth. These are individual examples from different experiments.',
             fontsize=9,color=grey)
    target = ROOT / 'research/runs/equator-weather/cumulus-earth-moon.png'
    target.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(target,dpi=170,facecolor=fig.get_facecolor(),metadata={
        'Title':'Two warm cumulus clouds in CM1',
        'Description':f"CM1 r22.0. ring output 439, raw SHA-256 {moon_sha}, second-cycle model day 54.75, 0-based column 721. supercell_elec output 3, raw SHA-256 {earth_sha}, elapsed 600 s, 0-based row 61 and column 56. The plotted mask uses cloud liquid + cloud ice >= 1e-5 kg/kg. All plotted cloudy cells had zero cloud ice. Temperatures use climate.crm.cm1_output.temperature. Heights from input_grid_z and cm1out_s.ctl. The two panels use the same physical scale. The rectangular marks are the model cells, not optical reconstructions."})
    plt.close(fig)
    print(f'{target}   Open Moon {lm}   Earth {le}')
    print(f'Verified input digests {moon_sha} and {earth_sha}')


if __name__ == '__main__':
    main()
