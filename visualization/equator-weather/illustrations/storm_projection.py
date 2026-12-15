"""Composition reference for a speculative photograph of one saved CM1 volume.

The camera projection and hydrometeor fields are quantitative. The daylight
shading, particle cross sections and ground are presentation approximations.
"""
from pathlib import Path
import json
import sys

import numpy as np
from PIL import Image
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates, gaussian_filter

root = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(root))
from climate.crm import cm1_files, elec_analysis, ring_analysis
from illumination.sky.colour_matching import M_XYZ_RGB
from shared.constants import MOON_RADIUS

def main():
    record = json.loads(Path(__file__).with_name('equatorial-storm-view.json').read_text())
    archive = root / record['snapshot_path']
    case = archive.parent
    number = record['snapshot']
    if archive.name != f'cm1out_t{number:06d}_s.dat' or case.name != record['case']:
        raise ValueError('The storm record and snapshot path disagree')
    for path, expected in [(archive, record['snapshot_sha256']),
                           (root / record['track_product'], record['track_product_sha256'])]:
        if cm1_files.sha256(path) != expected:
            raise ValueError(f'Unexpected SHA-256 for {path}')
    snapshot = ring_analysis.read_snapshot(case, number)
    output = root / 'research/runs/equator-weather/illustrations'
    output.mkdir(parents=True, exist_ok=True)
    grid = ring_analysis.case_geometry(case)
    dx = grid['dx'] / 1000
    z = grid['zh'] / 1000
    radius = MOON_RADIUS / 1000
    eye_height = 0.0016
    eye_x, eye_y = 120.0, 136.0
    eye_col, eye_row = int(eye_x/dx), int(eye_y/dx)
    sun_elevation = float(np.rad2deg(np.arcsin(snapshot['coszen'][eye_row*64+eye_col])))
    sun_el = np.radians(sun_elevation)
    sun_az = 270.
    azimuth, pitch, horizontal_fov = 135., 22., 84.
    az, tilt = np.radians([azimuth, pitch])
    height, width = 376, 536
    focal = width / 2 / np.tan(np.radians(horizontal_fov/2))
    pixels_y, pixels_x = np.mgrid[:height, :width]
    cx = (pixels_x+.5-width/2)/focal
    cy = (height/2-pixels_y-.5)/focal
    direction_norm = np.sqrt(1+cx**2+cy**2)
    east = ((np.cos(tilt)-cy*np.sin(tilt))*np.sin(az) + cx*np.cos(az))/direction_norm
    north = ((np.cos(tilt)-cy*np.sin(tilt))*np.cos(az) - cx*np.sin(az))/direction_norm
    up = (np.sin(tilt)+cy*np.cos(tilt))/direction_norm
    horizontal = np.hypot(east,north)
    azrel = np.abs((np.rad2deg(np.arctan2(east,north))-sun_az+180)%360-180)
    el = np.degrees(np.arcsin(up))

    def cube(s):
        return snapshot[s].reshape(len(z),64,64).astype('f8')

    thermo = elec_analysis.snapshot_charge(case,number,dx*1000,dx*1000,grid['zw'],snapshot)
    rho = thermo['rho'].reshape(len(z),64,64)
    qtot = np.zeros_like(rho)
    ext = np.zeros_like(rho)
    for name, number, material in [('qc','ccw',1000.),('qr','crw',1000.),
                                   ('qi','cci',917.),('qs','csw',100.),
                                   ('qg','chw',400.),('qhl','chl',900.)]:
        q = np.maximum(cube(name),0)
        n = np.maximum(cube(number),0)
        qtot += q
        # An area proxy based on mass and particle number; no brightness claim.
        particle_volume = q/material
        if name == 'qg' or name == 'qhl':
            volume_field = cube('vhw' if name=='qg' else 'vhl')
            particle_volume = np.where(volume_field>0,volume_field,particle_volume)
        cross_section = 2*np.pi*np.cbrt(3*particle_volume/(4*np.pi))**2*np.cbrt(n)
        ext += 1000*rho*cross_section
    zreg = np.arange(0.,152.,1.5)
    def regular_z(c):
        k = np.interp(zreg,z,np.arange(len(z)))
        j = k.astype(int)
        f = (k-j)[:,None,None]
        return np.ascontiguousarray(c[j]*(1-f)+c[np.minimum(j+1,len(z)-1)]*f,dtype=np.float32)
    ext = regular_z(ext)
    display_mass = regular_z(qtot)
    rain_mass = regular_z(cube('qr'))
    # Shadowed, ambient and forward-lit faces serve only as a guide to the artist.
    xstep = dx/np.cos(sun_el)
    kshift = dx*np.tan(sun_el)/(zreg[1]-zreg[0])
    klook = np.arange(len(zreg))+kshift
    kl = np.minimum(klook.astype(int),len(zreg)-1)
    kh = np.minimum(kl+1,len(zreg)-1)
    w = (klook-np.floor(klook))[:,None]
    sun_depth = np.zeros_like(ext)
    above = np.zeros_like(ext)
    for i in range(1,64):
        parent = sun_depth[:,:,i-1] + .5*xstep*ext[:,:,i-1]
        sun_depth[:,:,i] = (1-w)*parent[kl]+w*parent[kh]+.5*xstep*ext[:,:,i]
    above[:] = np.cumsum(ext[::-1],axis=0)[::-1]*(zreg[1]-zreg[0])
    lit = 0.12 + 0.32*np.exp(-0.02*np.minimum(above,350)) + 0.55*np.exp(-0.15*np.minimum(sun_depth,300))
    lit = gaussian_filter(lit,(.4,.25,.25))

    folder = root / 'research/runs/optical_comfort/spherical'
    with np.load(folder/'moon_1.2atm_atlas.npz') as atlas:
        interp = RegularGridInterpolator((atlas['suns'],np.sin(np.radians(atlas['elevations'])),atlas['azimuths']),atlas['xyz'])
        sky_xyz = interp((np.full_like(up,sun_elevation),np.clip(up,0,1),azrel))
        beam = np.array([np.interp(sun_elevation,atlas['suns'],atlas['direct_normal_xyz'][:,k]) for k in range(3)])
    sky_rgb = np.maximum(sky_xyz@M_XYZ_RGB.T,1e-5)
    sun_colour = np.maximum(beam@M_XYZ_RGB.T,0)
    sun_colour /= sun_colour.max()
    with np.load(folder/'moon_1.2atm_production_optics.npz') as optics:
        atm_height = optics['height']/1000
        bands = np.abs(optics['wavelength'][:,None]-np.array([630,550,460])).argmin(axis=0)
        atm_ext = (optics['scattering']+optics['absorption'])[:,bands] / np.diff(atm_height)[:,None]
    shade_colour = np.array([.81,.89,1.])
    light_colour = sun_colour**.65
    foreground = np.zeros((*up.shape,3),dtype='float32')
    through = np.ones_like(foreground)
    shape_light = np.zeros_like(foreground)
    shape_through = np.ones_like(up)
    step = 1.6
    for t in np.arange(step/2,225,step):
        rayz = np.hypot(radius+eye_height+up*t,horizontal*t)-radius
        arc = radius*np.arctan2(horizontal*t,radius+eye_height+up*t)
        km_e = eye_x + arc*east/horizontal
        km_n = eye_y + arc*north/horizontal
        coords = np.stack((rayz/1.5, km_n/dx-.5, km_e/dx-.5))
        depth = map_coordinates(ext,coords,order=1,mode='constant',prefilter=False)*step
        light = map_coordinates(lit,coords,order=1,mode='nearest',prefilter=False)
        q = map_coordinates(display_mass,coords,order=1,mode='constant',prefilter=False)
        qr = map_coordinates(rain_mass,coords,order=1,mode='constant',prefilter=False)
        rain_share = np.clip(qr/np.maximum(q,1e-10),0,1)
        mass_weight = np.clip((q-0.45e-5)/4e-5,0,4)**.6
        shape_opacity = -np.expm1(-step*mass_weight*(.38-.35*rain_share))
        high = np.clip(rayz/80,0,1)
        shape_colour = (np.array([.60,.61,.63])[None,None,:]+(.34*high+.13*(light-.45))[:,:,None])
        shape_colour += (1-high)[:,:,None]*np.array([.06,.035,0])
        shape_colour = np.where(rain_share[:,:,None]>.7, np.array([.57,.60,.62]),shape_colour)
        shape_light += (shape_through*shape_opacity)[:,:,None]*shape_colour
        shape_through *= 1-shape_opacity
        layer = np.clip(np.searchsorted(atm_height,rayz)-1,0,len(atm_ext)-1)
        haze_d = atm_ext[layer]*step
        total = depth[:,:,None]+haze_d
        remove = -np.expm1(-total)
        local_cloud = 17000*light[:,:,None]*(shade_colour+(light_colour-shade_colour)*light[:,:,None])
        source = (depth[:,:,None]*local_cloud + haze_d*sky_rgb)/np.maximum(total,1e-8)
        foreground += through*remove*source
        through *= np.exp(-total)
    rgb = np.maximum(foreground+through*sky_rgb,0)
    # Flat, all-land model. Only tonal cues for low groundcover are illustrated.
    ground = (up < -np.sqrt(2*eye_height/radius))
    rng = np.random.default_rng(421)
    texture = gaussian_filter(rng.normal(size=up.shape),(.48,1.4))
    ground_level = np.clip((-el)/12,0,1)
    plain = (np.array([1120,1450,840])[None,None,:]*(1+.30*texture[:,:,None])
             + (1-ground_level[:,:,None])**4*np.array([650,800,890])[None,None,:])
    rgb = np.where(ground[:,:,None],plain,rgb)
    # A single exposure for the frame, with a smooth photographic shoulder.
    maximum = np.max(rgb,axis=2,keepdims=True)
    linear = (1-np.exp(-maximum/7500))*rgb/np.maximum(maximum,1e-8)
    srgb = np.where(linear<0.0031308,12.92*linear,1.055*linear**(1/2.4)-.055)
    im = Image.fromarray(np.uint8(255*np.clip(srgb,0,1)))
    im.resize((1072,752),Image.Resampling.LANCZOS).save(output / 'equatorial-storm-lighting.png')
    # A separate structural projection makes the small upper cap legible even when
    # the daylight display approximation has gentle edge contrast.
    skyhigh = np.clip((el/52),0,1)[:,:,None]
    shape_back = np.array([.92,.89,.78])[None,None,:]*(1-skyhigh) + skyhigh*np.array([.49,.65,.76])[None,None,:]
    geom_rgb = shape_light+shape_through[:,:,None]*shape_back
    geom_rgb = np.where(ground[:,:,None],srgb,geom_rgb)
    geom = Image.fromarray((255*np.clip(geom_rgb,0,1)).astype('uint8'))
    geom.resize((1072,752),Image.Resampling.LANCZOS).save(output / record['composition']['guide'])

    def angle_and_range(x,y,h):
        arc = np.hypot(x-eye_x,y-eye_y)
        d = np.arctan2((radius+h)*np.cos(arc/radius)-radius-eye_height,(radius+h)*np.sin(arc/radius))
        return [round(float(arc),2),round(float(np.degrees(d)),2)]

    for label,field in [('all',qtot),('cloud only',cube('qc')+cube('qi')),('snow',cube('qs'))]:
        k = np.where(field>=1e-5)[0].max()
        j,i = np.where(field[k]>=1e-5)
        print(label,round(float(z[k]),3),[(int(a),int(b),angle_and_range((b+.5)*dx,(a+.5)*dx,z[k])) for a,b in zip(j,i)])
    print('rain at eye',float(snapshot['prate'][eye_row*64+eye_col])*3600, 'solar elevation',sun_elevation)
    print(f'Wrote storm guides to {output}')


if __name__ == '__main__':
    main()
