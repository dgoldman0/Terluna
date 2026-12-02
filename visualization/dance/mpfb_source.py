"""A MakeHuman character as the dancer's source (character trial, 2 December 2026).

Runs in Blender 4.2 or newer with the MPFB extension (MakeHuman's plug-in for Blender) and its asset packs installed:

    blender -b --python mpfb_source.py -- --out SOURCE.blend [--skin NAME] [--brows NAME] [--lashes NAME]
                                          [--macro key=value ...]

It makes the figure from MakeHuman's shape sliders, gives it MPFB's standard rig and weights, a skin, eyes, brows,
lashes, teeth and a tongue, bakes the shape into the mesh and saves it. `build_mpfb.py` then turns that file into the
rigged dancer in the renderer's own Blender, which reads the newer file. Nothing here is posed or scaled: the builder
fits the figure to body.json.

MakeHuman's sliders run from 0 to 1. `gender` 0 is a woman; `age` 0.5 is 25 years; `muscle`, `weight` and `proportions`
0.5 are average; `race` is MakeHuman's name for three face and body blends whose shares sum to one. The defaults are a
dancer's build with the three blends in equal shares.
"""
import argparse
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector

from bl_ext.blender_org.mpfb.services.assetservice import AssetService
from bl_ext.blender_org.mpfb.services.humanservice import HumanService
from bl_ext.blender_org.mpfb.services.targetservice import TargetService

MACRO = dict(gender=0.0, age=0.5, muscle=0.62, weight=0.40, proportions=0.62, height=0.5, cupsize=0.42, firmness=0.62,
             asian=0.34, caucasian=0.33, african=0.33)


# A soft dance hand: degrees of bend at each finger's knuckle, middle and end joints (index to little finger), and the
# degrees each finger's base turns in the palm's plane toward the middle finger; the thumb turns in toward the palm.
HAND = {2: (14.0, 16.0, 8.0, 4.0), 3: (20.0, 18.0, 8.0, 0.0), 4: (17.0, 18.0, 8.0, 3.0), 5: (12.0, 16.0, 8.0, 7.0)}
THUMB_IN = 14.0


def pose_hands(body, rig):
    """Bend the fingers with MakeHuman's own finger bones and weights, bake that into the mesh and the rig's rest."""
    bpy.context.view_layer.update()
    Mw = rig.matrix_world
    Mb = body.matrix_world
    co = np.array([tuple(Mb @ v.co) for v in body.data.vertices])
    gi = body.vertex_groups['fingernails'].index
    nails = co[[v.index for v in body.data.vertices if any(g.group == gi and g.weight > 0.5 for g in v.groups)]]
    bpy.context.view_layer.objects.active = rig
    bpy.ops.object.mode_set(mode='POSE')
    pb = rig.pose.bones
    unit = lambda v: v / np.linalg.norm(v)
    head = lambda n: np.array(Mw @ pb[n].head)
    tail = lambda n: np.array(Mw @ pb[n].tail)

    def turn(name, axis, deg):
        p = pb[name]
        pivot = Vector(head(name).tolist())
        rot = Matrix.Translation(pivot) @ Matrix.Rotation(math.radians(deg), 4, Vector(axis.tolist())) @ Matrix.Translation(-pivot)
        p.matrix = Mw.inverted() @ rot @ Mw @ p.matrix
        bpy.context.view_layer.update()

    for s in ('L', 'R'):
        a, b = head(f'finger3-3.{s}'), tail(f'finger3-3.{s}')
        near = nails[np.linalg.norm(nails - b, axis=1) < 0.025]
        dorsal = near.mean(0) - 0.5 * (a + b)                 # the nail lies on the back of the finger
        dorsal -= (dorsal @ unit(b - a)) * unit(b - a)
        volar = -unit(dorsal)
        mid = unit(tail(f'finger3-1.{s}') - head(f'finger3-1.{s}'))
        for i, (knuckle, middle, end, together) in HAND.items():
            n1 = f'finger{i}-1.{s}'
            d = unit(tail(n1) - head(n1))
            if together:
                turn(n1, volar * np.sign(np.cross(volar, d) @ mid), together)
            for j, deg in ((1, knuckle), (2, middle), (3, end)):
                n = f'finger{i}-{j}.{s}'
                d = unit(tail(n) - head(n))
                turn(n, unit(np.cross(d, volar)), deg)
        # the thumb: turned about the index finger's line so that its tip comes in under the palm's edge
        axis = unit(head(f'finger2-1.{s}') - head(f'wrist.{s}'))
        target = head(f'finger2-1.{s}') + 0.02 * volar
        before = np.linalg.norm(tail(f'finger1-3.{s}') - target)
        turn(f'finger1-1.{s}', axis, THUMB_IN)
        if np.linalg.norm(tail(f'finger1-3.{s}') - target) > before:
            turn(f'finger1-1.{s}', axis, -2 * THUMB_IN)
    bpy.ops.object.mode_set(mode='OBJECT')
    bpy.context.view_layer.objects.active = body
    for o in bpy.data.objects:
        o.select_set(o is body)
    bpy.ops.object.modifier_apply(modifier=next(m.name for m in body.modifiers if m.type == 'ARMATURE'))
    bpy.context.view_layer.objects.active = rig
    bpy.ops.object.mode_set(mode='POSE')
    bpy.ops.pose.armature_apply(selected=False)
    bpy.ops.object.mode_set(mode='OBJECT')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--skin', default='callharvey3d_midtoned_female')
    ap.add_argument('--brows', default='mindfront_eyebrows_03')
    ap.add_argument('--lashes', default='mindfront_eyelashes_02')
    ap.add_argument('--macro', nargs='*', default=[])
    ap.add_argument('--open-hands', action='store_true', help="keep MakeHuman's open hand")
    ap.add_argument('--target', nargs='*', default=[], help='MakeHuman detail targets as path=weight')
    args = ap.parse_args(sys.argv[sys.argv.index('--') + 1:])
    macro = dict(MACRO)
    for kv in args.macro:
        k, v = kv.split('=')
        macro[k] = float(v)
    race = {k: macro.pop(k) for k in ('asian', 'caucasian', 'african')}
    macro['race'] = race
    bpy.ops.wm.read_factory_settings(use_empty=True)
    AssetService.update_all_asset_lists()
    body = HumanService.create_human(mask_helpers=True, detailed_helpers=True, extra_vertex_groups=True,
                                     feet_on_ground=True, scale=0.1, macro_detail_dict=macro)
    for kv in args.target:
        k, v = kv.split('=')
        TargetService.load_target(body, TargetService.target_full_path(k), weight=float(v), name=k)
    rig = HumanService.add_builtin_rig(body, 'default')

    def asset(sub, name, kind, mat='MAKESKIN'):
        hit = [p for p in AssetService.list_mhclo_assets(sub) if Path(p).stem == name]
        if not hit:
            raise SystemExit(f'no {sub} asset named {name}')
        return HumanService.add_mhclo_asset(str(hit[0]), body, asset_type=kind, subdiv_levels=1, material_type=mat)

    skin = [p for p in AssetService.list_mhmat_assets('skins') if Path(p).stem == args.skin]
    if not skin:
        raise SystemExit(f'no skin named {args.skin}')
    HumanService.set_character_skin(str(skin[0]), body, skin_type='ENHANCED_SSS')
    asset('eyes', 'high-poly', 'Eyes')            # textured: the procedural eye material does not survive the older Blender
    asset('eyebrows', args.brows, 'Eyebrows')
    asset('eyelashes', args.lashes, 'Eyelashes')
    asset('teeth', 'teeth_base', 'Teeth')
    asset('tongue', 'tongue01', 'Tongue')
    TargetService.bake_targets(body)
    if not args.open_hands:
        pose_hands(body, rig)
    body['mpfb_source'] = str(dict(macro=macro, skin=args.skin, brows=args.brows, lashes=args.lashes,
                                   targets=args.target))
    diffuse = [ln.split(None, 1)[1].strip() for ln in Path(skin[0]).read_text(errors='replace').splitlines()
               if ln.strip().startswith('diffuseTexture')]
    body['skin_image'] = str(Path(skin[0]).parent / diffuse[0]) if diffuse else ''
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.save_as_mainfile(filepath=str(args.out), compress=True)
    print('saved', args.out, 'shape keys left', bool(body.data.shape_keys))


if __name__ == '__main__':
    main()
