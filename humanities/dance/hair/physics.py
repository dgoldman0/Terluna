"""Hair as a material, and what gravity and air do to it: closed-form quantities for the Moon beside Earth.

    python -m humanities.dance.hair.physics            # prints the table in the README

A hair is a keratin fibre: a rod with bending stiffness EI and weight per length lambda g, moving in air. Three
quantities set how loose hair behaves, and each changes with gravity:

- the elasto-gravity length (EI / (lambda g))^(1/3): the length over which a fibre holds its own shape (its root
  direction, its curl) against its weight. Hair longer than a few of these lengths hangs; shorter stands.
- the settling speed in still air, of one hair and of a lock. One hair is a cylinder at a Reynolds number near one,
  where drag is large for its weight; a lock presents one face to the air and its hairs share that face's drag.
- the pressure of hair packed against hair, from van Wyk's law for a mass of crimped fibres,
  p = K E (phi^3 - phi0^3), with phi the share of the volume that is fibre.

Inputs (sources in sources.json): fibre diameter, density and Young's modulus from the cosmetic-science literature;
gravity and air density from the cloth solver's worlds; air viscosity at 300 K.
"""
from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass

from ..garment.cloth import EARTH, MOON, World

AIR_VISCOSITY = 1.85e-5        # Pa s at 300 K; it does not depend on pressure
BLUFF_CD = 1.2                 # drag coefficient of a lock's face (a strip or cylinder across the flow)


@dataclass(frozen=True)
class Fibre:
    """One hair. The modulus is the dry fibre's: tensile tests give 3.8 to 4 GPa, bending tests near 10 GPa; 6 GPa is
    taken between them, and the lengths below go with its cube root (4 to 10 GPa moves them by -13% to +19%)."""
    diameter: float = 80e-6        # m
    density: float = 1300.0        # kg/m^3
    modulus: float = 6.0e9         # Pa

    @property
    def area(self):
        return math.pi * self.diameter ** 2 / 4

    @property
    def linear_density(self):      # kg/m
        return self.density * self.area

    @property
    def bending_stiffness(self):   # N m^2
        return self.modulus * math.pi * self.diameter ** 4 / 64


HAIR = Fibre()


def elasto_gravity_length(world: World, fibre: Fibre = HAIR) -> float:
    return (fibre.bending_stiffness / (fibre.linear_density * world.gravity)) ** (1 / 3)


def cylinder_cd(re):
    """Drag coefficient of a cylinder across the flow, White's fit 1 + 10 Re^(-2/3); it is within a fifth of Lamb's
    low-Reynolds-number solution from Re 0.1 to 1 and of measurements up to 1e5."""
    return 1.0 + 10.0 / max(re, 1e-6) ** (2 / 3)


def hair_drag_coefficient(speed, world: World, fibre: Fibre = HAIR) -> float:
    """Force per length on one hair across the flow, divided by the speed (kg/(m s))."""
    re = world.air_density * speed * fibre.diameter / AIR_VISCOSITY
    return 0.5 * world.air_density * speed * fibre.diameter * cylinder_cd(re)


def shielding(coverage, re) -> float:
    """The share of its own drag a hair keeps inside a mass of hair. `coverage` is the hair's projected area per
    frontal area along the flow (how many hair widths the air meets on its way through). A thin veil (coverage far
    below 1) leaves each hair its own drag; a thick lock shares the drag of its face, 1/2 rho C v^2 per frontal area.
    The two limits are joined as resistances in series: the air must pass the fibres and be set moving."""
    return 1.0 / (1.0 + coverage * cylinder_cd(re) / BLUFF_CD)


def settling_speed(world: World, coverage=0.0, fibre: Fibre = HAIR) -> float:
    """Terminal speed of hair falling across its length in still air: one hair (coverage 0) or a lock."""
    weight = fibre.linear_density * world.gravity
    lo, hi = 1e-5, 50.0
    for _ in range(80):
        u = math.sqrt(lo * hi)
        re = world.air_density * u * fibre.diameter / AIR_VISCOSITY
        drag = hair_drag_coefficient(u, world, fibre) * u * shielding(coverage, re)
        lo, hi = (u, hi) if drag < weight else (lo, u)
    return u


def lock_coverage(n_hairs, width, fibre: Fibre = HAIR) -> float:
    """Coverage of a lock of n hairs seen across a face of the given width."""
    return n_hairs * fibre.diameter / width


@dataclass(frozen=True)
class Bulk:
    """A mass of hair as van Wyk's fibre assembly: pressure K E (phi^3 - phi0^3). K is 0.01 for wool's randomly
    lying crimped fibres; hair lying more nearly parallel resists less, so K falls with straightness. phi0 is the
    packing the hair takes with no load: about 0.03 for straight hair (100,000 hairs 0.4 m long fill some 5 litres
    hanging), less for hair whose curls hold it apart. The straight and wavy K and all three phi0 are estimates of
    that kind; the curly K is wool's. The law is stiff: a 3 cm layer's own weight (1 Pa on the Moon, 6 Pa on Earth)
    presses it less than 1% beyond phi0 in either world, so how full hair sits is set by the fibres holding their
    shape (the elasto-gravity length), and the law's part is to keep locks from passing through one another."""
    k: float
    phi0: float


BULK = {'straight': Bulk(0.0005, 0.030), 'wavy': Bulk(0.003, 0.020), 'curly': Bulk(0.01, 0.012)}


def table():
    out = {}
    for w in (MOON, EARTH):
        out[w.name] = dict(
            gravity=w.gravity, air_density=w.air_density,
            elasto_gravity_length_m=elasto_gravity_length(w),
            settling_speed_one_hair=settling_speed(w),
            settling_speed_lock_100=settling_speed(w, lock_coverage(100, 0.004)),
            settling_speed_lock_1000=settling_speed(w, lock_coverage(1000, 0.012)),
            settling_speed_sheet=settling_speed(w, lock_coverage(100000, 0.30)))
    return dict(fibre=dict(asdict(HAIR), linear_density=HAIR.linear_density, bending_stiffness=HAIR.bending_stiffness),
                worlds=out)


if __name__ == '__main__':
    print(json.dumps(table(), indent=1))
