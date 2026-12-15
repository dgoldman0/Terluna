# Can a sky reef drink without landing?

**The best candidate for a water visit is a low pass with many short, retractable intakes.** A reef already travelling above a freshwater sea could replace water as it uses it. In a trial with a smooth surface and a steady 3.5 m/s wind relative to the water, the gas cells stay 15 m clear of the surface while narrow tubes trail in the water for ten minutes each hour. A small vane at each tip keeps it submerged. The pressure available to balance the load is small enough that a change in gas temperature, a wave or a snag could end a drink early.

A reef descending from 10 km to drink would face a second problem. Over a 32-hour round trip through still air, it would lose more water than it can compensate for by adjusting its internal air pressure. Low-altitude feeding and a special descent from the high sky are different ecological possibilities.

## A drinking tube per module

The reference reef spans two kilometres. A hexagon containing a 60 m gas cell covers 3,118 m², giving about 1,008 cells over the disc before allowing for its irregular edge. This proposal gives each cell a tube. That is a much closer spacing than one intake per [steering group](preference.md). The group count describes the rim. Most of the area lies inside it.

At the [carbon break-even rate](circulation.md#what-the-model-assumes), the colony needs 140 g of water per square metre per Earth day, about 442 m³ daily. A tube with a 10 mm bore can deliver its share at **1.83 litres per minute for four hours in total**. The example pays out 22.5 m of tube through the air and allows a further 25 cm in the water. Each tube's 1 mm thick wall weighs 0.865 kg, or 0.87 tonnes over the colony. The pump, reel, tip, filter, attachments and their repair still need a mass allowance. The column of fresh water in the airborne part weighs another 1.76 kg per active tube.

Water lift over 15 m takes 24.3 kPa. Pipe and local losses add 8.8 kPa. A pump at the lower end needs about 5 W of input at an assumed 20% efficiency. Doubling the clearance to 30 m raises that to 10 W if the payout increases in proportion. At 60 m the total pressure difference is 131 kPa, above the earlier surface air pressure. A pressure source low on the line allows it to push water up. A suction pump high on the reef would have a height limit. The [pipe calculation](drinking.py) uses the [Darcy–Weisbach relation](https://nmwrri.nmsu.edu/footer_pages/nm-wrri-library-database-files/wrri-library-pdfs/wrrilibrary7/007529.pdf#page=17), 64 divided by Reynolds number below 2,300 and an assumed friction factor of 0.05 above it. The reference Reynolds number of 3,870 makes the loss sensitive to the transition and wall texture.

### Keeping the tip wet

When the wind blows faster than the water moves, a hanging probe swings back. The larger the immersed area, the more strongly the water pulls on the probe. A small foil could meet that pull by diving like a towed underwater kite. At the end of a drink it could feather, letting the tip rise for retrieval. This motion is a proposal. The calculation finds the downward force required and the foil area that could supply it in steady flow.

| Air speed relative to the water | Bare tube length that stays wet | Tension at the reef with the adjustable vane at first engagement | Lift left after towing at equilibrium, before storing water |
|---|---:|---:|---:|
| 1 m/s | 31 cm | 4.7 N | 14.4 g/m² |
| 3.5 m/s | 2.1 cm | 43 N | 10.7 g/m² |
| 7 m/s | 0.47 cm | 173 N | Deficit of 2.1 g/m² |

These are the lower body-drag trials with every intake active. The towing and contact calculations use the density of the South Pole–Aitken Sea. The fresh water comparison changes the treatment cost and retains the same towing allowance. At 1 m/s the weight of the tube already suffices. At 3.5 m/s even an extra 5 cm² of blunt tip area defeats the bare tube in this model. An adjustable vane of about **67 cm²** supplies 18.9 N of downward force in steady tow, including the effect of its own drag. The tube then sees 33 N at the top. Initially the reef may still travel at the air speed, which gives the higher tension in the table and calls for about 69 cm² of working area. A fixed sinker with density 2,000 kg/m³ would need at least 17 kg per tip before allowing for its own drag, over twenty times the wall mass.

The model balances horizontal air resistance against water drag and the momentum of collected water. It uses the [two earlier body drag areas](results/fin_motion.json), the projected immersed length broadside to the flow, a tube drag coefficient of 1.2 and trial vane coefficients of 0.6 downward and 0.2 along the flow. The steady drift speed is 3.04–3.33 m/s relative to the water at the middle wind. The intakes therefore travel 44–48 km through water in four active hours. An hourly feeding schedule also requires access to suitable water **between** drinks as the reef drifts. A small lake may offer only a single opportunity.

For a tube of airborne length L, weight per metre w and horizontal pull H at the tip, a downward tip force V gives a vertical reach of [√(H² + (V + wL)²) − √(H² + V²)] / w. This follows by integrating the vertical component of the unit tangent along the taut line. The calculation places the small estimated air drag on the tube at its end. It leaves out a distributed wake, wet tube buoyancy over the last 25 cm, active shape changes, the added drag of a working filter, and sudden loads. The bare trial solves for how much length can stay in the water, which can exceed the nominal 25 cm when the pull is weak.

### How much to collect at once

The trial gives the reef a lift reserve equivalent to 15 g/m² before it admits air for balance. At the reference intake rate one uninterrupted four-hour drink adds 117 g/m² after contemporaneous water use. Storing that much would bring the reef down. With ten minutes every hour the gain peaks at 4.87 g/m² and the next fifty minutes consume it. The water column and downward pull add another 4.29 g/m² in steady tow. Applying the higher entry load throughout leaves **4.45 g/m²**. Twenty minutes every two hours exceeds the same allowance by 0.42 g/m².

Over open water the reef could also trail every tube continuously at one sixth of the rate. At 0.305 L/min per tube, collection just keeps pace with use, so there is no peak gain to carry. The lower drag case retains 10.7 g/m² of lift in steady tow and 9.35 g/m² on entry. Each pump draws only 0.63 W. The price is exposure to waves, weeds and debris along 263 km of water per Earth day.

These are mass balances with prompt adjustment of air pressure. At the end of the ten-minute steady drink, a cooling of just 0.066 K relative to surrounding air would consume the remaining pressure margin in the low-drag case. Air exchange, water release, heating and intake withdrawal could restore lift. Whether the organism can do so quickly enough to hold clearance is open.

### What a day of drinking costs

The [main circulation conduits](perfusion.md) already take 0.131% of the earlier 3.52 MW carbon-equivalent surplus at full loading. The following estimates include those conduits, a repeated allowance for rebalancing air, lifting the water and filling the tube anew at each dip. Returning a column to the source at every retrieval raises daily throughput by 9.8%, requiring about 2.01 L/min per tube during the ten minutes. The tension calculation uses the net delivery rate. The table uses ten minutes per hour for a reef already low over the water. It excludes travel, rowing, tissue upkeep beyond the earlier budget and the work of deploying the tubes.

| Source and assumed treatment | Fraction of daily energy surplus used |
|---|---:|
| Fresh water, no treatment charge | 0.21% |
| Salt sea with a reversible separation comparison | 0.82% |
| Salt sea at an assumed 4 kWh/m³ of product water | 2.51% |

The [South Pole–Aitken Sea](../south_sea_ocean/README.md) has 35.165 g of salt per kilogram. The calculation leaves brine at the intake and pumps only fresh water up the tube. At 50% recovery the intake processes twice the product volume. [Elimelech and Phillip](https://doi.org/10.1126/science.1200488) give 1.06 kWh/m³ as a reversible benchmark for 35 g/L seawater at that recovery. A living separator at the tip would need membrane area, energy delivery, salt handling and fouling control. No such organ is established. The energy comparison grants equivalent access to the surplus for each form of work.

At the higher original fixation rate, transpiration would require about 793 m³ per day. The [results](results/visit.json) give continuous pumping requirements for that alternative. The ten-minute schedule above only covers break-even water demand.

Phosphorus presents a separate constraint. Even at 10 mg/m³, the approximate ceiling on the initial fill in the 22 November 2026 sea nutrient decision in `research/decisions.md` at revision `0800daaf` on `main`, a reef replacing 0.380 mg/m² per day must encounter about 119,400 m³ daily at perfect capture. At half capture each module must filter 2.74 L/s continuously. At 1 mg/m³ it needs ten times as much. The initial fill gives no assurance of present surface abundance. The water intake alone cannot meet that demand at either concentration. A separate feeding surface, recycling or a richer source would be needed.

## If the reef touches down

A sphere whose gas supports nearly all its mass may still submerge surprisingly far on arrival. Give the reef a downward imbalance of 10 g/m². With vertical drag coefficient one it reaches the surface at 0.152 m/s in still air. In the salt sea its static spherical draft is only 18 mm. Its inertia carries it much deeper on first contact.

| Local upward water speed at contact | Rigid sphere immersion required to arrest entry | Immersion required with four 1 m radius pads |
|---|---:|---:|
| 0 | 0.33 m | 0.42 m |
| 0.15 m/s | 0.52 m | 0.84 m |
| 0.35 m/s | 0.73 m | 1.39 m, beyond the proposed stroke |

The trial bottom pressure during descent is 79 Pa above ambient. Only 48 mm of immersion would match it. The first spherical entry in calm water would require the skin to resist about 546 Pa of external head. The skin could flatten, crease or displace gas well before that depth. A rigid sphere with the same set pressure and downward imbalance would have to arrive at about 6 mm/s or slower to remain within the pressure allowance. Braking and the last few centimetres of relative motion matter more than the static draft.

The pad variant keeps the belly 2 m above the feet and gives the pads 1 m of immersion. Each pad carries about 2.2 kN at the first calm plunge. A skin allowance of 1 kg/m² of pad surface adds 16.1 g/m² of reef area before the supports and stiffening needed to transmit these loads. The rowing fins would need to fold clear. The calculation assumes level simultaneous contact. It treats the water as moving at a constant local vertical speed during the first plunge and integrates the hydrostatic restoring force against the kinetic energy of the whole module, including its internal air. It leaves out roll, slamming, added water inertia, damping, elastic response and loads from neighbouring cells. Strong damping could reduce immersion. A larger impact load could still damage the organ.

For context, the earlier [wave runs](../../../climate/waves/README.md) found mean significant wave heights of 1.39 m on the Nearside Sea and 0.88 m on Smythii–Marginis. Those are different seas from the salt sea. Neither an average wave height nor these selected water velocities give a probability of successful contact. The visit trials do not depend on a new climate estimate.

### Can it leave?

For the pads in calm water, a 1 mm film on the wetted surface with freely vented faces takes about 7.6 g/m² of lift after the reef has reached neutral buoyancy. It can rise with the example pressure reserve. A trapped pressure difference of just 10 Pa across the pad faces raises the requirement to 28.7 g/m². The reef must shed a further 13.4 g/m² or break the seal. Vents and a peeling edge are therefore worth testing.

The [contact model](contact.py) compares the loads before and after detachment so the fluid beneath a sealed face is counted only once. For a smooth, round, open underside it uses a separate planar [capillary balance](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=861608) near the contact line. With surface tension γ, density contrast Δρ and gravity g the limiting rise in this trial is 2√(γ/(Δρg)). Integrating the pressure deficit over the spherical cap and adding line tension gives about 5.6 g/m² before retained film. The assumed surface tension is the earlier fresh-water value. Deformation, adhesion to living surfaces and waves can change this estimate.

With 5 kg/m² of free water aboard, the trial protects a 1 kg/m² floor and 0.0207 kg/m² for circulation. Draining the rest could offset roughly 16% loss of the lifting gas even with the example wet pad seal, at the same temperature as the air. That is an emergency mass limit. It requires sound structure and leaves very little water. Replacing 10% of the lifting gas at the earlier nominal hydrogen output takes about 127 Earth days even before continuing losses.

## Getting down and back

The [flight calculation](visit.py) carries both sets of trial equipment so the same colony can be compared in each mode. It includes the blade and motor estimate with additional air inertia, the rim tubes, intake walls and pad shells. The added equipment brings the reference gas fill to 61.7% at 10 km after allowing for pressure and positive lift. The calculation assumes that gas is already present and preserves it during the visit.

A fixed shell contains flexible lifting cells surrounded by adjustable air. The reef admits air to descend and releases air to rise. At constant temperature the added air mass per unit projected area from a small pressure increment Δp is ρ V Δp / p, with V the hull volume per area. Gas compression during descent changes the space taken by the lifting mixture. With equal gas and air temperatures its buoyancy per unit gas mass stays approximately constant. The calculation uses a single pressure for inventory and checks the full vertical gas head plus the original 125 Pa gust allowance separately against the 351 Pa shell design. At the sea the descent setting leaves only about 22 Pa on this check. A designed altitude controller would need a spatial pressure calculation and a heat balance.

Using logarithmic interpolation of the earlier surface and 10 km densities and pressures, terminal speed at each height, a 10 Pa inlet loss and 20% pump efficiency, descent takes 17.6 h and ascent 14.4 h. Air admission costs about 7.75 GJ over the colony, equivalent to 37 minutes of its reference surplus. Every 1 m/s of mean horizontal drift carries it about 115 km during the two legs. The rate of water use over the trip implies 187 g/m², more than four times the earlier 44 g/m² pressure-trim allowance. The flight calculation therefore requires matched intake or another way to maintain mass. The gas and pressure assumptions alone do not establish a repeatable route.

The [scenario record](visit_scenarios.json) identifies the historical products and assumptions. Run `python3 -m research.studies.sky_reef_fins.visit` from the repository root. The independent output goes to `research/runs/sky_reef_fins/visit.json`. The [contact checks](test_contact.py) integrate the restoring force and cap pressure independently. The [visit checks](test_visit.py) cover hydraulic work, tension, drag, the vane, pressure, water inventory, priming and refinement of the vertical integration. They establish numerical consistency. The next comparison of survival should distinguish continuous low travel, a special descent and ordinary water collection in the air. It needs time-resolved winds, thermal response, working clearance and the cost of failed approaches.
