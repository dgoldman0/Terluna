# Does a northern lake keep the advantage of starting with ice?

16 December 2026 · [Original test](README.md) · [Paired run launcher](continue_pair.sh)

The comparison starts just before coupled year 20. Both cases start with the same shore snow and liquid water. One retains the original lake ice and its snow (`natural`). The other exposes the underlying water once (`snow`). No further cover is imposed. Full light through the shield, the cloud treatment based on ascent, all other model settings and the timing of the light stay fixed. The name of each case describes the initial treatment. Both can freeze and thaw thereafter.

At the end of that first year the basin means differed by 1.032 m. There are three possible reasons the difference could narrow. The old ice may melt, new ice may accumulate on the originally open lake, or both may happen at once. The year-end thickness difference, the amount of ice in each lake through the year and the surface heat exchanges distinguish these outcomes. A regional average can obscure a few persistent cells.

## Stages

1. Continue each of the two year-20 states for three years. Compare thickness changes, cells retaining ice, surface cooling, regional air, heat from the water, heat lost to the atmosphere and radiation at the top of the atmosphere.
2. If the difference persists or its direction is unclear, follow the pair in blocks through at most twenty additional years from year 20. Review at the end of each block. End the persistence test early if both cases repeatedly lose their year-round cover and the gap has dwindled to the scale of thin seasonal ice. Also check for convergence through ice growth. Use both annual means and endpoints, since a single warm spell may open water temporarily.
3. A sustained separation between cases after the second stage would justify following them towards coupled year 100. The separate test for a settled climate uses twenty-year temperature and net-radiation trends and total and deep ocean heat uptake. Year number alone cannot decide that question.

For a reproducible stopping check, require two consecutive years in which the two runs have the same cells retaining ice at every sample, and differences in both annual mean and year-end basin thickness below 0.10 m in absolute value. This is a practical comparison scale, near the 0.13 m peak mean thickness of the first year's open start. It does not establish that every cell has the same history or that either climate has settled. Examine the individual cells even when this check passes.

The original two-case continuation on GEEKOM took about 4.5 minutes per pair of model years. The budget at roughly 4.5–6 minutes per pair is 14–18 minutes through year 23, 1½–2 hours through year 40 or 6–8 hours through year 100, all counted from year 20. These are elapsed compute estimates before waits for other jobs.

A difference in net radiation over this area can coexist with a decrease in ice. The lake also exchanges heat with water below the ice and with the atmosphere. The direct heat budget of the ice can separate the two boundaries. A change in the regional atmospheric energy balance alone cannot measure horizontal heat transport. A single pair of weather histories also cannot establish two stable climates, or establish survival after a further 2–3 °C of global warming.
