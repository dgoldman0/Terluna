"""Read the archived warm-climate water column summaries. Preserve the old depth weights."""
from collections import defaultdict
import json
from pathlib import Path

from .extract import HERE, checked, digest, read

ROOT = HERE.parents[2]
LAKES = HERE.parent/'lake_methane/results/lake_methane.json'
WATER_SIG = '585fbca47a0d1807915fca9f8c6494e537a2587cf9db17ff41b61fac892d9585'
SOUTH = ('ingenii', 'schrodinger', 'drygalski')
BANDS = ('0-15', '15-30', '30-45')


def summaries(doc):
    """Validate the two parent indices and every temperature summary used below."""
    inputs, means = {}, {}

    def load(index, names):
        path = ROOT/index['index']
        cases = read(checked(path, index['index_sha256']))['cases']
        inputs[index['index']] = index['index_sha256']
        for name in names:
            row = cases[name]
            file = path.parent/'cases'/row['summary']
            data = read(checked(file, row['summary_sha256']))
            inputs[str(file.relative_to(ROOT))] = row['summary_sha256']
            means[name] = data['bottom_t_c']['mean']

    load(doc['kinds'], [lake_key(r, b) for r, rows in doc['kinds']['ladder'].items()
                        for b in rows['oligotrophic']])
    load(doc['seas'], [f'{basin}_typical{tag}' for basin in doc['seas']['totals']['basins']
                       for tag in ('', '_pan3m', '_pan10m')])
    return inputs, means


def lake_key(rung, band):
    family = 'giant' if int(rung) >= 1000 else 'ladder'
    return f'{family}_{rung}m_{band}_oligotrophic'


def partition(doc, means, state='oligotrophic', lane='earth'):
    """Recover each depth's contribution. Normalize rounded parts to the published flux."""
    water = doc['seas']['totals']
    ladder = doc['kinds']['ladder']
    parts = defaultdict(list)

    def shelf(rung, band):
        table = ladder[rung][state]
        if band not in table:
            band = BANDS[0]
        return (table[band]['lanes'][lane]['emitted'], lake_key(rung, band))

    for rung, sizes in doc['kinds']['rungs'].items():
        # The lake census reassigns the two middle depths according to ventilation.
        census = doc['kinds']['moon_tg_yr'][state]
        area = {'100': census['within_km2'], '352': census['beyond_km2']}.get(rung, sizes['area_km2'])
        for share, band in zip(sizes['band_shares'], BANDS, strict=True):
            rate, key = shelf(rung, band)
            parts['lake'].append([int(rung), means[key], area*share*rate*16.04e-6])

    # In the original sea aggregation some columns stand for other fresh basins too.
    for name, region in water['basins'].items():
        row = region['traits'][state][lane]
        area = water['area_km2']*region['stands_for']
        own = doc['seas']['columns'][name+'_typical']['stands_for']['own_km2']
        salt_share = min(1., own/area) if name in SOUTH else 0.
        for label, fraction in region['parts'].items():
            if label.isdigit():
                rate, key = shelf(label, region['band'])
                depth = int(label)
            else:
                depth = {'pan3': 3, 'pan10': 10, 'deep': -1}[label]
                key = name+'_typical'+('' if depth < 0 else f'_{label}m')
                rate = row[label+'_mol_m2_yr']
            for zone, share in [('fresh', 1-salt_share), ('saline', salt_share)]:
                if share:
                    parts[zone].append([depth, means[key], area*share*fraction*rate*16.04e-6])

    ratios = {}
    for label, groups, total in [
            ('lake', ['lake'], doc['kinds']['moon_tg_yr'][state]['tg_yr'][lane]),
            ('sea', ['fresh', 'saline'], doc['air']['seas_tg_yr'][state][lane])]:
        pieces = [item for group in groups for item in parts[group]]
        ratio = total/sum(p[2] for p in pieces)
        if abs(ratio-1) > .002:
            raise ValueError(f'Check depth weights for {state} {lane} {label}: {ratio}')
        ratios[label] = ratio
        for item in pieces:
            item[2] *= ratio
    return dict(rows=dict(parts), normalization=ratios)


def build():
    doc = read(checked(LAKES, WATER_SIG))
    inputs, means = summaries(doc)
    return dict(schema='terluna.research.warm-bed/1', producer=digest(Path(__file__)),
                methane=WATER_SIG, external=inputs, bed_C=means,
                evidence='Mean bottom water temperature from the earlier 301 K water model.',
                reading_rule='Degrees Celsius. Use only to compare against the matching source class.')


if __name__ == '__main__':
    result = build()
    data = read(LAKES)
    for args in [('oligotrophic', 'earth'), ('oligotrophic', 'share/high'), ('mesotrophic', 'earth')]:
        trial = partition(data, result['bed_C'], *args)
        print(args, trial['normalization'], {k: sum(x[2] for x in v) for k, v in trial['rows'].items()})
    (HERE/'warm_beds.json').write_text(json.dumps(result, indent=2)+'\n')
