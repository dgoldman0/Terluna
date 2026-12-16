"""Track carbon needed to maintain a specified CO2 pressure, with a stock check each step."""
from math import exp
from research.studies.carbon_return import run as carbon
from .balance import DESIGN, REPORT, old


def mt(moles):
    return old.gt(moles)*1.e3


class Inventory:
    """Apply the previous carbon engine unchanged. Adjust all CO2-dependent terms once."""

    def __init__(self, model, start, scale=1.):
        x = model.x
        self.model = model
        c = model.case
        fixed = x['fixed']
        st,p = carbon.configure(x['data'],fixed['parameters'],x['rows'][0],fixed['cases'][0]['sediment'],food=c.food)
        self.st,self.p = st,p
        self.g = st['ground'][p['crust_case']]
        self.weather = st['weathering_eq_yr']
        self.rock = self.g['rock_mol_yr'][:]
        # At a fixed CO2, the held solver's development fraction refers to the new
        # mature mass. Multiplying the old capacity and development-dependent rates
        # by the production ratio gives the same values as the free solver at this CO2.
        for group in p['classes'].values():
            for key in ('plants_mol','soils_mol'):
                group[key] *= model.prod
        p['sky']['stock_mol'] *= model.prod
        p['peat_mol_yr'] *= model.prod
        st['sea_burial_mol_yr'] *= model.prod
        for span in self.g['spans']:
            span['land_mol_c_yr'] *= model.prod
        st['held_co2_mol'] = st['air_mol']*c.co2*1.e-6
        st['pco2_atm'] = st['dry_pa']*c.co2*1.e-6/old.ATM_PA
        t = model.temp(*start)
        self.update(t,model.rates(t)[4])
        s = self.s = carbon.mature(st,p,scale)
        moles = start[0]*st['air_mol']*1.e-6
        s['cum']['import'] += moles-s['air_ch4']
        s['air_ch4'] = moles
        if c.recovery:
            p['dredged_mol_yr'] = old.parameters(x['data'],st,'central')['dredged_mol_yr']
        self.initial = s['cum']['import']
        self.oxygen = old.oxygen(s,st)['all_share']
        self.stocks = dict(air_CO2=mt(s['air_co2']), air_CH4=mt(s['air_ch4']),
                           total=mt(old.carbon_total(s)), elapsed_yr=s['t'])
        self.series = {}
        self.totals = {}
        self.budget = 0.
        self.min_rate = float('inf')
        self.residual = max(map(abs,old.checks_of(s,st).values()))
        self.mismatch = 0.

    def update(self, temp, buried):
        c = self.model.case
        # Same response as the carbon study at a constant production rate.
        factor = exp(old.DESSERT_B*temp)*old.plant_weathering(c.co2)
        self.st['weathering_eq_yr'] = self.weather*factor
        self.g['rock_mol_yr'] = [r*factor for r in self.rock]
        self.p['lake_burial_mol_yr'] = buried*1.e12/old.M_C

    def step(self, dt, temp, source, k, buried, methane, year):
        self.update(temp,buried)
        s,st,p = self.s,self.st,self.p
        # Use the prescribed combined mature flux only once. This slot bypasses
        # a second multiplication by the development of the vegetation.
        p.update(wild_ch4_mol_yr=0., people_ch4_mol_yr=source*1.e12/old.M_CH4,
                 soil_ch4_per_yr=k/st['tg_ch4_per_ppm'])
        f = old.step(s,st,p,dt,held=True,managed=self.model.case.recovery)
        self.mismatch = max(self.mismatch,abs(methane-s['air_ch4']*1.e6/st['air_mol']))
        self.residual = max(self.residual,*map(abs,old.checks_of(s,st).values()))
        rate = mt(f['import'])/dt
        self.min_rate = min(self.min_rate,rate)
        terms = carbon.ledger(f,dt)
        self.budget = max(self.budget,abs(sum(terms.values())-rate))
        for key,value in terms.items():
            self.totals[key] = self.totals.get(key,0.)+value*dt
        if year in REPORT:
            self.series[year] = dict(annual=rate, supplied=mt(s['cum']['import']-self.initial))

    def close(self, years):
        assert self.s['t'] == carbon.START+years
        assert self.residual < 1.e-8 and self.budget < 1.e-5 and self.mismatch < 1.e-8
        assert self.min_rate >= 0.
        total = mt(self.s['cum']['import']-self.initial)
        assert abs(sum(self.totals.values())-total) < 1.e-4
        return dict(annual=total/years, total=total, series=self.series, stocks=self.stocks,
                    mean={k:v/years for k,v in self.totals.items()}, min_rate=self.min_rate,
                    oxygen_fraction=old.oxygen(self.s,self.st)['all_share']-self.oxygen,
                    max_error=self.residual, max_ledger_Mt=self.budget, max_CH4_ppm=self.mismatch)


def coast(model, start, dt=2):
    """End the free CO2 comparison when the current plant production benchmark is crossed."""
    assert model.case.co2 == DESIGN[0] and not model.case.half and not model.case.methane_cut
    inv = Inventory(model,start,scale=dt/2)
    st,p,s = inv.st,inv.p,inv.s
    p['feedback_w_m2_k'] = model.loss
    m,n = start
    limit = carbon.LIMITS[0]
    error = 0.
    for year in range(dt,10001,dt):
        prev = s['air_co2']*st['dry_pa']/st['air_mol']
        heat = model.temp(m,n)
        co2 = prev*1.e6/st['dry_pa']
        # The free solver already includes CO2's own weathering and production terms.
        t = heat+old.forcing(co2,st['sweep'])/model.loss
        source,sink,nitrous,_,buried,_ = model.rates(t)
        inv.update(heat,buried)
        people = p['people_ch4_mol_yr']*old.M_CH4/1.e12
        p.update(wild_ch4_mol_yr=(source-people)*1.e12/old.M_CH4,
                 soil_ch4_per_yr=sink/st['tg_ch4_per_ppm'])
        old.step(s,st,p,dt,held=False,managed=False)
        n += nitrous*dt/model.x['ppm_N']
        m = s['air_ch4']*1.e6/st['air_mol']
        error = max(error,*map(abs,old.checks_of(s,st).values()))
        now = s['air_co2']*st['dry_pa']/st['air_mol']
        if now <= limit:
            assert error < 1.e-8 and s['cum']['import'] == inv.initial
            return dict(to_43_Pa_yr=year-dt+dt*(prev-limit)/(prev-now),max_error=error)
    raise ValueError('Carbon benchmark not reached')
