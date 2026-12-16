"""Starting mixtures and reduced trace gas dynamics on the climate branch."""
from dataclasses import dataclass
from math import expm1
from scipy.optimize import brentq
from .spectrum import HERE, TABLE, TESTS, baseline, extend, ref

old = ref.old
PREVIOUS = ref.HERE/'response.json'
PINS = {PREVIOUS: 'cb5f313b56b09f332fb7f5ad8cacacdbcedb086cb7af9b44e7151b0d048a211d',
        TABLE: '57261a12a3619c11aa6d00d691e6b47d1b7314e7abb238865ce35a5c2abae790'}
DESIGN = (400., 1.87, .10)
ANCHOR = 1.85   # ppm at which the Earth soil uptake was normalized
# Both count time from age 1000. Separate the older no-trace-gas and planned-air baselines.
YEARS = 100_000
REPORT = (0, 100, 500, 1000, 2000, 5000, 9000, 10_000, 20_000, 50_000, 90_000, 99_000, YEARS)


def load():
    a, b = (ref.read(ref.check(f, h)) for f,h in PINS.items())
    old_grid = baseline()
    assert b['parent'] == ref.sha(ref.FLUX)
    ref.check(HERE/'spectrum.py', b['producer'])
    fixed = ref.read(ref.FIXED)
    for source, root in [(a, ref.HERE), (fixed, ref.HERE)]:
        for path,h in source['inputs'].items():
            ref.check(ref.ROOT/path, h)
        for path,h in source['producer'].items():
            ref.check(root/path, h)
    grid = extend(old_grid,b['rows'][:-len(TESTS)])
    _, data, rows = ref.sources()
    assert [v['offset_C'] for v in rows] == [0, 2, 3]
    state = old.setting(data)
    return dict(grid=grid, data=data, fixed=fixed, rows=rows, previous=a, state=state,
                factor=a['clear_to_adjusted'], loss=a['sensitivity_W_m2_K'],
                ppm_N=rows[0]['nitrous']['stock_Tg_N_ppm'], ppm_M=state['tg_ch4_per_ppm'])


@dataclass(frozen=True)
class Case:
    co2: float = DESIGN[0]
    basis: str = 'design'
    food: float = .5
    soil: str = 'half_activity'
    half: float = 0.    # zero selects the linear uptake law
    loss: float = 0.    # zero selects the fitted response
    factor: float = 0.
    burial: str = 'fixed'
    methane_cut: float = 0.
    nitrogen: str = 'temperature'
    recovery: bool = False
    rates_total: bool = False


def mix(values, fraction):
    return values[0]+fraction*(values[1]-values[0])


def blend(knots, delta):
    t = min(3.,max(0.,delta))
    i,w = (0,t/2) if t < 2. else (1,t-2)
    return tuple(u+(v-u)*w for u,v in zip(knots[i],knots[i+1],strict=True))


class Model:
    """At a given atmospheric CO2 concentration, solve CH4 balance and invert N2O forcing."""

    def __init__(self, inputs, case):
        self.x = inputs
        self.case = c = case
        assert c.basis in ('design','coupled')
        self.loss = c.loss or inputs['loss']
        self.scale = (c.factor or inputs['factor'])/self.loss
        st = inputs['state']
        assert min(st['sweep']) <= c.co2 <= max(st['sweep'])
        self.carbon = old.forcing(c.co2,st['sweep'])/self.loss
        self.prod = old.production(c.co2,st)
        self.design_heat = self.scale*ref.interpolate(inputs['grid'],*DESIGN[1:])
        self.zero = self.design_heat if c.basis == 'design' else 0.
        self.knots = []
        for row,bed in zip(inputs['rows'],inputs['fixed']['cases'],strict=True):
            m = row['methane']
            n = row['nitrous']['cases'][c.nitrogen]
            land = self.prod*m['margin_Tg']+mix(m['food_Tg'],c.food)
            water = self.prod*m['cases']['temperature']['water_Tg']
            uptake = m['cases'][c.soil]['uptake_Tg_ppm']
            source = mix(n['total'],c.food)
            wet = mix(n['fresh'],c.food)+mix(n['salt'],c.food)
            buried = self.prod*bed['sediment']['cases'][c.burial]['buried']
            self.knots.append((land*(1-c.methane_cut)+water,uptake,source,wet,buried,land*c.methane_cut))

    def temp(self, methane, nitrous):
        return self.scale*ref.interpolate(self.x['grid'], methane,nitrous)+self.carbon-self.zero

    def biological(self, temp):
        return temp+(self.zero if self.case.rates_total else 0.)

    def rates(self, temp):
        return blend(self.knots, self.biological(temp))

    def slope(self, linear, methane):
        k = self.case.half
        return linear*(k+ANCHOR)/(k+methane) if k else linear

    def methane(self, temp):
        source, uptake, *_ = self.rates(temp)
        linear = source/uptake
        k = self.case.half
        if not k:
            return linear
        return k*linear/(k+ANCHOR-linear) if k+ANCHOR > linear else None

    def solve(self, target):
        m = self.methane(target)
        source,sink,n,water,_,cut = self.rates(target)
        c = self.case
        out = dict(co2=c.co2, basis=c.basis, target=target, methane=m, source=source,
                   avoided_CH4=cut, uptake=sink, critical_K=source/sink-ANCHOR,
                   nitrogen=n, wet_N=water, production=self.prod)
        if m is None:
            return dict(out, status='source exceeds soil capacity')
        xs = self.x['grid']['methane']
        if not xs[0] <= m <= xs[-1]:
            return dict(out, status='methane outside spectrum')
        lo,hi = self.x['grid']['nitrous'][0],self.x['grid']['nitrous'][-1]
        out['at_0.10'] = self.temp(m,lo)
        if self.temp(m,lo) > target+1.e-10:
            return dict(out, status='too warm at 0.10')
        if self.temp(m,hi) < target:
            return dict(out, status='too cool at grid limit')
        z = lo if self.temp(m,lo) >= target else brentq(lambda q:self.temp(m,q)-target,lo,hi)
        assert abs(self.temp(m,z)-target) < 1.e-8
        assert abs(source-m*self.slope(sink,m)) < 1.e-9
        return dict(out, status='balanced', nitrous=z, vs_coupled=target+self.zero,
                    vs_design=target+self.zero-self.design_heat, required_N_lifetime=z*self.x['ppm_N']/n,
                    excess_CH4_Mt=(m-DESIGN[1])*self.x['ppm_M'], excess_N_Mt=(z-DESIGN[2])*self.x['ppm_N'])

    def at_design_nitrous(self):
        """Free CH4 at fixed 0.10 ppm N2O. A root can lie outside the biological knots."""
        def error(t):
            return self.temp(self.methane(t),DESIGN[2])-t
        t = brentq(error,-4.,8.)
        return dict(change=t, methane=self.methane(t), vs_coupled=t+self.zero,
                    vs_design=t+self.zero-self.design_heat)


def path(model, start, *, offset=0., land_only=False, lifetime=None, dt=10, duration=YEARS,
         carbon=None, stop_at=None):
    """March from a prepared gas inventory, with optional conserved carbon accounting."""
    assert duration % dt == 0 and 0 <= offset <= 1
    assert lifetime is None or lifetime > 0
    x = model.x
    m0,n0 = start
    m,n = start
    stock_m,stock_n = x['ppm_M'], x['ppm_N']
    emitted = treated = consumed = oxidized = released = cut = 0.
    temp = model.temp(m,n)
    low = high = temp
    outside = too_hot = 0
    crossed = None
    series = {}

    def sample():
        return dict(methane=m, nitrous=n, change_C=temp, avoided_N=treated, released_N=emitted,
                    lost_N=consumed, avoided_CH4=cut, oxidized_CH4=oxidized, released_CH4=released)

    series[0] = sample()
    for year in range(dt,duration+1,dt):
        source,uptake,rate,wet,buried,avoided = model.rates(temp)
        if not 0 <= model.biological(temp) <= 3.:
            outside += dt
        if temp > 3.+1.e-9:
            too_hot += dt
        # Exact update for linear oxidation, coefficients fixed during one step.
        # For saturating soil use the effective slope at the start of the step.
        k = model.slope(uptake,m)
        dm = (source/k-m)*(-expm1(-dt*k/stock_m))
        released += source*dt
        oxidized += source*dt-dm*stock_m
        cut += avoided*dt
        interception = offset*(rate-wet if land_only else rate)
        q = (rate-interception)/stock_n
        dn = q*dt if lifetime is None else (q*lifetime-n)*(-expm1(-dt/lifetime))
        emitted += rate*dt
        treated += interception*dt
        if lifetime is not None:
            consumed += (q*dt-dn)*stock_n
        m,n = m+dm,n+dn
        if carbon:
            carbon.step(dt, temp, source, k, buried, m, year)
        previous,temp = temp,model.temp(m,n)
        low,high = min(low,temp),max(high,temp)
        if crossed is None and previous <= 3. < temp:
            crossed = year-dt+dt*(3.-previous)/(temp-previous)
        if year in REPORT or year == duration:
            series[year] = sample()
        if stop_at is not None and temp > stop_at:
            return temp
    if stop_at is not None:
        return high
    err = dict(nitrogen=abs((n-n0)*stock_n+treated+consumed-emitted)/emitted,
               methane=abs((m-m0)*stock_m+oxidized-released)/released)
    assert max(err.values()) < 1.e-9
    report = dict(series=series, low=low, high=high, crossing=crossed, outside_yr=outside,
                  above_band_yr=too_hot, check=err, annual_N=emitted/duration,
                  annual_offset_N=treated/duration, annual_loss_N=consumed/duration)
    if carbon:
        report['carbon'] = carbon.close(duration)
    return report


def minimum(model, start, dt):
    """Smallest constant share of every N2O source offset to keep warming <=3 °C."""
    if model.temp(*start) < 2.-1.e-8:
        raise ValueError('Start below the band')
    def excess(fraction):
        return path(model,start,offset=fraction,dt=dt,stop_at=3.25)-3.
    left, right = 0., 1.
    if excess(left) <= 0:
        return 0.
    if excess(right) > 1.e-8:
        raise ValueError('Cannot hold within the band')
    # Require the upper (feasible) side and keep the bracket below one part in a million.
    for _ in range(21):
        middle = .5*(left+right)
        if excess(middle) > 0.:
            left = middle
        else:
            right = middle
    return right


def fixed_nitrous(x, basis, target):
    """Choose CO2 for zero methane intervention at the existing nitrous oxide level."""
    def mismatch(co2):
        model = Model(x,Case(co2=co2,basis=basis))
        return model.temp(model.methane(target),DESIGN[2])-target
    co2 = brentq(mismatch,280.,1000.)
    model = Model(x,Case(co2=co2,basis=basis))
    out = model.solve(target)
    assert out['status'] == 'balanced' and abs(out['nitrous']-DESIGN[2]) < 1.e-8
    out.update(pressure_Pa=co2*x['state']['dry_pa']*1.e-6, nitrous=DESIGN[2])
    return out
