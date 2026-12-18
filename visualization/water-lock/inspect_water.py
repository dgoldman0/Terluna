"""Exercise a generated viewer in an offline Chromium session."""
import argparse
from pathlib import Path

import numpy as np
from playwright.sync_api import sync_playwright


def inspect(page, product, screenshot):
    errors = []
    page.on('pageerror', lambda error: errors.append(str(error)))
    page.goto(product.with_suffix('.html').resolve().as_uri(), wait_until='load')
    page.wait_for_selector('body[data-ready=yes]', timeout=15000)
    page.screenshot(path=str(screenshot), full_page=True)
    with np.load(product) as data:
        fields = list(data['fields'])
        mean = data['mean']
        phase = data['phase']
        def vals(record, name):
            return record[fields.index(name)]
        i = page.evaluate('selected')
        r, c = divmod(i, 64)
        z = vals(mean, 'edge_agl_m')[:, r, c]+data['elevation_m'][r, c]
        flux = (vals(mean, 'rain_dry')+vals(mean, 'snow_dry'))[:, r, c]
        expected = np.interp(45000., z[::-1], flux[::-1])
        np.testing.assert_allclose(page.evaluate('sample("extra",selected)'), expected, rtol=2.e-5)
        page.click('#surface')
        np.testing.assert_allclose(page.evaluate('sample("total",selected)'),
                                   sum(vals(mean, n)[-1, r, c] for n in ('rain_out', 'snow_out')), rtol=1.e-6)
        page.locator('#map').press('ArrowRight')
        assert page.evaluate('selected') == r*64+(c+1)%64
        page.locator('#map').press('ArrowLeft')
        page.select_option('#field', 'liquid_g_m3')
        page.select_option('#axis', 'native')
        page.select_option('#level', '9')
        page.select_option('#hour', '13')
        page.wait_for_function('cache.has(13) && frame === cache.get(13)')
        np.testing.assert_allclose(page.evaluate('sample("liquid_g_m3",selected)'),
                                   vals(phase[12], 'liquid_g_m3')[9, r, c], rtol=1.e-6)
        page.select_option('#field', 'longest')
        assert page.locator('#hour').is_disabled()
        assert page.evaluate('sample("longest",selected)') == data['longest'][9, r, c]*6.5
        page.click('#dry')
        page.click('button[data-h="20"]')
        assert page.locator('#dry').get_attribute('aria-pressed') == 'true'
        assert page.evaluate('el("km").value') == '20'
        page.set_viewport_size({'width': 390, 'height': 844})
        assert page.evaluate('document.documentElement.scrollWidth <= 390')
        assert not errors, errors
        print('Verified column', r, c, 'at 45 km', expected, 'mm per day and checked surface, phase and spells')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('product', type=Path)
    p.add_argument('screenshot', type=Path)
    args = p.parse_args()
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(headless=True)
        inspect(browser.new_page(viewport={'width': 1370, 'height': 970}, offline=True),
                args.product, args.screenshot)
        browser.close()
