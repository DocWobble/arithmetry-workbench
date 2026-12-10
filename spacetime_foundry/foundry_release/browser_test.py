from playwright.sync_api import sync_playwright
from pathlib import Path
import json
p=Path(__file__).parent; errors=[]; tests=[]
with sync_playwright() as w:
    b=w.chromium.launch(executable_path='/usr/bin/chromium',args=['--no-sandbox','--disable-dev-shm-usage']);page=b.new_page(viewport={'width':1440,'height':1350},device_scale_factor=1)
    page.on('pageerror',lambda e:errors.append(str(e)))
    page.set_content((p.parent/'Arithmetry_Spacetime_Foundry_RC1.html').read_text(),timeout=90000);page.wait_for_timeout(1300)
    assert page.locator('#v1').inner_text()=='22,425',page.locator('#v1').inner_text();assert 'ms' in page.locator('#v4').inner_text();page.screenshot(path=str(p.parent/'Arithmetry_RC1_Observatory.png'));tests.append('native section')
    for view in ['projection','volume','residual']:
        page.locator(f'[data-view={view}]').click();page.wait_for_timeout(650);assert page.locator('#cap').inner_text();tests.append(view)
        if view=='volume':page.screenshot(path=str(p.parent/'Arithmetry_RC1_3D.png'))
        if view=='residual':page.screenshot(path=str(p.parent/'Arithmetry_RC1_Residual.png'))
    page.locator('#case').select_option('full');page.wait_for_timeout(1800);assert 'einstein' in page.locator('#k2').inner_text().lower();tests.append('local 3+1')
    page.locator('#case').select_option('coupled');page.wait_for_timeout(700);assert page.locator('#v1').inner_text()=='3';page.screenshot(path=str(p.parent/'Arithmetry_RC1_Adaptive.png'));tests.append('adaptive field')
    page.locator('[data-page=equations]').click();assert 'exact identities' in page.locator('#symout').inner_text();tests.append('symbolic identities')
    page.locator('[data-page=verify]').click();assert 'query speedup' in page.locator('#bench').inner_text();page.screenshot(path=str(p.parent/'Arithmetry_RC1_Verification.png'));tests.append('verification')
    page.locator('[data-page=construct]').click();page.locator('#solve').click();page.wait_for_timeout(2400);assert 'ACCEPT' in page.locator('#solveLog').inner_text(),page.locator('#solveLog').inner_text();tests.append('browser adaptive compile')
    page.locator('#case').select_option('zero');page.wait_for_timeout(500);assert 'einstein' in page.locator('#k2').inner_text().lower();tests.append('zero control')
    b.close()
print({'tests':tests,'errors':errors});(p/'browser_test.json').write_text(json.dumps({'tests':tests,'errors':errors},indent=2));assert not errors
