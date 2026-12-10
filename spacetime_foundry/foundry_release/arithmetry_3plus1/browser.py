from playwright.sync_api import sync_playwright
from pathlib import Path
import json
p=Path(__file__).parent
with sync_playwright() as w:
 b=w.chromium.launch(executable_path='/usr/bin/chromium',headless=True,args=['--no-sandbox'])
 page=b.new_page(viewport={'width':1440,'height':1100},device_scale_factor=1);err=[];page.on('pageerror',lambda e:err.append(str(e)))
 page.set_content((p.parent/'Arithmetry_3plus1_Spacetime_Foundry.html').read_text(),timeout=120000);page.wait_for_function("document.querySelector('#localE').textContent !== '—'",timeout=120000)
 page.screenshot(path=str(p/'section.png'),full_page=True);page.select_option('#kind','offdiag');page.screenshot(path=str(p/'shear.png'),full_page=True);page.locator('[data-view=projection]').click();page.screenshot(path=str(p/'projection.png'),full_page=True);page.locator('[data-view=feedback]').click();page.screenshot(path=str(p/'feedback.png'),full_page=True);page.locator('[data-view=section]').click();page.select_option('#case','strong');page.select_option('#axis','0');page.locator('#time').fill('0.05');page.wait_for_timeout(1000);o={'errors':err,'strongEinstein':page.locator('#ein').inner_text(),'localE':page.locator('#localE').inner_text()};page.select_option('#case','zero');o['zero']=page.locator('#energy').inner_text();page.locator('#legacy').click();page.wait_for_timeout(800);o['legacyLoaded']=page.frame_locator('#oldframe').locator('h1').count()>0;print(o);(p/'browser.json').write_text(json.dumps(o,indent=2));b.close()
