from playwright.sync_api import sync_playwright
from pathlib import Path
import json
base=Path(__file__).resolve().parent
html=base/'geometry_without_geometry.html'
if not html.exists(): html=base.parent/'geometry_without_geometry.html'
with sync_playwright() as p:
    b=p.chromium.launch(executable_path='/usr/bin/chromium',args=['--no-sandbox'])
    page=b.new_page(viewport={'width':1280,'height':1050},accept_downloads=True)
    errors=[];page.on('pageerror',lambda e:errors.append(str(e)))
    # set_content avoids sandbox file:// navigation restrictions; uses exact standalone bytes.
    page.set_content(html.read_text());page.wait_for_function("window.GWGDemo && GWGDemo.getMetrics().compute_ms !== undefined")
    results={'initial':page.evaluate('GWGDemo.getMetrics()')};page.screenshot(path=str(base/'preview.png'))
    page.click('#big');page.wait_for_function("GWGDemo.getMetrics().expression_factors===30");results['big']=page.evaluate('GWGDemo.getMetrics()')
    page.click('#microBtn');page.wait_for_function("GWGDemo.getMetrics().mode==='micro'");results['micro']=page.evaluate('GWGDemo.getMetrics()');page.screenshot(path=str(base/'microscope.png'))
    page.click('#sectBtn');page.wait_for_function("GWGDemo.getMetrics().mode==='section'");results['section']=page.evaluate('GWGDemo.getMetrics()')
    with page.expect_download() as d:page.click('#export')
    d.value.save_as(str(base/'browser-export.json'));page.set_input_files('#file',str(base/'browser-export.json'));page.wait_for_function("document.getElementById('message').textContent.startsWith('Imported')")
    results['errors']=errors;results['json_round_trip']=True
    assert not errors and results['micro']['leaf_intersections']>0 and not results['micro']['truncated'] and results['micro']['subpixel_bounds']==0
    assert results['big']['implicit_spheres']==str(4**30) and results['big']['leaf_nodes_visited']==0
    (base/'browser-results.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2));b.close()
