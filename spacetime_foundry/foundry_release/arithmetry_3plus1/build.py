from pathlib import Path
import json,base64
p=Path(__file__).parent
models={k:json.loads((p/f).read_text()) for k,f in [('normal','demo.json'),('strong','demo_strong.json'),('zero','demo_zero.json'),('frozen','demo_frozen.json')]}
valid=dict(zip(['normal','strong','zero','frozen'],json.loads((p/'validation.json').read_text())))
app='const MODELS='+json.dumps(models,separators=(',',':'))+';\nconst VALID='+json.dumps(valid)+';\nconst REFINE='+ (p/'refinement.json').read_text()+';\nconst LEGACY='+json.dumps(base64.b64encode((p.parent/'Arithmetry_Coupled_Spacetime_Foundry.html').read_bytes()).decode())+';\n'+(p/'app.js').read_text()
s=(p/'ui.html').read_text().replace('/* ENGINE */',(p/'engine.js').read_text()+'\n'+(p/'tensor.js').read_text()).replace('/* APP */',app)
(p.parent/'Arithmetry_3plus1_Spacetime_Foundry.html').write_text(s)
