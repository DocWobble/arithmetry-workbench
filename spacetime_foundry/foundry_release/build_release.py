from pathlib import Path
import json
p=Path(__file__).parent
read=lambda f:(p/f).read_text()
load=lambda f:json.loads(read(f))
engine='\n'.join(read(f) for f in ['native_observer.js','arithmetry_3plus1/engine.js','adaptive.js','arithmetry_3plus1/tensor.js','symbolic.js'])
data={k:load(f) for k,f in [('native','native/native.json'),('strong','native/strong.json'),('adaptive','adaptive.json'),('full','arithmetry_3plus1/demo.json'),('zero','arithmetry_3plus1/demo_zero.json'),('fullValidation','arithmetry_3plus1/validation.json'),('refinement','arithmetry_3plus1/refinement.json')]}
html=read('ui.html').replace('/* ENGINE */',engine).replace('/* DATA */','const DATA='+json.dumps(data,separators=(',',':')).replace('</','<\\/')+';').replace('/* APP */',read('app.js'))
(p.parent/'Arithmetry_Spacetime_Foundry_RC1.html').write_text(html)
