"""Reference curves from EOS (pip install eoshep): B->pi and B_s->K form factors from LCSRs at O(alpha_s), EOS defaults."""
import json, pathlib, eos
p = eos.Parameters.Defaults(); q = [i*.5 for i in range(25)]; out = {'version': eos.__version__, 'q2': q}
for k, ch in (('B->pi', 'B->pi'), ('Bs->K', 'B_s->K')):
    out[k] = {n: [round(eos.Observable.make(f'{ch}::{f}(q2)', p, eos.Kinematics(q2=x), eos.Options(**{'form-factors': 'DKMMO2008'})).evaluate(), 5) for x in q] for n, f in (('fp', 'f_+'), ('f0', 'f_0'), ('fT', 'f_T'))}
pathlib.Path(__file__).with_name('eos_reference.json').write_text(json.dumps(out)); print(out['version'], out['B->pi']['fp'][:3])
