"""Execute every notebook code cell in a fresh Python interpreter namespace.
This environment has no IPython kernel package, so this records a clean-process execution
and reports that limitation rather than claiming a kernel run."""
import json, contextlib, io, traceback
from pathlib import Path
p=Path('reproduce_m10.ipynb'); nb=json.loads(p.read_text()); ns={'__name__':'__notebook__'}; count=0
for cell in nb['cells']:
    if cell.get('cell_type')!='code': continue
    count+=1; out=io.StringIO(); err=io.StringIO()
    try:
        with contextlib.redirect_stdout(out),contextlib.redirect_stderr(err): exec(''.join(cell['source']),ns)
    except Exception:
        traceback.print_exc(file=err); raise
    cell['execution_count']=count; cell['outputs']=[]
    if out.getvalue(): cell['outputs'].append({'output_type':'stream','name':'stdout','text':out.getvalue()})
    if err.getvalue(): cell['outputs'].append({'output_type':'stream','name':'stderr','text':err.getvalue()})
assert count==4
assert any('M10 tests 10' in o.get('text','') for c in nb['cells'] for o in c.get('outputs',[]))
p.write_text(json.dumps(nb,ensure_ascii=False,indent=1)+'\n')
print('Fresh process cells',count,'tests=10; IPython kernel unavailable in this runtime')
