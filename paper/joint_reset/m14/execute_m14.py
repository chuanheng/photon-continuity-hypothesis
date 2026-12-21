import json,io,contextlib,traceback
n=json.load(open('reproduce_m14.ipynb'));ns={'__name__':'__notebook__'};count=0
for c in n['cells']:
 if c.get('cell_type')!='code':continue
 count+=1;out=io.StringIO();err=io.StringIO()
 try:
  with contextlib.redirect_stdout(out),contextlib.redirect_stderr(err):exec(''.join(c['source']),ns)
 except Exception:traceback.print_exc(file=err);raise
 c['execution_count']=count;c['outputs']=[]
 if out.getvalue():c['outputs'].append({'output_type':'stream','name':'stdout','text':out.getvalue()})
 if err.getvalue():c['outputs'].append({'output_type':'stream','name':'stderr','text':err.getvalue()})
assert count==4 and any('M14 tests 10' in o.get('text','') for c in n['cells'] for o in c.get('outputs',[]))
json.dump(n,open('reproduce_m14.ipynb','w'),ensure_ascii=False,indent=1);print('Fresh process cells',count,'tests=10; ipykernel unavailable')
