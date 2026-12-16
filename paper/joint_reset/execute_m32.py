"""Start in a fresh interpreter. Run a real in-process IPython kernel without sockets."""
import os
import sys
import tempfile
from pathlib import Path


def main():
    import nbformat
    from ipykernel.inprocess.manager import InProcessKernelManager
    root = Path(__file__).resolve().parent
    os.chdir(root)
    notebook = root/'reproduce_m32.ipynb'
    nb = nbformat.read(notebook, as_version=4)
    km = InProcessKernelManager()
    km.start_kernel()
    client = km.client()
    client.start_channels()
    count = 0
    try:
        for cell in nb.cells:
            if cell.cell_type!='code':
                continue
            count += 1
            cell.outputs=[]
            msg_id = client.execute(cell.source+"\nimport sys; sys.stdout.flush(); sys.stderr.flush()",store_history=True,allow_stdin=False)
            reply = client.get_shell_msg(timeout=300)
            assert reply['parent_header']['msg_id']==msg_id
            if reply['content']['status']!='ok':
                raise RuntimeError('\n'.join(reply['content']['traceback']))
            cell.execution_count = reply['content']['execution_count']
            assert cell.execution_count==count
            while True:
                msg = client.get_iopub_msg(timeout=60)
                if msg["msg_type"] != "stream" and msg["parent_header"].get("msg_id")!=msg_id:
                    continue
                typ = msg['msg_type']
                if typ=='status' and msg['content']['execution_state']=='idle':
                    break
                if typ in ('stream','display_data','execute_result'):
                    cell.outputs.append(nbformat.v4.output_from_msg(msg))
                if typ=='error':
                    raise RuntimeError(msg['content'])
            print('Cell',count,'outputs',len(cell.outputs),flush=True)
    finally:
        km.kernel.shell.history_manager.end_session()
        client.stop_channels()
        km.shutdown_kernel()
    outputs = [o for cell in nb.cells for o in cell.get('outputs',[])]
    assert sum('image/png' in o.get('data',{}) for o in outputs)==6
    assert any('Ran 48 tests' in o.get('text','') for o in outputs)
    nbformat.validate(nb)
    nbformat.write(nb,notebook)
    print('Fresh in-process kernel. Cells executed:',count)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        os.environ.update(IPYTHONDIR=tmp,OPENBLAS_NUM_THREADS='1',MPLBACKEND='Agg')
        main()
