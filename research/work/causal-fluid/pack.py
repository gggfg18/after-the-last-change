"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/causal-fluid')
out=Path('outputs')
scripts=['build.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l[-1300:] if script in ['build.py','registry.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
files={p/k for k in scripts+[f"part{i}.{ext}" for i in range(1,6) for ext in ("txt","md")]+["panel.html","checks.txt","perturb_test.py","thermal_test.py","weyl_test.py","research-state.json","pack.py","archive.json","current.md","research-log.md"]}
prior=json.loads((p/'archive.json').read_text('utf8'))
for k,h in prior.items():
    item=Path(k)
    assert item.resolve().is_relative_to(root) and hashlib.sha256(item.read_bytes()).hexdigest()==h,k
    files.add(item)
files.update(out/f for f in ['Proof-Register-v52.json','Proof-Register-v52.html','Causal-Fluid-v52.html','Causal-Fluid-v52.pdf'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='先读 outputs/Causal-Fluid-v52.html，含交互图解和 25 页推导。核心证明在第 22–25 页。前篇 Causal-End-v51.html 需完整包。Proof-Register-v52.html 为合并清单。未发表研究稿，复算说明在 work/causal-fluid/research-log.md。完整包根目录执行 python -B -W error work/causal-fluid/pack.py。需要 Python、markdown-it-py、Playwright 与 Chromium、Poppler 的 pdfinfo、中文字体。交叉计算另需 SymPy 1.14。外部论文链接需要联网。'.encode()
assert len(prior)==1674
new_records=json.loads(docs['outputs/Proof-Register-v52.json'])
assert len(new_records)==3602 and new_records[50:]==json.loads(docs['outputs/Proof-Register-v51.json'])
for x in new_records[:50]:
    assert x['source']=='work/causal-fluid/current.md'
    assert ('## '+x['id']+'　'+x['title']) in docs[x['source']].decode('utf8')
delta={k:v for k,v in docs.items() if k not in prior}
delta['README.txt']+=' 这是第 52 版增量阅读包。若需要重建或打开全部历史链接，请用完整 Causal-Fluid-v52-Research.zip。'.encode()
delta['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in delta.items()).encode()
with ZipFile(out/'Causal-Fluid-v52.zip','w',compression=ZIP_DEFLATED) as z:
    for k,v in delta.items():z.writestr(k,v)
with ZipFile(out/'Causal-Fluid-v52.zip') as z:
    assert z.testzip() is None
    for k,v in delta.items():assert z.read(k)==v
import re,posixpath
anchors={}
for part in ['Proof-Register-v52','Causal-Fluid-v52','Proof-Register-v51','Causal-End-v51','Proof-Register-v50','Closed-Grain-v50','Proof-Register-v49','Before-Freeze-v49','Proof-Register-v48','No-Program-v48','Proof-Register-v47a','Scale-Return-v47a','Proof-Register-v47','Kept-Past-v47','Kept-Past-v47-Proofs','Proof-Register-v46','Origin-Weights-v46','Origin-Weights-v46-Proofs','Proof-Register-v45','After-Possibility-v45','After-Possibility-v45-Proofs','Proof-Register-v44','State-Constraint-v44','State-Constraint-v44-Proofs','Proof-Register-v43a','Positive-Boundary-v43a','Proof-Register-v43','Orbit-Order-v43','Orbit-Order-v43-Proofs','Proof-Register-v42a','Bounded-Spin-v42a','Proof-Register-v42','Field-Memory-v42','Proof-Register-v41a','Autonomous-Echo-v41a','Proof-Register-v41','Local-Response-v41','Proof-Register-v40','Inner-Witness-v40','Proof-Register-v39','Hidden-Links-v39','Proof-Register-v38','Quiet-Order-v38','Proof-Register-v37','Remembering-v37','Proof-Register-v36','Finite-Events-v36','Proof-Register-v35','One-Event-v35','Proof-Register-v34','Across-Pasts-v34','Proof-Register-v33','Restart-Law-v33','Proof-Register-v32','Next-Event-v32','Proof-Register-v31','Time-Direction-v31','Proof-Register-v30','Internal-Trigger-v30','Proof-Register-v29','Bare-Order-v29','Proof-Register-v28','Quantum-Rest-v28','Proof-Register-v27','Last-Current-v27','Proof-Register-v26','Hidden-Time-v26','Proof-Register-v25','No-Restart-v25','Proof-Register-v24','After-Stillness-v24','Proof-Register-v23','Equilibrium-v23','Proof-Register-v22','Inner-Observer-v22','Proof-Register-v21','Last-Distinction-v21','Proof-Register-v20','Closed-Future-v20','Proof-Register-v19','Fading-Evidence-v19','Proof-Register-v18','Energy-Room-v18','Proof-Register-v17','Finite-Vault-v17','Proof-Register-v16','Inside-Order-v16','Proof-Register-v15','Last-Clock-v15','Proof-Register-v14','Waiting-Time-v14','Proof-Register-v13','Future-Information-v13','Proof-Register-v12','Finite-History-v12','Proof-Register-v11','Horizon-Clock-v11','Proof-Register-v10','Internal-Time-v10','Proof-Register-v9','Time-from-Events-v9','Time-Equivalence','Proof-Register-v8-plus','Readable-Time-v8','Proof-Register-v8']:
    fn='outputs/'+part+'.html'
    content=docs[fn].decode()
    for path in re.findall('href="(.*?)"',content.split('<script>')[0]):
        if path.startswith(('https:','http:','data:')):continue
        target,_,anchor=path.partition('#')
        full=posixpath.normpath('outputs/'+target) if target else fn
        assert full in docs,(part,path)
        if anchor:
            if full not in anchors:anchors[full]=set(re.findall(r"""id=["']([^"']+)["']""",docs[full].decode()))
            assert anchor in anchors[full],(path,full)
print('All local routes present')
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Causal-Fluid-v52-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')