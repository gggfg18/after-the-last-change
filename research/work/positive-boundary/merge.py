"""Join two already verified releases. No overwrites of archived records."""
from pathlib import Path
import hashlib,re,json,posixpath
from zipfile import ZipFile,ZIP_DEFLATED
here=Path(__file__).resolve()
out=here.parents[2]/'outputs'
docs={}
for stem in ('Orbit-Order-v43-Research','Positive-Boundary-v43a'):
    with ZipFile(out/(stem+'.zip')) as z:
        lines=z.read('sha256.txt').decode('utf8').splitlines()
        assert len(lines)+1==len(z.namelist())==len(set(z.namelist()))
        for line in lines:
            sha,k=line.split('  ',1)
            data=z.read(k)
            assert hashlib.sha256(data).hexdigest()==sha
            if k.startswith(('work/','outputs/')):
                assert k not in docs
                docs[k]=data
assert len(docs)==1499
docs['work/positive-boundary/merge.py']=here.read_bytes()
for name in ['outputs/Proof-Register-v43a.html','outputs/Orbit-Order-v43.html','outputs/Orbit-Order-v43-Proofs.html','outputs/Positive-Boundary-v43a.html']:
    html=docs[name].decode('utf8').split('<script>')[0]
    for url in re.findall('href="([^"]+)"',html):
        if url.startswith(('http:','https:','data:')):continue
        path,_,anchor=url.partition('#')
        file=posixpath.normpath('outputs/'+path) if path else name
        assert file in docs,(name,url)
        if anchor:
            assert ('id="'+anchor+'"').encode() in docs[file] or ("id='"+anchor+"'").encode() in docs[file],(name,url)
print('Local routes verified.')
def read_records(tag):
    return json.loads(docs['outputs/Proof-Register-v'+tag+'.json'])
latest=read_records('43a')
assert len(latest)==len({r['id'] for r in latest})==2966
assert latest[10:]==read_records('43') and latest[54:]==read_records('42a')
docs['README.txt']='''最后一次变化之后　·　第 43 版与 43a 补注
本地研究稿。请从 outputs/Orbit-Order-v43.html 或同名四页 PDF 开始。
正文是 outputs/Orbit-Order-v43-Proofs.pdf，共 22 页。后续另读 outputs/Positive-Boundary-v43a.pdf，共 5 页。
合并证明清单请开 outputs/Proof-Register-v43a.html，含 2,966 项，不全是独立定理。
第 43 版 GO01–44 说明零宇宙学常数下的条件与分类。DS01–10 属于 43a，专门分析正宇宙学常数。
第 42a 版和更早文档按原路径收录，详见 sha256.txt。
在解压根目录依次执行以下命令可重建。依赖与核验局限见 work/orbit-order/research-log.md。
python -B -W error work/orbit-order/pack.py
python -B -W error work/positive-boundary/build.py
python -B -W error work/positive-boundary/merge.py
数学推导未经过独立同行评审。脚本验证具体算例、文件与排版，不能证明所有一般定理。
'''.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Orbit-Order-v43a-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED,compresslevel=4) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert len(docs)==len(z.namelist())==len(set(z.namelist()))
    for k,v in docs.items():assert z.read(k)==v,k
    for line in z.read('sha256.txt').decode('utf8').splitlines():
        h,k=line.split('  ',1)
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst.name,len(docs),'entries',dst.stat().st_size,'bytes, verified.')
