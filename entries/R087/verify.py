"""Verify a self-contained release using only Python 3.11 or later."""
from pathlib import Path, PurePosixPath
import ast, hashlib, json, re, sys, posixpath
from urllib.parse import unquote,urlsplit
BASE=Path(__file__).resolve().parent
def need(ok,label):
    if not ok:raise ValueError(label)
def inspect_record(manifest,files,get):
    def read(n):return get(n).decode('utf-8-sig')
    def payload(n):return json.loads(read(n))
    def link(doc,target):
        u=urlsplit(target)
        if u.scheme in ('https','http'):return
        need(not u.scheme and not u.netloc and not u.path.startswith('/'),target)
        if not u.path:return
        path=posixpath.normpath(posixpath.join(posixpath.dirname(doc),unquote(u.path)))
        need('..' not in PurePosixPath(path).parts and (path in files or any(k.startswith(path+'/') for k in files)), doc+' -> '+target)
    index=payload('ENTRY.json')
    need(set(manifest)|{'SHA256SUMS.json'}==files,'Unexpected or missing files')
    need(len(files)==len(set(n.lower() for n in files)),'Case collision')
    need({'README.md','ENTRY.json','CITATION.cff','LICENSE','LICENSES/MIT.txt','LICENSES/CC-BY-4.0.txt','REPRODUCE.md','RIGHTS.md','PROVENANCE.json','THIRD_PARTY.md','REFERENCES.md','REVIEW.md',index['id']+'.pdf','verify.py'}<=files,'Missing publication component')
    gid = 'CC-01-' + index['id']
    need(index['global_id'] == gid and index['collection_id'] == 'CC-01', 'Identifier')
    need(read('README.md').startswith('# '+gid+' '), 'Title identifier')
    need(index['collection'] == 'Computation and Complexity, Volume I', 'Volume')
    need(index['version'] == '1.0.0' and gid in read('CITATION.cff'), 'Citation')
    need(index['source_sha256'] == manifest[index['primary']], 'Primary evidence hash')
    need(index['statement'] and index['references'],'Claim or sources missing')
    need('CC-BY-4.0' in read('CITATION.cff') and 'MIT' in read('CITATION.cff'),'CFF')
    links=0
    for n,h in manifest.items():
        need(n.isascii() and '..' not in PurePosixPath(n).parts and not n.startswith('/'),n)
        content=get(n)
        need(hashlib.sha256(content).hexdigest()==h,n)
        if n.endswith('.py'):ast.parse(content,filename=n)
        if n.endswith('.json'):json.loads(content)
        if n.endswith('.md'):
            for url in re.findall(r'\]\(([^)\n]+)\)',read(n)):link(n,url);links+=1
    need(index['primary'] in files,'Primary evidence')
    for path in index['supporting_files']:need(path in files,path)
    for cmd in index['commands']:
        path=next((item for item in cmd.split() if item.endswith(('.py','.ps1','.mjs','.cjs'))),None)
        if path:need(path.removeprefix('./') in files,path)
    for name in index['tex_sources']:
        text=read(name)
        for p in re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^{}]+)\}',text):
            path=posixpath.join(posixpath.dirname(name),p)
            need(path in files or path+'.pdf' in files,path)
    if 'tools/cases.json' in files:
        for record in payload('tools/cases.json'):
            folder,script,*options=record['run'].split()
            need('repro/'+folder+'/'+script in files,script)
            if options and options[-1][0] in ':=':need('repro/'+folder+'/'+options[-1][1:] in files,options[-1])
            if 'stdout' in record:need(record['stdout'] in files,record['stdout'])
    if 'repro/C08/instances.json' in files:
        for item in payload('repro/C08/instances.json'):
            for key in ('proof','cnf','mapping','record'):need('repro/C08/'+item[key] in files,item[key])
    for record in payload('PROVENANCE.json')['files']:
        n=record['path']
        need(manifest[n]==record['sha256'],n)
        if n.endswith(('.py','.cpp','.cs','.cjs','.mjs','.ps1')):need(record['license']=='MIT',n)
        if n.endswith(('.pdf','.tex','.md')):need(record['license']=='CC-BY-4.0',n)
    return {'id':index['id'],'status':'pass','files':len(files),'local_and_external_links':links}
def verify(root):
    manifest=json.loads((root/'SHA256SUMS.json').read_bytes())
    files=set()
    for p in root.rglob('*'):
        name=p.relative_to(root)
        if set(name.parts)&{'.git','.venv','__pycache__','.pytest_cache'}:continue
        need(not p.is_symlink(),str(p))
        if p.is_file():files.add(name.as_posix())
    return inspect_record(manifest,files,lambda k:(root/k).read_bytes())
if __name__=='__main__':print(json.dumps(verify(BASE),indent=2))
