import ast, collections, hashlib, json, pathlib, stat, warnings, zipfile
root=pathlib.Path('/tmp/w107v2/input')
zfile=root.parent/'input.zip'
def h(b): return hashlib.sha256(b).hexdigest()
def nodup(pairs):
    d={}
    for k,v in pairs:
        if k in d: raise ValueError(k)
        d[k]=v
    return d
pins={'ZIP':'4df7631ca7aa0845f7337e7768ff70f4ad539d6b1c0ccc7d6f0cadf27e2f1d98','MANIFEST_SHA256.json':'1f36c5a8a1861cf5d2b8acb9b9cc1a0cd8232d7c08db0da057c2fb61622afc9c','MANIFEST_SHA256.txt':'dedd571ffb32299d5269520cb4d744311951e857b2936a12f4762745e59e16b4'}
with zipfile.ZipFile(zfile) as z:
    names=z.namelist()
    raw={n:z.read(n) for n in names}
    if len(names)!=len(raw) or z.testzip(): raise ValueError('duplicate or corrupt')
    bad=[n for n in names if pathlib.PurePosixPath(n).is_absolute() or '..' in pathlib.PurePosixPath(n).parts or '\\' in n]
    symlinks=[i.filename for i in z.infolist() if stat.S_ISLNK(i.external_attr>>16)]
    special=[i.filename for i in z.infolist() if stat.S_IFMT(i.external_attr>>16) not in (0,stat.S_IFREG)]
    executable=[i.filename for i in z.infolist() if i.external_attr>>16 & 0o111]
    actual={'ZIP':h(zfile.read_bytes()),**{n:h(raw[n]) for n in pins if n!='ZIP'}}
    manifest=json.loads(raw['MANIFEST_SHA256.json'],object_pairs_hook=nodup)
    txt={}
    for l in raw['MANIFEST_SHA256.txt'].decode().splitlines():
        v,k=l.split('  ',1)
        if k in txt: raise ValueError(k)
        txt[k]=v
    if manifest!=txt or set(raw)-set(pins)!=set(txt) or not all(h(raw[k])==v for k,v in txt.items()): raise ValueError('manifest mismatch')
    astresults={}
    dupjson=[]
    warnings_list=[]
    bom=[]; crlf=[]; badutf8=[]
    for n,b in raw.items():
        if b.startswith(b'\xef\xbb\xbf'):bom.append(n)
        if b'\r\n' in b:crlf.append(n)
        try:s=b.decode()
        except UnicodeError:badutf8.append(n);continue
        if n.endswith('.json'):
            try:json.loads(s,object_pairs_hook=nodup)
            except ValueError as e:dupjson.append([n,str(e)])
        if n.endswith('.py'):
            with warnings.catch_warnings(record=True) as ws:
                warnings.simplefilter('always')
                tree=ast.parse(s,filename=n)
            warnings_list.extend([str(w.message) for w in ws])
            c=collections.Counter()
            for x in ast.walk(tree):
                if isinstance(x,ast.Assert): c['assert']+=1
                if isinstance(x,ast.ExceptHandler):
                    if x.type is None:c['bare_except']+=1
                    if x.body and all(isinstance(a,ast.Pass) for a in x.body):c['silent_except']+=1
            astresults[n]=dict(c)
    report=dict(bytes=zfile.stat().st_size,pins_ok=actual==pins,pins=actual,members=len(names),hashes=len(txt),tracks=sorted(set(n.split('/')[0] for n in names if '/' in n)),bad_paths=bad,symlinks=symlinks,special_members=special,executable_bits=executable,bytecode=[n for n in names if '.pyc' in n or '__pycache__' in n],json_duplicates=dupjson,ast_results=astresults,ast_totals=dict(sum((collections.Counter(c) for c in astresults.values()),collections.Counter())),warnings=warnings_list,bom=bom,crlf=crlf,invalid_utf8=badutf8)
print(json.dumps(report,indent=2))
