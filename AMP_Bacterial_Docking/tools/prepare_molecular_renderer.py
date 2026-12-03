import sys,json,urllib.request,zipfile,hashlib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
site=root/'.runtime/pymol-linux/extracted'
if '--install' in sys.argv:
 site.mkdir(parents=True,exist_ok=True)
 records=[]
 for package,version in [('pymol-open-source','3.2.0a0'),('numpy','2.2.6')]:
  meta=json.load(urllib.request.urlopen('https://pypi.org/pypi/'+package+'/'+version+'/json'))
  files=[f for f in meta['urls'] if 'cp310-cp310-manylinux' in f['filename'] and 'x86_64' in f['filename']]
  f=files[0];print('Downloading '+f['filename'],flush=True)
  raw=urllib.request.urlopen(f['url']).read()
  assert hashlib.sha256(raw).hexdigest()==f['digests']['sha256']
  wheel=site.parent/f['filename'];wheel.write_bytes(raw)
  with zipfile.ZipFile(wheel) as z:z.extractall(site)
  records.append({'package':package,'version':version,'url':f['url'],'sha256':f['digests']['sha256']})
 (site.parent/'provenance.json').write_text(json.dumps(records,indent=2))
else:
 sys.path.insert(0,str(site))
 import pymol2
 with pymol2.PyMOL() as p:print(json.dumps({'version':p.cmd.get_version()}))
