import pathlib,sys,json,urllib.request,subprocess,os,hashlib
import haddock
ROOT=pathlib.Path(sys.argv[1]);OUT=ROOT/'results/haddock_install_20261030';EX=OUT/'official_example';EX.mkdir(exist_ok=True)
commit='815fcc14100896e35d1795058465cb547f37a8c5'
api='https://api.github.com/repos/haddocking/haddock3/contents/examples/docking-protein-protein/data?ref='+commit
entries=json.load(urllib.request.urlopen(api,timeout=60));manifest=[]
for item in entries:
 if item['type']=='file' and (item['name'].endswith('.pdb') or item['name'].endswith('.tbl')):
  raw=urllib.request.urlopen(item['download_url'],timeout=60).read();(EX/item['name']).write_bytes(raw);manifest.append({'name':item['name'],'url':item['download_url'],'sha256':hashlib.sha256(raw).hexdigest()})
(EX/'sources.json').write_text(json.dumps(manifest,indent=2));print(json.dumps(manifest),flush=True)
base=pathlib.Path(haddock.__file__).parent
for parent in [base,base.parent/'haddock.libs',base.parent.parent.parent/'bin']:
 for f in parent.rglob('*cns*'):
  if f.is_file():print('CNS FILE',f,oct(f.stat().st_mode),flush=True)
print('global',[(x,str(getattr(haddock,x))) for x in dir(haddock) if 'cns' in x.lower()])
