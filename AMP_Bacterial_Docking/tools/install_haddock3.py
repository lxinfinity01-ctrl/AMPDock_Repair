import hashlib,json,pathlib,subprocess,sys,urllib.request,time
ROOT=pathlib.Path(sys.argv[1]); OUT=ROOT/'results/haddock_install_20261030';OUT.mkdir(parents=True,exist_ok=True)
VERSION='2026.10.1';ENV=pathlib.Path('/home/ampdock/.venvs/amp-haddock3-'+VERSION)
def save(x): (OUT/'installation.json').write_text(json.dumps(x,indent=2))
def command(args):
 print('RUN',args,flush=True)
 with (OUT/'install.log').open('ab') as log: subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
record={'version':VERSION,'status':'INSTALLING','environment':str(ENV),'started_at':time.time(),'use':'nonprofit research'};save(record)
try:
 meta=json.load(urllib.request.urlopen('https://pypi.org/pypi/haddock3/'+VERSION+'/json',timeout=60));entry=next(x for x in meta['urls'] if x['packagetype']=='sdist')
 archive=OUT/entry['filename']
 if not archive.exists(): archive.write_bytes(urllib.request.urlopen(entry['url'],timeout=120).read())
 checksum=hashlib.sha256(archive.read_bytes()).hexdigest()
 if checksum!=entry['digests']['sha256'] or checksum!='2edf1f7efef5d9d76217f0c378c14781461a5f729c56ad4b91b1926f0d15421c':raise ValueError('Archive hash mismatch')
 record.update(source_url=entry['url'],source_sha256=checksum);save(record)
 if not (ENV/'bin/python').exists():command(['/usr/bin/python3','-m','venv',str(ENV)])
 command([str(ENV/'bin/python'),'-m','pip','install',str(archive)])
 freeze=subprocess.check_output([str(ENV/'bin/python'),'-m','pip','freeze'],text=True);(OUT/'requirements.lock.txt').write_text(freeze)
 record.update(status='INSTALLED_NOT_VERIFIED',ended_at=time.time());save(record)
 print(json.dumps(record),flush=True)
except Exception as e:
 record.update(status='FAIL',error=str(e));save(record);raise
