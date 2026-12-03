"""Probe installed local validation tools; optionally validate one scoped structure."""
import argparse
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from ampdock.analysis.validation import probe_capabilities,validate_structure
from ampdock.analysis.benchmark import new_report_dir,write_json

def main():
    if hasattr(sys.stdout,'reconfigure'):sys.stdout.reconfigure(encoding='utf-8')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--no-wsl',action='store_true',help='Skip the bounded WSL environment probe')
    parser.add_argument('--input',help='Scoped project-relative PDB input for optional validation')
    parser.add_argument('--tool',default='auto',choices=['auto','phenix.molprobity','oneline-analysis','clashscore','mp_geometry','pdbfixer','reduce'])
    parser.add_argument('--timeout',type=int,default=60)
    args=parser.parse_args()
    try:
        if args.input:result=validate_structure(args.root,args.input,args.tool,args.timeout)
        else:
            result=probe_capabilities(include_wsl=not args.no_wsl,root=args.root)
            folder,identifier=new_report_dir(args.root,'structure_validation','capabilities')
            result['probe_id']=identifier;result['report_file']=(folder/'report.json').relative_to(args.root.resolve()).as_posix()
            write_json(folder/'report.json',result)
    except (ValueError,OSError) as exc:parser.exit(2,str(exc)+'\n')
    print(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False))
    return 1 if result.get('status')=='FAILED' else 0

if __name__=='__main__':raise SystemExit(main())
