"""Command-line entry point for P0-P3; real execution is deliberately gated."""
import argparse
import json
import sys
from pathlib import Path
from .utils.core import audit, initialize, require_project, settings, read_csv, uid, write_new
from .utils.environment import inspect

def parser():
    p=argparse.ArgumentParser(prog="ampdock",description="AMP registry and review-first docking planner (P0-P3)")
    p.add_argument("--project-root",default=".",help="Initialized project root; defaults to working directory")
    subs=p.add_subparsers(dest="command",required=True)
    q=subs.add_parser("engines",help="检查本机引擎或运行官方验证示例（正式研究仍暂停）"); es=q.add_subparsers(dest="engine_action",required=True)
    es.add_parser("status")
    q=es.add_parser("test"); q.add_argument("--example",choices=["2ptc","3hfl_fv"],required=True)
    q=subs.add_parser("init"); q.add_argument("--project-root",dest="init_root",required=True)
    subs.add_parser("doctor")
    q=subs.add_parser("ui",help="打开本地中文可视化工作台"); q.add_argument("--port",type=int,default=8766); q.add_argument("--open",action="store_true",dest="open_browser")
    q=subs.add_parser("ingest"); q.add_argument("--input",required=True); q.add_argument("--recursive",action="store_true")
    q=subs.add_parser("sequence-qc"); q.add_argument("--config")
    q=subs.add_parser("campaign",help="全量科研任务、准备依赖和真实运行状态"); q.add_argument("operation",choices=["status","standardize","prepare"])
    q=subs.add_parser("annotate"); q.add_argument("--candidate-id",required=True); q.add_argument("--annotation",required=True); q.add_argument("--reviewer",required=True); q.add_argument("--reason",required=True); q.add_argument("--verified",action="store_true"); q.add_argument("--route")
    q=subs.add_parser("targets"); sub=q.add_subparsers(dest="action",required=True)
    q=sub.add_parser("validate"); q.add_argument("--manifest",required=True)
    q=subs.add_parser("structures"); sub=q.add_subparsers(dest="action",required=True)
    q=sub.add_parser("search"); q.add_argument("--targets"); q.add_argument("--config")
    q=sub.add_parser("download"); q.add_argument("--candidate-list",required=True)
    q=sub.add_parser("qc"); q.add_argument("--input",default="data/structures/downloaded")
    q=sub.add_parser("standardize",help="按实体诊断、复用派生结构并生成组合处理清单，不替代科学准入"); q.add_argument("--manifest",required=True); q.add_argument("--repair",action="store_true",help="对适用的完整单链蛋白尝试一次受约束几何修复")
    q=sub.add_parser("approve"); q.add_argument("--target-id",required=True); q.add_argument("--input",required=True); q.add_argument("--chains",required=True); q.add_argument("--reviewer",required=True); q.add_argument("--reason",required=True)
    q=subs.add_parser("plan"); q.add_argument("--dry-run",action="store_true",required=True); q.add_argument("--config")
    q=subs.add_parser("run"); q.add_argument("--plan",required=True); q.add_argument("--max-workers",type=int,default=1)
    q=subs.add_parser("resume"); q.add_argument("--run-id",required=True); q.add_argument("--dry-run",action="store_true",required=True)
    q=subs.add_parser("retry-failed"); q.add_argument("--run-id",required=True); q.add_argument("--dry-run",action="store_true",required=True)
    q=subs.add_parser("recover"); q.add_argument("--run-id",required=True); q.add_argument("--reason",required=True)
    q=subs.add_parser("status"); q.add_argument("--run-id")
    q=subs.add_parser("summarize"); q.add_argument("--run-id")
    return p

def main(argv=None):
    for stream in (sys.stdout,sys.stderr):
        if hasattr(stream,"reconfigure"): stream.reconfigure(encoding="utf-8")
    args=parser().parse_args(argv)
    try:
        if args.command=="init":
            root=initialize(args.init_root)
            result={"project_root":str(root),"status":"INITIALIZED"}
        else:
            root=require_project(args.project_root)
            def resolve(value):
                file=Path(value); return file if file.is_absolute() else root/file
            if args.command=="ui":
                from .web.server import serve
                serve(root,args.port,args.open_browser)
                return 0
            elif args.command=="engines":
                from .docking.engines.hex_windows import HexWindowsAdapter
                engine=HexWindowsAdapter(root)
                result=engine.check_installation() if args.engine_action=="status" else engine.run(engine.prepare_input({"mode":"VENDOR_EXAMPLE","example_id":args.example}))
            elif args.command=="doctor":
                result=inspect(root); write_new(root/"logs"/(uid("environment")+".json"),json.dumps(result,ensure_ascii=False,indent=2))
            elif args.command=="ingest":
                from .ingest.service import ingest
                result=ingest(root,resolve(args.input),args.recursive)
            elif args.command=="sequence-qc":
                from .sequence_qc.service import qc
                result=qc(root,settings(root,args.config))
            elif args.command=="campaign":
                from .batch.campaign_service import view,standardize_active,start_preparation
                result={"status":view,"standardize":standardize_active,"prepare":start_preparation}[args.operation](root)
            elif args.command=="annotate":
                from .sequence_qc.service import annotate
                result=annotate(root,args.candidate_id,args.annotation,args.reviewer,args.reason,args.verified,args.route)
            elif args.command=="targets":
                from .targets.registry import validate
                result=validate(root,resolve(args.manifest))
            elif args.command=="structures":
                from .structures.rcsb import RCSBClient,search_targets,download_candidates
                from .structures.review import qc_structures,approve
                if args.action=="search":
                    if args.targets:
                        from .targets.registry import validate
                        validate(root,resolve(args.targets))
                    result=search_targets(root,RCSBClient(root,settings(root,args.config)))
                elif args.action=="download": result=download_candidates(root,read_csv(resolve(args.candidate_list)))
                elif args.action=="qc": result=qc_structures(root,resolve(args.input))
                elif args.action=="standardize":
                    from .structures.standardize import process
                    result=process(root,resolve(args.manifest),args.repair)
                else: result=approve(root,args.target_id,resolve(args.input),args.chains,args.reviewer,args.reason)
            elif args.command in {"plan","resume","retry-failed"}:
                from .scheduler.planner import plan
                from .scheduler.state import StateStore
                selected=None
                if args.command!="plan":
                    store=StateStore(root)
                    if not (root/"runs"/args.run_id).is_dir(): raise ValueError("Unknown run ID")
                    selected=store.failed_tasks(args.run_id) if args.command=="retry-failed" else store.resumable_tasks(args.run_id)
                result=plan(root,settings(root,getattr(args,"config",None)),selected)
            elif args.command in {"status","recover"}:
                from .scheduler.state import StateStore
                store=StateStore(root)
                result=store.status(args.run_id) if args.command=="status" else {"recovered_to_review":store.recover(args.run_id,args.reason)}
            elif args.command=="summarize":
                from .reports.summary import summarize
                result=summarize(root,args.run_id)
            elif args.command=="run":
                raise ValueError("ENGINE_UNAVAILABLE: real docking is gated until P4 engine selection and explicit trial approval")
        audit(root,"command_complete",{"command":args.command,"status":"OK"})
        print(json.dumps(result,ensure_ascii=False,indent=2)); return 0
    except (ValueError,OSError,RuntimeError,KeyError) as error:
        print(json.dumps({"status":"ERROR","error":str(error)},ensure_ascii=False),file=sys.stderr)
        try:
            if 'root' in locals(): audit(root,"command_error",{"command":args.command,"error":str(error)})
        except OSError: pass
        return 2

if __name__=="__main__": raise SystemExit(main())
