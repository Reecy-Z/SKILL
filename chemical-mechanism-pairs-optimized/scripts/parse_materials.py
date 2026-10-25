#!/usr/bin/env python3
"""Cold-start, source-preserving chemistry-material extraction CLI.

This command never reads a previous geometry catalog or writes to a pair LMDB.
Its own hash cache can be disabled. All generated records require source review.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import Counter, defaultdict
from datetime import datetime, timezone
import fcntl
import hashlib
import inspect
from workflow_cache import ContentCache
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import stat
import sys
import tarfile
import tempfile
import time
import zipfile

from material_readers import read_material
from coordinate_parser import parse_chunks, PARSER_VERSION
from batch_resources import auto_worker_count, resource_snapshot

VERSION = "1.2"
ROOT = Path(__file__).resolve().parent
MAX_MEMBER_BYTES = 128 * 1024 * 1024
MAX_MEMBERS = 10000
ARCHIVE_SUFFIXES = (".zip", ".tar", ".tar.gz", ".tar.bz2", ".tar.xz", ".tgz", ".tbz2", ".txz")
SKIP_DIRECTORIES = {".git", "__pycache__", ".venv", "node_modules"}


def stamp(): return datetime.now(timezone.utc).isoformat()
def digest(value): return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()
def file_hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for piece in iter(lambda: handle.read(1024*1024), b""): h.update(piece)
    return h.hexdigest()


def save(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(prefix=".parse-write-", dir=path.parent)
    try:
        with os.fdopen(fd,"w",encoding="utf-8") as handle:
            json.dump(value,handle,ensure_ascii=False,indent=2,allow_nan=False); handle.write("\n")
        os.replace(name,path)
    finally:
        if os.path.exists(name): os.unlink(name)


def is_archive(path): return str(path).lower().endswith(ARCHIVE_SUFFIXES)
def safe_member(name):
    path=PurePosixPath(name.replace("\\","/"))
    return bool(name) and not path.is_absolute() and ".." not in path.parts and not (path.parts and ":" in path.parts[0])


def discover(inputs, recursive, scratch, archive_budget):
    materials, jobs, issues, seen = [], [], [], set()
    counter = 0
    expanded = 0
    def register(path, identity, *, source_path, members=(), chain=(), paper_hint=None, depth=0):
        nonlocal counter, expanded
        if identity in seen: return
        seen.add(identity)
        material_id="M_"+hashlib.sha256(identity.encode()).hexdigest()[:20]
        record={"material_id":material_id,"source":identity,"source_path":str(source_path),
                "member_chain":list(members),"archive_chain":list(chain),"format":Path(identity).suffix.lower(),
                "paper_hint":paper_hint,"source_size_bytes":path.stat().st_size,"source_sha256":file_hash(path)}
        materials.append(record)
        if not is_archive(path):
            jobs.append({"path":str(path),"material":record}); return
        record["container"]=True; record["status"]="archive_inventory"
        if depth>=3:
            issues.append({"material_id":material_id,"code":"archive_depth_limit","message":"Nested archive depth exceeds 3; container retained for review."}); return
        try:
            if zipfile.is_zipfile(path):
                archive=zipfile.ZipFile(path)
                entries=archive.infolist()
                items=((i.filename,i.file_size,i.is_dir(),stat.S_ISLNK(i.external_attr>>16), lambda i=i:archive.open(i)) for i in entries)
            else:
                archive=tarfile.open(path,"r:*")
                entries=archive.getmembers()
                items=((i.name,i.size,i.isdir(),not (i.isfile() or i.isdir()),lambda i=i:archive.extractfile(i)) for i in entries)
            with archive:
                if len(entries)>MAX_MEMBERS:
                    issues.append({"material_id":material_id,"code":"archive_member_limit","message":"Archive exceeds 10000-member limit; no expansion."}); return
                for name,size,isdir,unsafe,opener in items:
                    if isdir: continue
                    member_id=identity+"::"+name
                    if unsafe or not safe_member(name):
                        issues.append({"material_id":material_id,"member":name,"code":"unsafe_archive_member","message":"Links, special files and escaping paths are not extracted."}); continue
                    if size>MAX_MEMBER_BYTES or expanded+size>archive_budget:
                        issues.append({"material_id":material_id,"member":name,"code":"archive_size_limit","message":"Member or total archive expansion budget exceeded.","declared_size":size}); continue
                    counter+=1
                    destination=scratch/str(counter)/PurePosixPath(name).name
                    destination.parent.mkdir(parents=True)
                    actual=0
                    with opener() as incoming, destination.open("wb") as outgoing:
                        while True:
                            piece=incoming.read(1024*1024)
                            if not piece: break
                            actual+=len(piece)
                            if actual>MAX_MEMBER_BYTES or expanded+actual>archive_budget:
                                raise ValueError("Archive expansion exceeded actual byte limit")
                            outgoing.write(piece)
                    expanded+=actual
                    register(destination,member_id,source_path=source_path,members=(*members,name),
                             chain=(*chain,{"source":identity,"source_sha256":record["source_sha256"]}),paper_hint=paper_hint,depth=depth+1)
        except (OSError,ValueError,tarfile.TarError,zipfile.BadZipFile,RuntimeError) as exc:
            record["status"]="archive_failed"
            issues.append({"material_id":material_id,"code":"archive_read_failed","message":str(exc)})
    for supplied in inputs:
        path=Path(supplied).expanduser().absolute()
        if path.is_symlink():
            issues.append({"source":str(path),"code":"input_symlink_skipped","message":"Supply the intended regular source explicitly."}); continue
        if not path.exists():
            issues.append({"source":str(path),"code":"input_missing","message":"Input does not exist."}); continue
        if path.is_file():
            register(path,str(path),source_path=path,paper_hint=path.parent.name); continue
        if path.is_dir():
            if recursive:
                discovered=[]
                for base,names,files in os.walk(path,followlinks=False):
                    names[:]=sorted(n for n in names if n not in SKIP_DIRECTORIES and not (Path(base)/n).is_symlink())
                    discovered.extend(Path(base)/n for n in sorted(files))
            else: discovered=sorted(p for p in path.iterdir() if p.is_file())
            for child in discovered:
                if child.is_symlink():
                    issues.append({"source":str(child),"code":"input_symlink_skipped","message":"Source link was not followed."}); continue
                rel=child.relative_to(path)
                hint=rel.parts[0] if len(rel.parts)>1 else path.name
                register(child,str(child),source_path=child,paper_hint=hint)
        else: issues.append({"source":str(path),"code":"input_not_regular","message":"Input is not a regular file or directory."})
    return materials,jobs,issues


def extract_job(job, options):
    for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        os.environ[name]="1"
    material=job["material"]
    start=time.monotonic()
    read=read_material(job["path"],timeout_s=options["timeout_s"],ocr=options["ocr"])
    # Locators refer to immutable supplied material, not deleted conversion paths.
    for chunk in read["chunks"]:
        chunk["locator"]["source_path"]=material["source_path"]
        chunk["locator"]["source"]=material["source"]
        if material["member_chain"]: chunk["locator"]["member_chain"]=material["member_chain"]
    read["metadata"]["source_path"]=material["source_path"]
    try:
        parsed=parse_chunks(read["chunks"],source_name=material["source"],
                            default_charge=options["default_charge"],default_multiplicity=options["default_multiplicity"])
    except (ValueError,OverflowError,IndexError,TypeError) as exc:
        parsed={"structures":[],"issues":[{"code":"coordinate_parse_failed","message":str(exc),"error_type":type(exc).__name__}]}
    issues=read["issues"]+parsed["issues"]
    if not parsed["structures"] and read["chunks"]:
        issues.append({"code":"no_cartesian_blocks","message":"Material contains text/evidence but no recognized Cartesian block. No geometry invented."})
    elif not read["chunks"] and not issues:
        issues.append({"code":"empty_material","message":"No extracted text or Cartesian blocks."})
    return {"material_id":material["material_id"],"source_sha256":material["source_sha256"],
            "chunks":read["chunks"],"metadata":read["metadata"],"structures":parsed["structures"],
            "issues":issues,"elapsed_seconds":round(time.monotonic()-start,4)}


def _optional_int(value):
    return None if value.lower() in ("none","null","unassigned") else int(value)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("inputs",nargs="+",help="Raw files/directories/ZIP/TAR; no previous structure database required")
    parser.add_argument("--output",required=True)
    parser.add_argument("--recursive",action="store_true",help="Include nested directory contents")
    parser.add_argument("--workers",type=int,default=0,help="0: use actual CPU/RAM limits; independent readers use one thread")
    parser.add_argument("--ocr",action="store_true",help="Try installed OCR on image-only pages; every OCR geometry remains in review")
    parser.add_argument("--timeout-s",type=float,default=120)
    parser.add_argument("--default-charge",type=_optional_int,default=None,help="Explicit collection policy, e.g. 0; default unassigned")
    parser.add_argument("--default-multiplicity",type=_optional_int,default=None,help="Explicit collection policy, e.g. 1; default unassigned")
    parser.add_argument("--cache-directory", help="Owned shared unreviewed-extraction cache; no prior catalog import")
    parser.add_argument("--resume",action=argparse.BooleanOptionalAction,default=True)
    parser.add_argument("--max-archive-bytes",type=int,default=512*1024*1024)
    args=parser.parse_args(argv)
    if args.workers<0 or not 0<args.timeout_s<=3600 or args.max_archive_bytes<1:
        parser.error("workers must be >=0; timeout must be (0,3600]; archive budget must be positive")
    if args.default_multiplicity is not None and args.default_multiplicity<1: parser.error("multiplicity must be positive or none")
    out=Path(args.output).expanduser().absolute()
    if out.is_symlink(): parser.error("Output cannot be a symlink")
    for supplied in args.inputs:
        raw=Path(supplied).expanduser().resolve()
        if raw.is_dir() and (out.resolve()==raw or raw in out.resolve().parents):
            parser.error("Choose an output outside supplied source directories")
        if raw.is_file() and out.resolve()==raw: parser.error("Output cannot overwrite a source")
    if (out/"pairs.lmdb").exists(): parser.error("A pair release cannot be used as raw-extraction output")
    if (out/"index.json").exists():
        old=json.loads((out/"index.json").read_text())
        if old.get("review_status")!="unreviewed_extraction": parser.error("Refusing to overwrite a reviewed source index")
    out.mkdir(parents=True,exist_ok=True)
    with (out/".parse.lock").open("a") as lock:
        try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError: parser.error("Another parser is using this output")
        options={"ocr":args.ocr,"timeout_s":args.timeout_s,"default_charge":args.default_charge,"default_multiplicity":args.default_multiplicity}
        code_hashes={name:file_hash(ROOT/name) for name in ("parse_materials.py","material_readers.py","coordinate_parser.py")}
        tool_paths={tool:shutil.which(tool) for tool in ("pdftotext","pdftoppm","tesseract","libreoffice","antiword")}
        tools={name:{"path":path,"size":Path(path).stat().st_size if path else None,"mtime_ns":Path(path).stat().st_mtime_ns if path else None} for name,path in tool_paths.items()}
        shared_cache=ContentCache(args.cache_directory) if args.cache_directory else None
        semantic_code={"extract_job":digest(inspect.getsource(extract_job)),
                       **{name:code_hashes[name] for name in ("material_readers.py","coordinate_parser.py")}}
        tool_binaries={name:(file_hash(path) if path else None) for name,path in
                       {**tool_paths,"pdfinfo":shutil.which("pdfinfo")}.items()}
        started=stamp(); results={}; cache_hits=0
        with tempfile.TemporaryDirectory(prefix="chemical_materials_") as temporary:
            materials,jobs,issues=discover(args.inputs,args.recursive,Path(temporary),args.max_archive_bytes)
            todo=[]
            for job in jobs:
                request={"material":job["material"]["source"],"source_sha256":job["material"]["source_sha256"],"code":semantic_code,"tools":tool_binaries,"options":options,"python":sys.version}
                job["shared_request"]=request
                key=digest(request)
                job["cache_key"]=key
                cache=out/"cache"/(key+".json")
                if args.resume and shared_cache:
                    cached=shared_cache.read("extraction",request)
                    if cached is not None:
                        if cached["material_id"] != job["material"]["material_id"] or cached["source_sha256"] != job["material"]["source_sha256"]:
                            raise ValueError("Shared extraction source occurrence mismatch")
                        results[job["material"]["material_id"]]=cached; cache_hits+=1; continue
                if args.resume and cache.is_file():
                    try:
                        cached=json.loads(cache.read_text())
                        if cached["cache_key"]==key and cached["source_sha256"]==job["material"]["source_sha256"]:
                            results[job["material"]["material_id"]]=cached; cache_hits+=1; continue
                    except (ValueError,KeyError,OSError): pass
                todo.append(job)
            safe_workers=auto_worker_count(len(todo),threads=1) if todo else 0
            workers=min(args.workers,safe_workers) if args.workers else safe_workers
            print(f"Inventoried {len(materials)} materials; reading {len(todo)}, cache {cache_hits}, workers {workers}.",flush=True)
            if todo:
                with ProcessPoolExecutor(max_workers=workers) as pool:
                    pending={pool.submit(extract_job,job,options):job for job in todo}
                    for count,future in enumerate(as_completed(pending),1):
                        job=pending[future]
                        try: result=future.result()
                        except Exception as exc:
                            result={"material_id":job["material"]["material_id"],"source_sha256":job["material"]["source_sha256"],"chunks":[],"metadata":{},"structures":[],"issues":[{"code":"reader_worker_failed","message":str(exc),"error_type":type(exc).__name__}]}
                        result["cache_key"]=job["cache_key"]
                        results[result["material_id"]]=result
                        save(out/"cache"/(result["cache_key"]+".json"),result)
                        if shared_cache and not any(i.get("code") in {"reader_worker_failed","coordinate_parse_failed"} for i in result["issues"]):
                            with shared_cache.lock("extraction",job["shared_request"]):
                                if shared_cache.read("extraction",job["shared_request"]) is None:
                                    shared_cache.write("extraction",job["shared_request"],result)
                        print(f"Read {count}/{len(todo)}: {Path(job['material']['source']).name}; {len(result['structures'])} coordinate candidates.",flush=True)
            # All converter workers are joined before archive-owned scratch cleanup.
        for material in materials:
            if not material.get("member_chain") and file_hash(material["source_path"]) != material["source_sha256"]:
                raise ValueError("Raw material changed during extraction: "+material["source_path"])
        structures=[]; review_tasks=[]; papers=defaultdict(lambda:{"source_audit":[],"structures":[]})
        for material in materials:
            result=results.get(material["material_id"])
            if result is None: continue
            material["reader_metadata"]=result["metadata"]
            material["coordinate_candidates"]=len(result["structures"])
            material["text_chunks"]=len(result["chunks"])
            material["status"]="coordinate_candidates" if result["structures"] else "evidence_only" if result["chunks"] else "needs_review"
            material["text_file"]="texts/"+material["material_id"]+".json"
            save(out/material["text_file"],{"source":material["source"],"source_sha256":material["source_sha256"],"chunks":result["chunks"],"metadata":result["metadata"]})
            issues.extend({**issue,"material_id":material["material_id"],"source":material["source"]} for issue in result["issues"])
            paper_id=material["paper_hint"] or "unassigned"
            papers[paper_id]["source_audit"].append({"source":material["source"],"source_sha256":material["source_sha256"],"material_id":material["material_id"],"archive_chain":material["archive_chain"]})
            for seq,s in enumerate(result["structures"],1):
                s=dict(s); sid=material["material_id"]+f":S{seq:05d}"
                s.update({"structure_id":sid,"material_id":material["material_id"],"source":material["source"],"source_name":material["source"],"source_sha256":material["source_sha256"],"paper_id":paper_id,"paper_association":"directory_hint_unreviewed","review_status":"unreviewed_extraction"})
                s["output_file"]=None
                target_xyz=out/"xyz"/(sid.replace(":","_")+".xyz")
                if s["coordinates_angstrom"] is not None:
                    s["output_file"]="xyz/"+sid.replace(":","_")+".xyz"
                    xyz=out/s["output_file"]; xyz.parent.mkdir(exist_ok=True)
                    xyz.write_text(str(s["atom_count"])+"\n"+s["label"].replace("\n"," ")+f" | {sid} | units=angstrom | unreviewed raw extraction\n"+"".join(sym+" "+" ".join(f"{v:.12f}" for v in row)+"\n" for sym,row in zip(s["symbols"],s["coordinates_angstrom"])))
                elif target_xyz.exists():
                    if target_xyz.is_symlink():raise ValueError("Refusing a linked generated XYZ")
                    target_xyz.unlink()
                structures.append(s)
                for flag in s["quality_flags"]:
                    if flag in {"atom_count_mismatch","severe_atom_overlap","electron_spin_parity_conflict","missing_structure_label","end_of_stream_completeness_unverified","unknown_coordinate_unit","unsupported_coordinate_unit","conflicting_coordinate_units","nonfinite_normalized_coordinates","charge_unassigned","multiplicity_unassigned","ambiguous_formula_charge_scope","conflicting_charge_annotations","conflicting_multiplicity_annotations"}:
                        issues.append({"source":s["source"],"material_id":s["material_id"],"structure_id":sid,"code":flag,"message":"Coordinate/state extraction requires source review.","locators":s["locators"]})
                review_tasks.append({"structure_id":sid,"source":s["source"],"locators":s["locators"],"header_locators":s["header_locators"],"quality_flags":s["quality_flags"],"extraction_status":s["status"],
                                     "required_checks":["complete_source_block_and_units","source_Lewis_identity_and_explicit_H","molecular_charge_and_multiplicity_scope","structure_specific_OSS_evidence","actual_reaction_edges_and_components"],"review_status":"pending"})
                papers[paper_id]["structures"].append({"sequence":len(papers[paper_id]["structures"])+1,"original_label":s["label"],"role":"UNASSIGNED","atom_count":s["atom_count"],"output_file":s["output_file"],"source_name":s["source"],"source_sha256":s["source_sha256"],"source_parent_id":sid,"source_locator":s["locators"],"geometry_sha256":s["geometry_sha256"],"coordinate_validation":{"extraction_status":s["status"],"source_structure_review":"not_reviewed","completeness":s["completeness"],"flags":s["quality_flags"]},"total_charge":s["state"]["total_charge"],"multiplicity":s["state"]["multiplicity"],"charge_assignment":s["state"]["charge_assignment"],"multiplicity_assignment":s["state"]["multiplicity_assignment"],"state_evidence":s["state"]["evidence"],"review_status":"unreviewed_extraction","endpoint_status":"not_reviewed","endpoint_review_required":True})
                papers[paper_id]["structures"][-1]["state_charge_annotations"]=s["state"].get("charge_annotations",[])
                review_tasks[-1]["state_charge_annotations"]=s["state"].get("charge_annotations",[])
        index={"schema":"raw-material-extraction-v1","review_status":"unreviewed_extraction","production_ready":False,"requires_prior_structure_database":False,
               "papers":[{"paper_id":pid,"title":None,"DOI":None,"year":None,**p} for pid,p in papers.items()]}
        summary={"version":VERSION,"parser_version":PARSER_VERSION,"started_utc":started,"completed_utc":stamp(),"requires_prior_structure_database":False,
                 "input_paths":args.inputs,"material_count":len(materials),"container_count":sum(bool(m.get("container")) for m in materials),"coordinate_candidate_count":len(structures),
                 "extraction_status_counts":dict(Counter(s["status"] for s in structures)),"issue_counts":dict(Counter(i["code"] for i in issues)),
                 "source_review_pending":len(structures),"accepted_reaction_pairs":0,"default_policy":options,"cache_hits":cache_hits,"workers":workers,
                 "resource_snapshot":resource_snapshot(threads=1),"code_hashes":code_hashes,"tools":tools,"scratch_cleanup":"joined_workers_then_temporary_archive_and_converter_cleanup"}
        save(out/"materials.json",{"schema":"raw-material-inventory-v1","materials":materials})
        save(out/"extraction_issues.json",{"issues":issues})
        save(out/"review_tasks.json",{"tasks":review_tasks})
        save(out/"index.json",index); save(out/"summary.json",summary)
        fd,tempname=tempfile.mkstemp(prefix=".structures-",dir=out)
        with os.fdopen(fd,"w",encoding="utf-8") as handle:
            for s in structures: handle.write(json.dumps(s,ensure_ascii=False,allow_nan=False)+"\n")
        os.replace(tempname,out/"structures.jsonl")
        print(json.dumps({"materials":len(materials),"structures":len(structures),"issues":summary["issue_counts"],"output":str(out),"all_source_reviews":"pending"},ensure_ascii=False),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
