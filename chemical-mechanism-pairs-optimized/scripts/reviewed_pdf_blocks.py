#!/usr/bin/env python3
"""Apply explicit source-bound PDF row/lane recovery plans; never infer chemical identity.

Input is a reviewed extraction plan, not an extraction cache. Reads PDF afresh with
Poppler. Row spans use the fresh view's page-local physical line numbering. A split
column must be recorded explicitly, and every recovered atom preserves its literal
source text and locator. Literal source typos cannot be repaired by this helper.
"""
from __future__ import annotations
import argparse,hashlib,json,math,pathlib,re,subprocess,tempfile
from typing import Any
import coordinate_parser

VERSION='1.0.1'

def recover_plan(plan: dict[str,Any], *, page_texts=None):
    source=pathlib.Path(plan['source'])
    digest=hashlib.sha256(source.read_bytes()).hexdigest()
    if digest != plan['source_sha256']:raise ValueError('source_sha256_mismatch')
    if not plan.get('review_evidence'):raise ValueError('missing_review_evidence')
    if plan.get('source_unit','angstrom') != 'angstrom':
        raise ValueError('unsupported_plan_unit: convert by reviewed unit workflow first')
    variant=plan.get('extraction_view','layout')
    if variant not in {'layout','raw'}:raise ValueError('invalid_extraction_view')
    if page_texts is None:
        p=subprocess.run(['pdftotext','-'+variant,str(source),'-'],capture_output=True,text=True,check=True)
        page_texts=p.stdout.split('\f')
    result=[];locators=[];literals=[];joins=[];seen=set()
    for span in plan['row_spans']:
        page=span['physical_page']; start,end=span['line_start'],span['line_end']
        if not isinstance(page,int) or page<1 or page>len(page_texts):raise ValueError('invalid_page')
        lines=page_texts[page-1].splitlines()
        if start<1 or end<start or end>len(lines):raise ValueError('invalid_line_span')
        cs,ce=span.get('character_start',0),span.get('character_end')
        if cs<0 or (ce is not None and ce<=cs):raise ValueError('invalid_lane_span')
        selected=[]
        for line_number in range(start,end+1):
            full_line=lines[line_number-1]
            # A valid-looking shortened float is still a changed source value.
            # Explicit lane cuts may only occur at whitespace boundaries.
            for boundary in (cs,ce):
                if boundary is not None and 0<boundary<len(full_line) and not full_line[boundary-1].isspace() and not full_line[boundary].isspace():
                    raise ValueError(f'lane_boundary_splits_source_token: page{page} line{line_number}')
            selected.append((line_number,full_line[cs:ce]))
        i=0
        while i<len(selected):
            ln,literal=selected[i];key=(page,ln,cs,ce)
            if key in seen:raise ValueError('duplicate_source_locator')
            seen.add(key)
            text=literal; joined=None
            join=next((j for j in plan.get('wrapped_row_joins',[]) if j['physical_page']==page and j['first_line']==ln),None)
            if join:
                if i+1>=len(selected) or selected[i+1][0]!=join['continuation_line']:raise ValueError('join_outside_row_span')
                if not join.get('visual_evidence'):raise ValueError('unreviewed_wrapped_join')
                jln,jtext=selected[i+1];jk=(page,jln,cs,ce)
                if jk in seen:raise ValueError('duplicate_source_locator')
                seen.add(jk);text=literal.strip()+' '+jtext.strip(); joined={'first_literal':literal,'continuation_literal':jtext,'physical_page':page,'lines':[ln,jln],'visual_evidence':join['visual_evidence']};i+=1
            parsed=coordinate_parser._rows(text)
            if len(parsed)!=1:raise ValueError(f'row_not_exactly_one_atom: page{page} line{ln}')
            r=parsed[0]
            # _rows finds atom substrings; any surrounding nonblank tokens must
            # be rejected, to prevent pulling one tuple from an unreviewed table.
            if text[:r['start']].strip() or text[r['end']:].strip():raise ValueError('extra_noncoordinate_tokens')
            symbol=r.get('symbol') or r.get('element');xyz=r.get('coordinates') or r.get('xyz')
            if symbol is None:
                # Keep parser's internal row schema deterministic and inspect it.
                symbol=r['symbol']
            if xyz is None:xyz=[r['x'],r['y'],r['z']]
            if not all(math.isfinite(x) for x in xyz):raise ValueError('nonfinite_row')
            result.append((symbol,list(xyz)));locators.append({'source':str(source),'source_sha256':digest,'physical_page':page,'chunk_line':ln,'character_start':cs,'character_end':ce,'column':span.get('column'),'extraction_view':variant,'joined_lines':joined['lines'] if joined else None});literals.append(text)
            if joined:joins.append(joined)
            i+=1
    if not result:raise ValueError('empty_plan')
    if plan.get('expected_atom_count') is not None and len(result)!=plan['expected_atom_count']:raise ValueError('expected_atom_count_mismatch')
    symbols=[s for s,c in result];coordinates=[c for s,c in result]
    geometry=coordinate_parser._geometry_hash(symbols,coordinates)
    return {'schema':'reviewed_pdf_block_recovery_v1','helper_version':VERSION,'source':str(source),'source_sha256':digest,'label':plan['label'],'symbols':symbols,'coordinates_angstrom':coordinates,'raw_rows':literals,'locators':locators,'atom_count':len(result),'geometry_sha256':geometry,'source_unit':'angstrom','unit_assignment':plan.get('unit_assignment','assumed_angstrom'),'extraction_view':variant,'review_evidence':plan['review_evidence'],'wrapped_row_evidence':joins,'chemical_identity_verdict':plan.get('chemical_identity_verdict','not_reviewed'),'production_ready':False,'original_plan':plan}

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('request');ap.add_argument('--output',required=True);a=ap.parse_args()
    request=json.loads(pathlib.Path(a.request).read_text());plans=request.get('plans',[request]);out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=True)
    records=[]
    for i,p in enumerate(plans):
        try:r=recover_plan(p);json.dump(r,open(out/f'block_{i:04d}.json','w'),ensure_ascii=False,indent=2);records.append({'plan_index':i,'label':p['label'],'status':'recovered_unreviewed_chemical_identity','record':str(out/f'block_{i:04d}.json'),'geometry_sha256':r['geometry_sha256'],'atom_count':r['atom_count']})
        except Exception as e:records.append({'plan_index':i,'label':p.get('label'),'status':'held','error':str(e)})
    json.dump({'schema':'reviewed_pdf_block_batch_v1','records':records},open(out/'report.json','w'),ensure_ascii=False,indent=2)
    print(json.dumps({'requested':len(plans),'recovered':sum(r['status'].startswith('recovered') for r in records),'held':sum(r['status']=='held' for r in records)}))
if __name__=='__main__':main()
