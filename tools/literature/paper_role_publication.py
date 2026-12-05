"""Publish a source-reviewed family against a frozen catalog commit."""
import os
import html
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from ascat_catalog import checksums, verify_sums
from catalog_markdown_tables import MARKER, render_papers, render_plan


def require(ok,message):
    if not ok:raise ValueError(message)


def add_paper_rows(markdown, name, roles):
    sections=re.split(r"(?m)(?=^## P\d{3}:)",markdown)
    seen=set()
    for i,section in enumerate(sections):
        pid=section[3:7]
        if pid not in roles:continue
        r=roles[pid]
        row=f'| {name} | {r["use_summary"]} | {r["primary"]["section"]} |'
        section,count=re.subn(r"(?m)^\| "+re.escape(name)+r" \|[^\r\n]*",lambda _:row,section)
        if count==0:
            anchor=re.search(r"(?m)^\| --- \| --- \| --- \|\r?$",section)
            require(anchor is not None,"Missing table: "+pid)
            section=section[:anchor.end()]+"\n"+row+section[anchor.end():]
        require(count<=1,"Duplicate tool row: "+pid)
        seen.add(pid)
        sections[i]=section
    require(seen==roles.keys(),"Missing paper sections")
    return "".join(sections)


def publish_review_views(before, meta, papers, tools, summary, groups, previous_name, notice, guide_label=None):
    """Refresh paper and tool views. A shared prior name can split into multiple reviewed tools."""
    title, counts, detail, action, guide, notice_id, preceding_id = notice
    markdown_label = guide_label or "Command and comparison results"
    browser_label = html.escape(guide_label or "Command and study roles")
    header = f"# {title}\n\n{counts}.\n\n{detail}\n\n**Warnings and required actions**\n\n{action}\n\n[{markdown_label}](../../{guide})\n\n---\n\n"
    changed = {}
    canonical_tables = MARKER.encode() in before[meta[5]]
    for name in meta[3:7]:
        body = before[name].decode()
        if canonical_tables and name == meta[5]:
            body = render_papers(body, papers)
        elif canonical_tables and name == meta[6]:
            body = render_plan(body, tools, papers)
        elif name == meta[5]:
            sections = re.split(r"(?m)(?=^## P\d{3}:)", body)
            for tool, roles in groups:
                if previous_name is not None and tool["name"] != previous_name:
                    for i, section in enumerate(sections):
                        if section[3:7] in roles:
                            sections[i], n = re.subn(r"(?m)^\| "+re.escape(previous_name)+r" \|", "| "+tool["name"]+" |", section)
                            require(n == 1, "Missing prior paper row in "+section[3:7])
            body = "".join(sections)
            for tool, roles in groups:
                body = add_paper_rows(body, tool["name"], roles)
        elif name == meta[6]:
            replacements = {}
            for t, roles in groups:
                old_name = previous_name or t["name"]
                replacements.setdefault(old_name, []).append(f'| {t["name"]} | {len(roles)} | {t["implementation_status"]} | {t["implementation_scope"]} |')
            for old_name, rows in replacements.items():
                body, n = re.subn(r"(?m)^\| "+re.escape(old_name)+r" \|[^\r\n]*", lambda _:"\n".join(rows), body)
                if n==0 and previous_name is None:
                    table_header=r"(?m)^(\| Tool \| Papers \| Current implementation \| Scope and remaining work \|\r?\n\| --- \| ---: \| --- \| --- \|)\r?$"
                    body,n=re.subn(table_header,lambda m:m[1]+"\n"+"\n".join(rows),body)
                require(n == 1, "Missing or ambiguous implementation-plan row for "+old_name)
        changed[name] = (header+body).encode()
    link = "https://github.com/robbyjo/OmicsMatic/blob/main/docs/"+guide
    aside = (f'<aside id="{notice_id}" class="azimuth-current-notice"><h2>{html.escape(title)}</h2><p>{html.escape(counts)}</p>'
             f'<p>{html.escape(detail)}</p><div data-current-actions class="azimuth-current-actions"><strong>Warnings and required actions</strong>'
             f'<p>{html.escape(action)}</p></div><a href="{link}">{browser_label}</a></aside>')
    for name in meta[8:]:
        page = before[name].decode()
        if name == meta[8]:
            payload = json.dumps(dict(papers=papers,tools=tools,summary=summary),ensure_ascii=False).replace("<","\\u003c")
            page, n = re.subn(r'(<script id="review-data" type="application/json">).*?(</script>)', lambda m:m[1]+payload+m[2], page, count=1, flags=re.S)
            require(n == 1, "Missing embedded browser catalog")
            page, n = re.subn(r"(\[(?:'[a-z0-9_-]+',)*'[a-z0-9_-]+'\])\.includes\(t\.tool_id\)(?=\?esc\(t\.tool\))", lambda m:m[1][:-1]+
                              "".join(",'"+t["id"]+"'" for t,_ in groups if "'"+t["id"]+"'" not in m[1])+"]"+".includes(t.tool_id)",page)
            require(n == 1,"Missing browser role selector")
        head,body = page.split("<body>",1)
        marker = '<site-header root="./"></site-header>'
        old,rest = body.split(marker,1)
        require(old.startswith('<aside id="'+preceding_id+'"'),"Previous browser notice changed")
        changed[name] = (head+"<body>"+aside+"<details><summary>Earlier catalog notices</summary>"+old+"</details>"+marker+rest).encode()
    return changed


def update_outputs(root,data,checksum_file,before,after,apply):
    def raw(n):return (root/n).read_bytes() if (root/n).exists() else None
    if apply:
        for n,v in after.items():require(raw(n) in (v,before.get(n)),"Concurrent change: "+n)
        verify_sums(root,{n:v for n,v in checksums(before[checksum_file]).items() if data+"/"+n not in after})
        for n,v in after.items():
            if raw(n)==v:continue
            with TemporaryDirectory(dir=(root/n).parent) as directory:
                f=Path(directory)/"candidate"
                f.write_bytes(v)
                require(raw(n)==before.get(n),"Concurrent edit: "+n)
                os.replace(f,root/n)
    require(all(raw(n)==v for n,v in after.items()),"Catalog differs from reviewed transition")
    verify_sums(root,checksums(after[checksum_file]))
