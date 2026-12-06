"""Generate typed single-task WDL entry points and file contracts from the packaged releases."""
import argparse
from pathlib import Path
import json
import re
from zipfile import ZipFile
from bundle_source import ENTRY, RELEASES, RESOURCES


TASKS = {
    "contamination-resources": ("BamProcessing", "GenerateSubsettedContaminationResources"),
    "check-contamination": ("BamProcessing", "CheckContamination"),
    "scatter": ("Utilities", "ScatterIntervalList"),
    "haplotype-caller": ("GermlineVariantDiscovery", "HaplotypeCaller_GATK4_VCF"),
    "merge-vcfs": ("GermlineVariantDiscovery", "MergeVCFs"),
}
VARIANT = "pipelines/broad/dna_seq/germline/variant_calling/VariantCalling.wdl"
DECL = re.compile(r"^([A-Za-z][A-Za-z0-9_?\[\]+]*)\s+(\w+)(?:\s*=\s*(.*))?$")


def declarations(section):
    records = {}
    for row in section.splitlines():
        s = row.split("#", 1)[0].strip()
        if not s:
            continue
        match = DECL.fullmatch(s)
        if not match:
            raise ValueError(f"Unexpected declaration: {s}")
        kind, name, default = match.groups()
        records[name] = (kind, default)
    return records


def section(block, name):
    # Released AggregatedBamQC starts its input block in column one.
    match = re.search(r"(?ms)^[ \t]*" + name + r"[ \t]*\{[ \t]*\r?\n(.*?)^[ \t]*\}[ \t]*(?:#[^\n]*)?$", block)
    if not match:
        raise ValueError(f"Missing {name} block in {block.split()[0]}")
    return declarations(match[1])


def contract(source, symbol):
    body = re.split(r"(?m)^(?:workflow|task)\s+", source)
    block, = [b for b in body if b.startswith(symbol + " {")]
    return section(block, "input"), section(block, "output")


def types(d):
    return {k: v[0] for k, v in d.items()}


def entry_inputs(d):
    return {k: {"type": v[0], "required": not v[0].endswith("?") and v[1] is None} for k, v in d.items()}


def wrapper(file, name, inputs, outputs):
    src = ["version 1.0", "", f'import "{file}" as Broad', "", "workflow WarpTask {", "  input {"]
    for k, (kind, default) in inputs.items():
        src.append(f"    {kind} {k}" + ((" = " + default) if default is not None else ""))
    src += ["  }", f"  call Broad.{name} as Run {{", "    input:"]
    src += [",\n".join(f"      {k} = {k}" for k in inputs)]
    src += ["  }", "  output {"]
    src += [f"    {kind} {k} = Run.{k}" for k, (kind, _) in outputs.items()]
    return "\n".join(src + ["  }", "}", ""])


def generate(v):
    with ZipFile(RESOURCES / (v + ".zip")) as z:
        sources = {name: z.read(name).decode() for name in z.namelist() if name.endswith(".wdl")}
    structs = {name: types(declarations(body)) for name, body in
               re.findall(r"(?ms)^struct (\w+) \{\s*\n(.*?)^\}", sources["structs/dna_seq/DNASeqStructs.wdl"])}
    products = {}
    entries = {}
    targets = {"exome": (ENTRY, "ExomeGermlineSingleSample"), "bam-to-gvcf": (VARIANT, "VariantCalling")}
    targets.update({k: (f"tasks/broad/{file}.wdl", symbol) for k, (file, symbol) in TASKS.items()})
    for key, (file, symbol) in targets.items():
        inputs, outputs = contract(sources[file], symbol)
        name = symbol
        if key in TASKS:
            wdl = wrapper(file, symbol, inputs, outputs)
            file = key + ".wdl"
            products[f"{v}/{file}"] = wdl
            name = "WarpTask"
        entries[key] = dict(file=file, workflow=name, inputs=entry_inputs(inputs), outputs=types(outputs))
    # Map actual call aliases so nested input overrides resolve with the correct File type.
    calls = {}
    for s in sources.values():
        blocks = re.split(r"(?m)^(?:workflow|task)\s+", s)[1:]
        for body in blocks:
            symbol = body.split()[0]
            fields = types(section(body, "input"))
            nested = {}
            for called, alias in re.findall(r"(?m)^\s*call\s+([\w.]+)(?:\s+as\s+(\w+))?", body):
                child = called.split(".")[-1]
                nested[alias or child] = child
            calls[symbol] = dict(fields=fields, calls=nested)
    for parent, symbol in calls.items():
        missing = set(symbol["calls"].values()) - calls.keys()
        if missing:
            raise ValueError(f"Unresolved calls under {parent}: {sorted(missing)}")
    products[f"{v}/contracts.json"] = json.dumps({"entries": entries, "structs": structs, "calls": calls}, indent=2) + "\n"
    return products


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    for v in RELEASES:
        files = generate(v)
        for name, content in files.items():
            dst = RESOURCES / name
            if args.write:
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_bytes(content.encode())
            elif dst.read_bytes() != content.encode():
                raise ValueError(f"Generated contract differs: {dst}")
        print(v, len(files), "generated entry resources")
