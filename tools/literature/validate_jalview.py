"""Compare the packaged Jalview commands with the original release API, SVG renderer and published bars."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import xml.etree.ElementTree as ET

ORACLE = """import java.nio.file.*;
import java.util.*;
import jalview.analysis.Conservation;
import jalview.datamodel.*;
class Oracle {
  public static void main(String[] args) throws Exception {
    List<SequenceI> seqs = new ArrayList<>();
    String name = null;
    StringBuilder row = new StringBuilder();
    for (String line : Files.readAllLines(Path.of(args[0]))) {
      if (line.startsWith(">")) {
        if (name != null) seqs.add(new Sequence(name,row.toString()));
        name = line.substring(1);
        row.setLength(0);
      } else row.append(line.trim());
    }
    seqs.add(new Sequence(name,row.toString()));
    var result = Conservation.calculateConservation("All", seqs, 0, seqs.get(0).getLength()-1,
              false,Integer.parseInt(args[1]),false);
    Files.writeString(Path.of(args[2]),result.getConsSequence().getSequenceAsString());
  }
}
"""


def run(args, cwd, expected=0):
    result = subprocess.run([str(value) for value in args], cwd=cwd, capture_output=True, text=True, timeout=360)
    if result.returncode != expected:
        raise RuntimeError(f"{args[0]} exited {result.returncode}, expected {expected}: {result.stderr[-2000:]} {result.stdout[-500:]}")
    return result.returncode


def compare(omics, upstream, refs, out):
    out.mkdir()
    (out / "Oracle.java").write_text(ORACLE)
    run(["javac", "-cp", upstream, "Oracle.java"], out)
    rng = random.Random(811)
    residues = "ACDEFGHIKLMNPQRSTVWYBXZJUO*.-"
    sequences = []
    for i in range(100):
        series = "".join(rng.choice(residues) for _ in range(92))
        sequences.append("".join(["C" if i < 3 else "I", "C" if i < 4 else "I",
            "-" if i < 24 else "K", "-" if i < 25 else "K", "B", "b" if i < 50 else "B",
            "B" if i < 90 else "D", "Z" if i < 90 else "X", series]))
    (out / "edge.fa").write_text("".join(f">s{i}\n{s}\n" for i,s in enumerate(sequences)))
    (out / "dna.fa").write_text(">alpha\nACTG-NACGT\n>beta\nACCGTNACGT\n>gamma\nACCGTNACGA\n")
    datasets = {"yeast":refs/"mge1.fa", "receptor":refs/"estrogen.fa", "edge":out/"edge.fa"}
    evidence = {"conservation":{}, "figures":{}, "controls":{}}
    import os
    for label, fasta in datasets.items():
        for cutoff in ((0, 25, 100) if label=="edge" else (25,)):
            key = label + "-" + str(cutoff)
            dest = out / key
            oracle = out / (key + ".txt")
            run(["java","-cp",str(upstream)+os.pathsep+str(out),"Oracle",fasta,cutoff,oracle],out)
            run(["java","-jar",omics,"jalview","--method","conservation","--fasta",fasta,"--out",dest,
                 "--max-gap-percent",cutoff,"--window",5],out)
            with (dest/"results/conservation.tsv").open() as stream:
                records = list(csv.DictReader(stream,delimiter="\t"))
            symbols = oracle.read_text()
            if "".join(r["symbol"] for r in records) != symbols:
                bad = [(i+1,r["symbol"],s) for i,(r,s) in enumerate(zip(records,symbols)) if r["symbol"]!=s]
                raise ValueError(f"Original scoring mismatch {key}: {bad[:10]}")
            scores = [11 if c=="*" else 10 if c=="+" else 0 if c=="-" else int(c) for c in symbols]
            for i,(r,score) in enumerate(zip(records,scores)):
                assert int(r["alignment_column"])==i+1 and int(r["score"])==score
                if 2<=i<len(scores)-2: assert float(r["centered_window_mean"])==sum(scores[i-2:i+3])/5
                else: assert r["centered_window_mean"]=="NA"
            evidence["conservation"][key] = {"columns":len(scores),"original_symbols_equal":True,"scores_and_centered_means_equal":True}
            if label=="yeast":
                with (refs/"mge1-figure-scores.tsv").open() as stream:
                    plotted = [int(r["plotted_score"]) for r in csv.DictReader(stream,delimiter="\t")]
                assert scores==plotted and len(scores)==19
                evidence["study_bars"] = {"columns":19,"sequences":10,"all_scores_equal":True,"panel":"P029 ED Fig. 7a, columns 1 through 19"}
    for label,fasta,alphabet in (("yeast",datasets["yeast"],"protein"),("receptor",datasets["receptor"],"protein"),("dna",out/"dna.fa","dna")):
        direct=out/("direct-"+label)
        direct.mkdir()
        props=direct/".jalview_properties"
        props.touch()
        run(["java","-Djava.awt.headless=true","-Duser.home="+str(direct),"-jar",upstream,"--headless",
             "--props="+str(props),"--nonews","--nowebservicediscovery","--open="+str(fasta),
             "--colour="+("clustal" if alphabet=="protein" else "nucleotide"),"--showannotations","--image=view.svg"],direct)
        dest=out/("render-"+label)
        run(["java","-jar",omics,"jalview","--method","render","--jar",upstream,"--fasta",fasta,"--out",dest,"--alphabet",alphabet],out)
        svg=(dest/"results/alignment.svg").read_bytes()
        assert svg==(direct/"view.svg").read_bytes(), "SVG differs: "+label
        xml=ET.fromstring(svg)
        assert xml.tag.endswith("}svg")
        assert "Consensus" in list(xml.itertext())
        if alphabet=="protein": assert "Conservation" in list(xml.itertext())
        evidence["figures"][label]={"original_bytes_equal":True,"svg_sha256":hashlib.sha256(svg).hexdigest(),
                                    "dimensions":[int(xml.get("width")),int(xml.get("height"))]}
    for label, runtime in (("missing",out/"absent.jar"),("wrong",out/"dna.fa")):
        dest=out/label
        evidence["controls"][label]=run(["java","-jar",omics,"jalview","--method","render","--jar",runtime,
                                        "--out",dest,"--fasta",datasets["yeast"]],out,3)
        assert (dest/"WARNINGS.md").is_file() and not (dest/"results").exists()
    assert run(["java","-jar",omics,"jalview","--method","conservation","--fasta",datasets["yeast"],
                "--out",out/"bad-window","--window",4],out,2)==2
    evidence["controls"]["even_window"]=2
    (out/"comparison.json").write_text(json.dumps(evidence,indent=2)+"\n")
    return evidence


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("omics","jalview","reference_dir","new_output"):
        parser.add_argument(arg,type=Path)
    a=parser.parse_args()
    print(json.dumps(compare(*(p.resolve() for p in (a.omics,a.jalview,a.reference_dir,a.new_output))),indent=2))
