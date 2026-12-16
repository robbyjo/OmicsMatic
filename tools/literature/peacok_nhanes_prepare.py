"""Prepare public NHANES medication reason codes for the PEACOK phenotype parsing control."""
import argparse
import collections
import csv
import io
import subprocess
from pathlib import Path

def prepare(xpt, dictionary, output):
    program = ('options(scipen=999);a<-foreign::read.xport(commandArgs(TRUE)[1]);'
               'write.table(a[,c("SEQN","RXDRSC1","RXDRSC2","RXDRSC3")],'
               'file="",sep="\\t",row.names=FALSE,quote=TRUE,na="")')
    with dictionary.open(encoding="utf-8-sig", newline="") as stream:
        allowed = {r["coding"] for r in csv.DictReader(stream, delimiter="\t")}
    text = subprocess.check_output(["Rscript","--vanilla","-e",program,str(xpt)], text=True)
    people = collections.defaultdict(set)
    for row in csv.DictReader(io.StringIO(text), delimiter="\t"):
        observed = people[int(row["SEQN"])]
        for field in ("RXDRSC1", "RXDRSC2", "RXDRSC3"):
            code = row[field].strip().replace(".", "")
            if code and code in allowed:
                observed.add(code)
    width = max(map(len, people.values()))
    with output.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["userID"] + ["x41202_0_" + str(i) for i in range(width)])
        for sample, codes in sorted(people.items()):
            writer.writerow([sample] + sorted(codes) + ["NA"] * (width - len(codes)))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["xpt","dictionary","output"]:
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    prepare(args.xpt, args.dictionary, args.output)
