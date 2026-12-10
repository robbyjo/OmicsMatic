"""Check fractional feature counts against upstream R and compare the two JARs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old_jar", type=Path)
    parser.add_argument("new_jar", type=Path)
    parser.add_argument("r_library", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir()
    with zipfile.ZipFile(args.old_jar) as old, zipfile.ZipFile(args.new_jar) as new:
        names = set(old.namelist())
        assert len(names) == len(old.infolist()) and set(new.namelist()) == names
        changed = sorted(n for n in names if old.read(n) != new.read(n))
        assert changed == ["org/jlinalg/cli/DupRadarExpressionBins$Gene.class",
                           "org/jlinalg/cli/DupRadarExpressionBins.class"], changed
    direct = r"""
        args <- commandArgs(TRUE)
        .libPaths(c(args[1],.libPaths()))
        library(dupRadar)
        d <- data.frame(ID=c("A","B","C"), RPK=c(1,2,3), dupRate=c(0.5,0.5,0),
                        dupsPerId=c(0.25,0.5,0), allCounts=c(0.5,1,1))
        write.table(d, file=file.path(args[2],"rates.tsv"), sep="\t", quote=FALSE, col.names=NA)
        s <- getDupMatBin(1,1,"RPK",d)
        cat(as.character(packageVersion("dupRadar")), paste(s$ID,collapse=","),
            sum(s$dupsPerId), sum(s$allCounts), getRpkCumulativeReadCountFraction(1,d),
            getBinRpkMean(1,1,d),sep="\t")
    """
    result = subprocess.check_output(["Rscript", "--vanilla", "-e", direct,
                                      args.r_library, args.output], text=True).strip().split("\t")
    assert result == ["1.44.0", "A,B", "0.75", "1.5", "0.5", "1.5"], result
    packaged = args.output / "packaged"
    subprocess.run(["java", "-jar", args.new_jar, "dupradar", "expression-bins",
                    "--rates", args.output / "rates.tsv", "--upper", "1", "--width", "1",
                    "--out", packaged], check=True)
    with (packaged / "bins.tsv").open() as stream:
        row, = list(csv.DictReader(stream, delimiter="\t"))
    with (packaged / "members.tsv").open() as stream:
        members = [x["ID"] for x in csv.DictReader(stream, delimiter="\t")]
    assert ",".join(members) == result[1]
    assert [row[k] for k in ("cumulative_dups","cumulative_all","cumulative_dup_fraction","mean_RPK_1dp")] == result[2:]
    record = {"status":"PASS","previous_jar":digest(args.old_jar),"final_jar":digest(args.new_jar),
              "jar_members":len(names),"changed_members":changed,"dupRadar":result[0],
              "fractional_source_result":row,"members":members}
    (args.output / "comparison.json").write_text(json.dumps(record, indent=2)+"\n")


if __name__ == "__main__":
    main()
