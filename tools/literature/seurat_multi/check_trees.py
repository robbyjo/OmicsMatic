# SPDX-License-Identifier: GPL-3.0-or-later
"""Check inferred trees against R complete linkage for a range of tie patterns."""
import argparse
from pathlib import Path
import subprocess


GENERATE = """set.seed(2512)
con <- file("trees.tsv","w")
for(i in 1:540) {
 n <- sample(2:19,1)
 sizes <- if(i%%2==0) rep(50L,n) else sample(10:100,n,replace=TRUE)
 k <- matrix(0,n,n)
 k[lower.tri(k)] <- sample(1:(2+i%%15),n*(n-1)/2,replace=TRUE)
 k <- k + t(k)
 d <- 1 / (2*k/outer(sizes,sizes,pmin))
 x <- hclust(as.dist(d),method="complete")$merge
 writeLines(paste(c(n,sizes,as.vector(k),as.vector(t(x))),collapse=" "),con)
}
close(con)
"""
COMPARE = '''import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.SeuratMergeTree;
class VerifyTrees {
 public static void main(String[] args) throws Exception {
  int total=0,steps=0;
  for(String line:Files.readAllLines(Path.of("trees.tsv"))){
   var row=Arrays.stream(line.split(" ")).mapToInt(Integer::parseInt).iterator();
   int n=row.nextInt();
   int[] sizes=new int[n];
   int[][] counts=new int[n][n];
   for(int i=0;i<n;i++)sizes[i]=row.nextInt();
   for(int[] c:counts)for(int j=0;j<n;j++)c[j]=row.nextInt();
   int[][] tree=SeuratMergeTree.infer(sizes,counts);
   for(int[] pair:tree)for(int value:pair)if(value!=row.nextInt())throw new AssertionError(line);
   if(row.hasNext())throw new AssertionError();
   total++;steps+=n-1;
  }
  System.out.println(total+" trees and "+steps+" merges matched");
 }
}
'''


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--java", default="java", help="Java 17 or later with source-file execution")
    cli.add_argument("--rscript", default="Rscript")
    cli.add_argument("--jar", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    opts = cli.parse_args()
    jar = opts.jar.resolve(strict=True)
    at = opts.out
    at.mkdir()
    (at / "trees.R").write_text(GENERATE, encoding="utf-8")
    (at / "VerifyTrees.java").write_text(COMPARE, encoding="utf-8")
    subprocess.run([opts.rscript, "--vanilla", "trees.R"], cwd=at, check=True)
    subprocess.run([opts.java, "-cp", jar, "VerifyTrees.java"], cwd=at, check=True)


if __name__ == "__main__":
    main()
