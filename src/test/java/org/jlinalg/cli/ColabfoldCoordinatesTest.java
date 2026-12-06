/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ColabfoldCoordinatesTest {
    @TempDir Path dir;
    private int run(String command,String... opts) {
        var args=new ArrayList<>(List.of("colabfold",command));args.addAll(List.of(opts));
        return JLinAlgCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    private String pdb(Path path,String chain,double[][] xyz) throws IOException {
        var text=new StringBuilder();
        for(int i=0;i<xyz.length;i++) text.append(String.format(Locale.ROOT,
                "ATOM  %5d  CA  ALA %s%4d    %8.3f%8.3f%8.3f  1.00 20.00           C%n",
                i+1,chain,i+1,xyz[i][0],xyz[i][1],xyz[i][2]));
        Files.writeString(path,text);return path.toString();
    }
    @Test void distancesRetainRepeatedAndMissingPositions() throws IOException {
        String model=pdb(dir.resolve("m.pdb"),"A",new double[][]{{0,0,0},{3,4,0}});
        Path pairs=dir.resolve("p.tsv"), out=dir.resolve("dist");
        Files.writeString(pairs,"id\tchain1\tresidue1\tchain2\tresidue2\tinsertion2\nfirst\tA\t1\tA\t2\t.\nagain\tA\t1\tA\t2\t\nmissing\tA\t1\tA\t2\tB\n");
        assertEquals(0,run("distances","--model",model,"--pairs",pairs.toString(),"--out",out.toString()));
        var lines=Files.readAllLines(out.resolve("distances.tsv"));
        assertEquals(4,lines.size());assertTrue(lines.get(1).endsWith("\tOK\t5.0"));assertTrue(lines.get(2).endsWith("\tOK\t5.0"));
        assertTrue(lines.get(3).endsWith("\tMISSING_SECOND\tNA"));assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        assertEquals(2,run("distances","--model",model,"--pairs",pairs.toString(),"--out",out.toString()));
        assertEquals(lines,Files.readAllLines(out.resolve("distances.tsv")));
    }
    @Test void separatesFitFromIndependentMappedPositions() throws IOException {
        String mob=pdb(dir.resolve("mobile.pdb"),"A",new double[][]{{0,0,0},{1,0,0},{0,1,0},{0,0,1}});
        String ref=pdb(dir.resolve("ref.pdb"),"B",new double[][]{{4,5,6},{4,6,6},{3,5,6},{4,5,9}});
        Path ranges=dir.resolve("map.tsv"), out=dir.resolve("fit");
        Files.writeString(ranges,"chain1\tstart1\tchain2\tstart2\tlength\tuse_for_fit\nA\t1\tB\t1\t3\t1\nA\t4\tB\t4\t1\t0\n");
        assertEquals(0,run("compare-structures","--model",mob,"--reference",ref,"--ranges",ranges.toString(),"--out",out.toString()));
        String[] summary=Files.readAllLines(out.resolve("fit.tsv")).get(1).split("\t");
        assertEquals("3",summary[0]);assertEquals(0,Double.parseDouble(summary[2]),1e-9);
        assertEquals("1",summary[4]);assertEquals(2,Double.parseDouble(summary[5]),1e-9);
        assertEquals(5,Files.readAllLines(out.resolve("residuals.tsv")).size());
    }
    @Test void missingPrerequisiteAndUnusableMappingHaveDifferentExitCodes() throws IOException {
        String model=pdb(dir.resolve("m.pdb"),"A",new double[][]{{0,0,0},{1,0,0},{0,1,0}});
        Path pairs=dir.resolve("p.tsv");
        Files.writeString(pairs,"chain1\tresidue1\tchain2\tresidue2\nA\t1\tA\t1\nA\t1\tA\t2\nA\t3\tA\t3\n");
        Path failed=dir.resolve("invalid");
        assertEquals(2,run("compare-structures","--model",model,"--reference",model,"--pairs",pairs.toString(),"--out",failed.toString()));
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("one-to-one"));assertFalse(Files.exists(failed.resolve("fit.tsv")));
        Path skip=dir.resolve("skip");
        assertEquals(3,run("relax-original","--target","JAG1","--pdb",model,"--runtime-dir",dir.resolve("absent").toString(),"--out",skip.toString()));
        assertTrue(Files.readString(skip.resolve("WARNINGS.md")).contains("runtime-dir"));
        assertFalse(Files.exists(skip.resolve("original-result.json")));
    }
    @Test void rejectsInvalidModelAndAlignmentLimitsBeforeLookingForTheRuntime() throws IOException {
        Path input = dir.resolve("input.a3m");
        Files.writeString(input, ">query\nAAA\n");
        for (var entry : Map.of("num-models","6", "num-seeds","0", "num-recycle","-1",
                "max-msa","8:-1", "num-relax","-2").entrySet()) {
            Path out = dir.resolve(entry.getKey());
            assertEquals(2, run("predict-original", "--target","JAG1", "--msa",input.toString(),
                    "--"+entry.getKey(),entry.getValue(), "--out",out.toString()));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(entry.getKey()));
            assertFalse(Files.exists(out.resolve("runtime.log")));
        }
    }
}
