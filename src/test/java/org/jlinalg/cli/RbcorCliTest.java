/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RbcorCliTest {
    @TempDir Path dir;

    private String fixture(int type) throws Exception {
        int bytes = new int[]{2,4,8,1}[type];
        int off = 32+31*3;
        var buf = ByteBuffer.allocate(off+3*bytes).order(ByteOrder.LITTLE_ENDIAN);
        buf.put("bcor1.1".getBytes()).putLong(buf.capacity()).putInt(101).putInt(3).put((byte)type).putLong(off);
        for (int i=0;i<3;++i) {
            buf.putInt(27).putInt(i).putShort((short)3).put(("rs"+(i+1)).getBytes()).putInt(100+i)
                    .putShort((short)2).put("01".getBytes()).putInt(1).put((byte)'A').putInt(1).put((byte)'G');
        }
        for (int top : new int[]{32,80,208}) {
            for (int k=1;k<bytes;k++) buf.put((byte)0);
            buf.put((byte)top);
        }
        return Files.write(dir.resolve("data.bcor"),buf.array()).toString();
    }

    private String file(String name, String text) throws Exception {
        return Files.writeString(dir.resolve(name),text).toString();
    }

    private Path run(int expect, String... args) throws Exception {
        Path out = dir.resolve("results");
        var command = new ArrayList<>(List.of(args));
        command.addAll(List.of("--out",out.toString()));
        var log = new ByteArrayOutputStream();
        assertEquals(expect,RbcorCli.run(command.toArray(String[]::new),System.out,new PrintStream(log)),log.toString());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expect));
        if (expect != 0) {
            assertTrue(log.toString().contains(expect == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void denseMissing() throws Exception {
        Path r = run(0,"read","--bcor",fixture(0));
        assertEquals("1.0\t-0.5\t0.25\n-0.5\t1.0\tNA\n0.25\tNA\t1.0\n",Files.readString(r.resolve("dense.tsv")));
        assertTrue(Files.readString(r.resolve("WARNINGS.md")).contains("2 missing"));
        assertTrue(Files.readString(r.resolve("variants.tsv")).contains("rs2\t101\t01\tA\tG"));
    }

    @Test void subsetColumnsAndDuplicates() throws Exception {
        Path r = run(0,"read","--bcor",fixture(2),"--snps",file("idx","3\n1\n3\n"));
        assertEquals("0.25\t1.0\t0.25\nNA\t-0.5\tNA\n1.0\t0.25\t1.0\n",Files.readString(r.resolve("dense.tsv")));
    }

    @Test void rectangular() throws Exception {
        Path r = run(0,"read","--bcor",fixture(1),"--snps",file("i","2\n1\n"),"--snps2",file("j","3\n"));
        assertEquals("NA\n0.25\n",Files.readString(r.resolve("dense.tsv")));
    }

    @Test void sparseStrictThresholdAndMissing() throws Exception {
        Path r = run(0,"read","--bcor",fixture(3),"--format","sparse","--threshold","0.25");
        assertEquals("row\tcolumn\tr\n1\t1\t1.0\n1\t2\t-0.5\n2\t1\t-0.5\n2\t2\t1.0\n3\t3\t1.0\n",
                Files.readString(r.resolve("sparse.tsv")));
        assertTrue(Files.readString(r.resolve("WARNINGS.md")).contains("omitted"));
    }

    @Test void packedByColumn() throws Exception {
        Path r = run(0,"read","--bcor",fixture(1),"--format","packed","--packed-threshold","3");
        assertEquals("1.0\n-0.5\n1.0\n0.25\nNA\n1.0\n",Files.readString(r.resolve("packed.tsv")));
    }

    @Test void packedFallback() throws Exception {
        Path r = run(0,"read","--bcor",fixture(3),"--format","packed","--snps",file("i","3\n"));
        assertEquals("0.25\nNA\n1.0\n",Files.readString(r.resolve("dense.tsv")));
        assertTrue(Files.readString(r.resolve("WARNINGS.md")).contains("dense output"));
    }

    private static final String Z = "rsid chromosome position allele1 allele2\nrs1 chr1 100 A G\nrs2 chr1 101 A G\nrs3 chr1 102 A G\n";
    private Path locus(int status, String z, String rows, String model) throws Exception {
        return run(status,"locus","--bcor",fixture(3),"--z",file("study.z",z),"--model",model,
                "--lead","101","--window","1","--maf-limit","0.125","--gwas",file("study.tsv",
                        "CHROM\tGENPOS\tALLELE0\tALLELE1\t"+rows));
    }

    @Test void cohortOrderedWindowAndMatching() throws Exception {
        Path r = locus(0,Z,"BETA\tA1FREQ\n1\t102\tA\tG\t0\t0.25\n1\t101\tG\tA\t1\t0.25\n"
                +"1\t100\tA\tG\t-1\t0.7\n1\t101\tA\tG\t1\t0.125\n","cohort");
        assertEquals("1.0\t0.25\n0.25\t1.0\n",Files.readString(r.resolve("dense.tsv")));
        assertTrue(Files.readString(r.resolve("selection.tsv")).contains("2\t1_101_A_G\tno-eligible-match"));
    }

    @Test void metaMissingAndMaf() throws Exception {
        Path r = locus(0,Z,"Effect\tAC\tN\n1\t100\tA\tG\tNA\t5\t10\n1\t101\tA\tG\t1\t19\t10\n"
                +"1\t102\tA\tG\t-1\t10\t10\n","meta");
        assertEquals("1.0\n",Files.readString(r.resolve("dense.tsv")));
        assertTrue(Files.readString(r.resolve("selection.tsv")).contains("1\t1_100_A_G\tmissing-beta"));
    }

    @Test void rejectWrongAlleles() throws Exception {
        locus(2,Z.replace("102 A G","102 G A"),"BETA\tA1FREQ\n1\t100\tA\tG\t1\t0.25\n","cohort");
    }
    @Test void rejectManyMatches() throws Exception {
        locus(2,Z,"BETA\tA1FREQ\n1\t100\tA\tG\t1\t0.25\n1\t100\tA\tG\t2\t0.25\n","cohort");
    }
    @Test void rejectNoMatches() throws Exception {
        locus(2,Z,"BETA\tA1FREQ\n1\t100\tG\tA\t1\t0.25\n","cohort");
    }
    @Test void missing() throws Exception {
        run(3,"read","--bcor",dir.resolve("absent").toString());
    }
    @Test void wrongType() throws Exception {
        run(2,"read","--bcor",file("bad","invalid"));
    }
    @Test void invalidIndex() throws Exception {
        run(2,"read","--bcor",fixture(0),"--snps",file("i","4"));
    }
    @Test void secondWithoutFirst() throws Exception {
        run(2,"read","--bcor",fixture(0),"--snps2",file("i","2"));
    }
    @Test void nonFiniteThreshold() throws Exception {
        run(2,"read","--bcor",fixture(0),"--format","sparse","--threshold","NaN");
    }
}
