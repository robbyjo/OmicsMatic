/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SnapAtacBinsTest {
    @TempDir Path dir;
    private Path file(String name,String content) throws Exception {
        Path p=dir.resolve(name);
        if(name.endsWith(".gz"))try(var stream=new GZIPOutputStream(Files.newOutputStream(p))){stream.write(content.getBytes(java.nio.charset.StandardCharsets.UTF_8));}
        else Files.writeString(p,content);
        return p;
    }
    private Map<String,String> inputs() throws Exception {
        return new HashMap<>(Map.of("features",file("features.tsv","feature\tchromosome\tstart\tend\tstrand\na\tchr1\t1\t5\t*\nb\tchr1\t6\t10\t*\nc\tchrM\t1\t4\t*\nd\tchr1\t11\t15\t*\n").toString(),
                "cells",file("cells.tsv","cell\nc1\nc2\nc3\n").toString(),
                "matrix",file("x.mtx.gz","%%MatrixMarket matrix coordinate integer general\n% deliberately unsorted\n4 3 8\n1 1 1\n2 1 1\n1 2 8\n3 3 0\n4 2 2\n1 1 1\n2 2 1\n3 1 2\n").toString()));
    }
    @Test void duplicateCountsAndExplicitZerosAffectOutlierQuantile() throws Exception {
        var o=inputs();o.put("outlier-filter","0.5");
        Path out=Files.createDirectory(dir.resolve("bin"));SnapAtacBins.binarize(o,out);
        var m=SnapAtacMatrix.read(out.resolve("matrix.mtx"),4,3);
        assertArrayEquals(new double[]{1,0,1,1,1,0,1},m.values);
        assertArrayEquals(new int[]{0,1,0,1,0,2,1},m.indices);
        assertTrue(Files.readString(out.resolve("bin-summary.tsv")).contains("4\t3\t7\t2.0\t1\t\t4\t3\t7"));
        o.put("matrix",out.resolve("matrix.mtx").toString());
        o.put("reference-cells",file("ref.tsv","cell\nc3\nc1\n").toString());
        Path sim=Files.createDirectory(dir.resolve("sim"));SnapAtacBins.jaccard(o,sim);
        var rows=Files.readAllLines(sim.resolve("jaccard.tsv"));
        assertEquals("cell\tc3\tc1",rows.get(0));assertEquals("c2\t0.0\t0.25",rows.get(2));assertEquals("c3\tNaN\t0.0",rows.get(3));
        assertTrue(Files.readString(sim.resolve("jaccard-warning.txt")).contains("1 pairs"));
    }
    @Test void sourceClosedBlacklistAndBedBoundariesDiffer() throws Exception {
        var o=inputs();o.put("blacklist",file("bl.bed","chr1\t5\t6\n").toString());
        o.put("exclude-chromosome","chrM");o.put("coverage-quantile","1");o.put("min-cell-bins","0");
        Path a=Files.createDirectory(dir.resolve("source"));SnapAtacBins.binarize(o,a);
        assertEquals(2,Files.readAllLines(a.resolve("features.tsv")).size());assertEquals(List.of("cell","c2"),Files.readAllLines(a.resolve("cells.tsv")));
        o.put("blacklist-coordinates","bed");Path b=Files.createDirectory(dir.resolve("bed"));SnapAtacBins.binarize(o,b);
        assertEquals(3,Files.readAllLines(b.resolve("features.tsv")).size());assertEquals(List.of("cell","c1","c2"),Files.readAllLines(b.resolve("cells.tsv")));
    }
    @Test void invalidAndMissingResourcesDoNotPublishPartialMatrices() throws Exception {
        var o=inputs();String[] args={"jaccard","--matrix",o.get("matrix"),"--features",o.get("features"),"--cells",o.get("cells"),"--out",dir.resolve("fail").toString()};
        assertEquals(2,SnapAtacCli.run(args,System.out,System.err));assertFalse(Files.exists(dir.resolve("fail/jaccard.tsv")));
        assertEquals(3,SnapAtacCli.run(new String[]{"extract","--snap-file",dir.resolve("missing.snap").toString(),"--out",dir.resolve("skip").toString()},System.out,System.err));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
    }
}
