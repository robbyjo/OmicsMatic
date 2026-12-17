/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GiottoCliTest {
    @TempDir Path root;
    Path file,dir;
    String matrix;
    final ByteArrayOutputStream log=new ByteArrayOutputStream();

    @BeforeEach void setup() throws Exception {
        file=root.resolve("matrix.tsv");
        dir=root.resolve("result");
        matrix="GENE\ta\tb\tc\td\nG1\t1\t2\t3\t1\nG2\t2\t1\t3\t1\nG3\t3\t3\t1\t1\n"+
                "G4\t1\t3\t2\t1\nG5\t3\t1\t1\t0\nrare\t0\t1\t0\t99\n";
        Files.writeString(file,matrix);
    }

    private int run(String profile,String... extra) {
        var args=new ArrayList<>(List.of("prepare","--profile",profile,"--counts",file.toString(),"--out",dir.toString()));
        args.addAll(List.of(extra));
        var stream=new PrintStream(log);
        return GiottoCli.run(args.toArray(String[]::new),stream,stream);
    }

    private String read(String f) throws IOException {
        return Files.readString(dir.resolve(f)).replace("\r","");
    }

    private void failure(int code,String profile,String... args) throws IOException {
        assertEquals(code,run(profile,args),log::toString);
        assertTrue(read("WARNINGS.md").contains(code==3?"SKIP3":"FAIL2"));
        assertTrue(read("analysis-status.json").contains("\"exit_code\":"+code));
        try (var files=Files.list(dir)) {
            assertFalse(files.anyMatch(p->p.toString().endsWith(".tsv")));
        }
    }

    @Test void filtersGenesBeforeCellsAndIncludesThresholds() throws Exception {
        assertEquals(0,run("xenium"),log::toString);
        assertTrue(read("feature-filter.tsv").contains("rare\t2\tfalse"));
        assertTrue(read("feature-filter.tsv").contains("G5\t3\ttrue"));
        assertTrue(read("cell-filter.tsv").contains("d\t4\t4\tNA\tlow_features"));
        assertTrue(read("normalized.tsv").startsWith("GENE\ta\tb\tc\n"));
        assertTrue(read("cells.tsv").contains("a\t5\t100.0\t10.0"));
        assertTrue(read("features.tsv").contains("G1\t3\t100.0\t6.0\t2.0\t2.0"));
    }

    @Test void logsAndScalesBothAxes() throws Exception {
        assertEquals(0,run("xenium"));
        double first=Double.parseDouble(read("normalized.tsv").split("\n")[1].split("\t")[1]);
        assertEquals(Math.log(501)/Math.log(2),first,1e-13);
        String[] data=read("scaled.tsv").split("\n");
        for (int col=1;col<=3;col++) {
            double s=0,ss=0;
            for (int i=1;i<data.length;i++) {
                double v=Double.parseDouble(data[i].split("\t")[col]);
                s+=v; ss+=v*v;
            }
            assertEquals(0,s,1e-12);
            assertEquals(4,ss,1e-12);
        }
    }

    @Test void handlesGzip() throws Exception {
        file=root.resolve("input.tsv.gz");
        try (var stream=new GZIPOutputStream(Files.newOutputStream(file))) {
            stream.write(matrix.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(0,run("xenium"));
        assertTrue(read("normalized.tsv").startsWith("GENE"));
    }

    @Test void constantRowsPropagateMissingScaling() throws Exception {
        Files.writeString(file,"GENE\ta\tb\tc\n"+"A\t1\t1\t1\nB\t1\t1\t1\nC\t1\t1\t1\nD\t1\t1\t1\nE\t1\t1\t1\n");
        assertEquals(0,run("xenium"));
        assertTrue(read("scaled.tsv").contains("A\tNaN\tNaN\tNaN"));
        assertTrue(read("WARNINGS.md").contains("15 undefined"));
    }

    @Test void namedPaperPolicyRequiresMitoList() throws Exception {
        var b=new StringBuilder("GENE");
        for (int i=0;i<50;i++) b.append("\tc").append(i);
        for (int j=0;j<500;j++) b.append("\ng").append(j).append("\t1".repeat(50));
        Files.writeString(file,b+"\n");
        failure(3,"scrna-paper");
    }

    @Test void skipsMissingMatrix() throws Exception { file=root.resolve("missing.tsv");failure(3,"xenium"); }
    @Test void rejectsUnknownProfile() throws Exception { failure(2,"unspecified"); }
    @Test void rejectsMitoOutsidePaperProfile() throws Exception { failure(2,"xenium","--mito-layer","raw"); }
    @Test void rejectsUnderpoweredInput() throws Exception { failure(2,"marrow-script"); }
    @Test void rejectsDuplicateCells() throws Exception {
        Files.writeString(file,matrix.replace("a\tb","a\ta"));failure(2,"xenium");
    }
    @Test void rejectsDuplicateFeatures() throws Exception {
        Files.writeString(file,matrix.replace("G4","G5"));failure(2,"xenium");
    }
    @Test void rejectsFraction() throws Exception {
        Files.writeString(file,matrix.replace("99","0.1"));failure(2,"xenium");
    }
    @Test void rejectsNegative() throws Exception {
        Files.writeString(file,matrix.replace("99","-2"));failure(2,"xenium");
    }
    @Test void rejectsShortRow() throws Exception {
        Files.writeString(file,matrix.replace("\t99",""));failure(2,"xenium");
    }
    @Test void preservesOutput() throws Exception {
        Files.createDirectory(dir);
        Files.writeString(dir.resolve("old"),"saved");
        assertEquals(2,run("xenium"));
        assertEquals("saved",read("old"));
    }
}
