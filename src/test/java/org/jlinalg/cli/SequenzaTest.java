/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SequenzaTest {
    @TempDir Path root;
    static final String HEADER="chromosome\tstart.pos\tend.pos\tBf\tN.BAF\tsd.BAF\tdepth.ratio\tN.ratio\tsd.ratio\n";
    static final String A="1\t1\t3000001\t0.3\t2\t0.1\t0.61\t11\t0.13\n";
    static final String B="2\t1\t3000002\t0.49\t22\t0.1\t1.2\t42\t0.18\n";
    static final String H="tumor_id\tstart\tend\tGCN\tmajCN\tminCN\tmean_CN_chr17\tmean_CN_padding_5mbp\tmean_CN_padding_1mbp\n";

    private Path file(String name,String s) throws IOException {
        return Files.writeString(root.resolve(name),s);
    }

    private Path run(int expected,String... args) throws IOException {
        var dir=root.resolve(UUID.randomUUID().toString());
        var opts=new ArrayList<>(List.of(args));
        opts.addAll(List.of("--out",dir.toString()));
        var log=new ByteArrayOutputStream();
        try (PrintStream p=new PrintStream(log)) {
            assertEquals(expected,SequenzaCli.run(opts.toArray(String[]::new),p,p),log::toString);
        }
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) for (String name:List.of("calls","posterior","fit","her2","segments"))
            assertFalse(Files.exists(dir.resolve(name+".tsv")));
        return dir;
    }

    private Path fit(int code,String rows) throws IOException {
        return run(code,"fit","--version","3.0.0","--sex","female","--average-depth-ratio","1.05",
                "--segments",file("input",HEADER+rows).toString());
    }

    @Test void posteriorNormalizesAndCutoffsAreStrict() throws IOException {
        var dir=fit(0,A+B+"3\t1\t3000000\t0.3\t2\t0.1\t1\t11\t0.1\n"
                +"4\t1\t3000001\t0.3\t1\t0.1\t1\t11\t0.1\n"
                +"5\t1\t3000001\t0.3\t2\t0.1\t1\t10\t0.1\n");
        var rows=Files.readAllLines(dir.resolve("posterior.tsv"));
        assertEquals(5552,rows.size());
        double prob=0,mass=0;
        for (var row:rows.subList(1,rows.size())) {
            var v=row.split("\t");
            double x=Double.parseDouble(v[3]);
            prob+=x;
            if (v[4].equals("true")) mass+=x;
        }
        assertEquals(1,prob,1e-11);
        assertTrue(mass>=.95);
        var calls=Files.readAllLines(dir.resolve("calls.tsv"));
        assertEquals(6,calls.size());
        for (int i=1;i<calls.size();i++) {
            String[] fields=calls.get(i).split("\t");
            assertEquals(i<3,Boolean.parseBoolean(fields[3]));
            assertEquals(Integer.parseInt(fields[4]),Integer.parseInt(fields[5])+Integer.parseInt(fields[6]));
        }
    }

    @Test void foldedDistributionIsDifferent() {
        assertEquals(.5,SequenzaModel.folded(.5,.1),.1);
        assertTrue(SequenzaModel.folded(.5,.1)<.45);
        assertTrue(SequenzaModel.folded(.2,.1)>.19);
    }

    @Test void legacyAndNewAreDistinct() throws IOException {
        var dir=fit(0,A+B);
        var old=run(0,"fit","--version","2.1.2","--sex","female","--segments",root.resolve("input").toString());
        assertNotEquals(-1L,Files.mismatch(dir.resolve("posterior.tsv"),old.resolve("posterior.tsv")));
        run(2,"fit","--version","2.1.2","--sex","female","--average-depth-ratio","1",
                "--segments",root.resolve("input").toString());
    }

    @Test void excludesYAndLeavesMissingAllelesUnknown() throws IOException {
        var dir=fit(0,A+B+"Y\t1\t5000000\t0.3\t2\t0.1\t1\t11\t0.1\n"
                +"6\t1\t2000000\tNA\t0\tNA\t0.8\t120\t0.15\n");
        var calls=Files.readAllLines(dir.resolve("calls.tsv"));
        assertTrue(calls.get(3).endsWith("EXCLUDED_Y"));
        assertTrue(calls.get(4).contains("\tNA\tNA\t"));
        assertTrue(calls.get(4).endsWith("RATIO_ONLY"));
    }

    @Test void maleXIsRatioOnly() throws IOException {
        var dir=run(0,"fit","--version","3.0.0","--average-depth-ratio","1","--sex","male",
                "--segments",file("input",HEADER+A+B+"X\t1\t5000001\t0.3\t2\t0.1\t0.7\t11\t0.1\n").toString());
        var row=Files.readAllLines(dir.resolve("calls.tsv")).get(3);
        assertTrue(row.endsWith("RATIO_ONLY"));
        assertTrue(row.contains("\tfalse\t"));
    }

    @Test void zeroVarianceOnlyReplacedForFit() throws IOException {
        var dir=fit(0,A.replace("0.13","0")+B);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("column maximum"));
        assertTrue(Files.readAllLines(dir.resolve("calls.tsv")).get(1).endsWith("UNDEFINED_SD"));
    }

    @Test void badValues() throws IOException {
        for (var bad:List.of(A+A,A.replace("0.61","0"),A.replace("0.3","0.51"),
                A.replace("0.61","NaN"),A.replace("0.13","0"),A.replace("0.1\t","-1\t")))
            fit(2,bad);
    }

    @Test void noEligibleSegment() throws IOException {
        var dir=fit(0,A.replace("3000001","3000000"));
        assertFalse(Files.exists(dir.resolve("posterior.tsv")));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void skipMissingSegmentsAndMissingRuntime() throws IOException {
        run(3,"fit","--version","2.1.2","--sex","male","--segments",root.resolve("absent").toString());
        var seqz=file("sample.gz","x");
        file("sample.gz.tbi","index");
        run(3,"extract","--seqz",seqz.toString(),"--assembly","hg19","--sex","female",
                "--rscript",root.resolve("missing").toString());
    }

    @Test void avoidUnsupportedAssembly() throws IOException {
        run(2,"extract","--assembly","hg38","--sex","female","--seqz","missing","--rscript","missing");
    }

    @Test void researchContrastBoundaries() throws IOException {
        var dir=run(0,"her2","--input",file("p",H+
                "p1\t1\t3000001\t7\t2\t1\t2\t3.99\t1.23\n"+
                "p2\t1\t3000002\t7\t2\t1\t2\t3\t1.23\n"+
                "p3\t1\t3000001\t7\t2\t1\t2\t4\t1.23\n"+
                "p4\t1\t3000001\t6\t2\t1\t2\t5.1\t1.23\n"+
                "p5\t1\t3000001\tNA\t2\t1\t2\t5.1\t1.23\n").toString());
        var calls=Files.readAllLines(dir.resolve("her2.tsv"));
        assertTrue(calls.get(1).endsWith("\tTRUE\tfocal"));
        assertTrue(calls.get(2).endsWith("\tFALSE\tbroad"));
        assertTrue(calls.get(3).endsWith("\tFALSE\tbroad"));
        assertTrue(calls.get(4).endsWith("\tFALSE\tno amp"));
        assertTrue(calls.get(5).endsWith("\tNA\tUNASSESSABLE"));
    }

    @Test void rejectPrecomputedLabelsAndDuplicatedSpecimens() throws IOException {
        String p="sample\t1\t1000\t7\t2\t1\t2\t3.99\t1.23\n";
        run(2,"her2","--input",file("p",H+p+p).toString());
        run(2,"her2","--input",file("p",H.trim()+"\tfocal\n"+p.trim()+"\tTRUE\n").toString());
    }
}
