/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2RlogCliTest {
    @TempDir Path dir;
    private int sequence;
    private static final String HEADER = "gene\t001\tNA\tc\td\n";
    private static final String Y = HEADER+"zero\t0\t0\t0\t0\nx\t10\t39\t56\t81\ny\t600\t20\t20\t4\n";
    private static final String A = "gene\tdispersion\nzero\tNA\nx\t0.12\ny\t0.07\n";
    private static final String F = "sample\tsize_factor\n001\t0.5\nNA\t1\nc\t1.75\nd\t2\n";

    private Path file(String name, String data) throws IOException {
        return Files.writeString(dir.resolve(name),data);
    }

    private Path run(int code, Object... options) {
        Path out = dir.resolve("result "+(++sequence));
        var args = new ArrayList<>(List.of("rlog","--out",out.toString(),"--no-config","--no-log"));
        for (var item : options) args.add(item.toString());
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages,true,UTF_8)) {
            assertEquals(code,Deseq2NormalizationCli.run(args.toArray(String[]::new),log,log),
                    () -> args+" "+messages.toString(UTF_8));
        }
        if (code != 0) assertTrue(messages.toString(UTF_8).contains(code==3 ? "SKIP3" : "FAIL2"));
        for (String output : List.of("fit.tsv","rlog.tsv","intercepts.tsv","dispersions.tsv","prior.tsv"))
            assertEquals(code==0,Files.isRegularFile(out.resolve(output)),output);
        return out;
    }

    @Test void standaloneUsesPublishedPrecisionAndKeepsExactNames() throws IOException {
        Path out = run(0,"--counts",file("raw",Y),"--dispersions",file("d",A),"--factors",file("f",F),
                "--beta-prior-var","12.569902692631022");
        var lines = Files.readAllLines(out.resolve("rlog.tsv"));
        assertEquals("feature_id\t001\tNA\tc\td",lines.get(0));
        assertEquals("zero\t0.0\t0.0\t0.0\t0.0",lines.get(1));
        assertEquals(4.345481565680908,Double.parseDouble(lines.get(2).split("\t")[1]),1e-10);
        assertTrue(Files.readString(out.resolve("fit.tsv")).contains("zero\t0\tall_zero"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("90%"));
        assertTrue(Files.readString(out.resolve("intercepts.tsv")).contains("zero\t-Inf"));
        assertFalse(Files.exists(out.resolve("private")));
    }

    @Test void trainingMaskAndPriorCanBeReusedOnNewCounts() throws IOException {
        var training = run(0,"--counts",file("raw",Y),"--dispersions",file("d",A));
        var v = Files.readAllLines(training.resolve("prior.tsv")).get(1);
        var frozen = run(0,"--counts",file("new",Y.replace("zero\t0","zero\t42")),
                "--dispersions",training.resolve("dispersions.tsv"),"--intercepts",training.resolve("intercepts.tsv"),
                "--factors",training.resolve("size-factors.tsv"),"--beta-prior-var",v);
        assertTrue(Files.readString(frozen.resolve("WARNINGS.md")).contains("masked"));
        assertTrue(Files.readString(frozen.resolve("rlog.tsv")).contains("zero\t0.0\t0.0\t0.0\t0.0"));
        assertEquals(v,Files.readAllLines(frozen.resolve("prior.tsv")).get(1));
    }

    @Test void matrixOfIdenticalFactorsAgreesWithSampleFactors() throws IOException {
        Path y = file("y",Y), alpha = file("alpha",A);
        Path a = run(0,"--counts",y,"--dispersions",alpha,"--factors",file("f",F));
        Path nf = file("nf",HEADER+"zero\t1\t1\t1\t1\nx\t.5\t1\t1.75\t2\ny\t.5\t1\t1.75\t2\n");
        Path b = run(0,"--counts",y,"--dispersions",alpha,"--normalization-factors",nf);
        assertEquals(-1,Files.mismatch(a.resolve("rlog.tsv"),b.resolve("rlog.tsv")));
        assertFalse(Files.exists(b.resolve("size-factors.tsv")));
    }

    @Test void validatesRowsMethodsOffsetsAndPriors() throws IOException {
        Path y = file("y",Y), d = file("d",A);
        run(2,"--counts",y,"--dispersions",d,"--groups",d);
        run(2,"--counts",y,"--dispersions",d,"--fit","local");
        run(2,"--counts",y,"--dispersions",d,"--beta-prior-var","0");
        run(2,"--counts",y,"--dispersions",d,"--factors",d,"--type","poscounts");
        run(2,"--counts",y,"--dispersions",d,"--normalization-factors",file("nf",Y));
        run(2,"--counts",y,"--dispersions",d,"--intercepts",file("b","gene\tintercept\nzero\tNA\n"));
        run(2,"--counts",y,"--dispersions",d,"--factors",file("f",F.replace("NA\t","a\t")));
        for (String bad : List.of(A.replace("0.12","NA"), A.replace("0.07","-2"),
                A.replace("x\t","z\t"), A+"q\t2\n", A.split("y\t")[0]))
            run(2,"--counts",y,"--dispersions",file("bad",bad));
    }

    @Test void missingRuntimeAndInputsSkipCleanly() throws IOException {
        Path y = file("y",Y);
        run(3,"--counts",y,"--fit","mean");
        run(3,"--counts",y,"--fit","parametric","--rscript",dir.resolve("absent"));
        run(3,"--counts",y,"--dispersions",dir.resolve("missing"));
        run(3,"--counts",dir.resolve("missing"),"--dispersions",file("d",A));
    }

    @Test void retainsLimitEstimatesAndRejectsUnknownSettings() throws IOException {
        Path y = file("sparse", "gene\t001\tNA\tc\td\nz\t11\t4\t89\t2\nr\t6\t1\t3\t7\n");
        Path f = file("fixed",F);
        Path d = file("disps","gene\tdispersion\nz\t.35\nr\t.2\n");
        Path b = file("intercept","gene\tintercept\nz\t1.25\nr\t0\n");
        Path out = run(0,"--counts",y,"--factors",f,"--dispersions",d,
                "--intercepts",b,"--beta-prior-var",".55");
        assertTrue(Files.readString(out.resolve("fit.tsv")).contains("z\t100\titeration_limit\tJava"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("sensitive to rounding"));
        assertFalse(Files.exists(out.resolve("last-iterate.tsv")));
        run(2,"--counts",y,"--type","unknown","--fit","parametric");
        run(2,"--counts",y,"--factors",f,"--fit","other");
        run(2,"--counts",y,"--nsub","1","--fit","mean");
    }
}
