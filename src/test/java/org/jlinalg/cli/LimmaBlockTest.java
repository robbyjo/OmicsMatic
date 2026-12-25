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

import static org.junit.jupiter.api.Assertions.*;

class LimmaBlockTest {
    @TempDir Path root;
    private int trial;
    private static final String HEADER = "feature\ta\tb\tc\td\te\tf\tg\th\n";
    private static final String Y = HEADER
            + "f1\t1\t3\t6\t8\t2\t5\t7\t12\n"
            + "f2\t4\t2\t7\t2\t2\t8\t6\t4\n"
            + "f3\t5\t3\t2\t5\t4\t1\t6\t3\n"
            + "f4\t3\t1\t5\t8\t6\t2\t4\t9\n"
            + "f5\t9\t1\t2\t3\t5\t4\t1\t7\n"
            + "f6\t1\t4\t5\t9\t4\t6\t5\t11\n";
    private static final String X = "sample\tintercept\ttreated\n"
            + "a\t1\t0\nb\t1\t0\nc\t1\t0\nd\t1\t0\ne\t1\t1\nf\t1\t1\ng\t1\t1\nh\t1\t1\n";
    private static final String BLOCK = "sample\tblock\n"
            + "a\tone\nb\ttwo\nc\tthree\nd\tfour\ne\tone\nf\ttwo\ng\tthree\nh\tfour\n";
    private static final String SUMMARY = "mode\tsamples\tblocks\tmax_size\tcorrelation\ttrim\testimated\texcluded";

    private String file(String name, String body) throws IOException {
        return Files.writeString(root.resolve(name),body).toString();
    }

    private Path fit(int code, String... extra) throws IOException {
        Path out = root.resolve("fit" + ++trial);
        var args = new ArrayList<>(List.of("fit","--expression",file("y.tsv",Y),"--design",file("x.tsv",X)));
        args.addAll(List.of(extra));
        args.addAll(List.of("--out",out.toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,LimmaWorkflowCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code != 0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
            try (var paths = Files.list(out)) {
                assertTrue(paths.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static String[] summary(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("block.tsv"));
        assertEquals(2,lines.size());
        assertEquals(SUMMARY,lines.get(0));
        var row = lines.get(1).split("\t",-1);
        assertEquals(8,row.length);
        assertFalse(row[0].isBlank());
        assertEquals("8",row[1]);
        assertEquals("4",row[2]);
        assertEquals("2",row[3]);
        return row;
    }

    @Test void fixedNegativeCorrelationAndContrastsUseTheSameSamplePairing() throws IOException {
        var out = fit(0,"--block",file("subject.tsv",BLOCK),"--correlation","-0.5",
                "--contrasts",file("contrast.tsv","term\tresponse\nintercept\t0\ntreated\t1\n"));
        assertEquals(-.5,Double.parseDouble(summary(out)[4]));
        assertFalse(Files.exists(out.resolve("correlations.tsv")));
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(7,rows.size());
        var row = rows.get(1).split("\t");
        assertEquals("f1",row[0]);
        assertEquals("response",row[1]);
        assertEquals(2,Double.parseDouble(row[2]),1e-10);
        assertEquals(Math.sqrt(3.0 / 4),Double.parseDouble(row[3]),1e-10);
        assertEquals(7, Files.readAllLines(out.resolve("joint.tsv")).size());
    }

    @Test void estimatedDefaultReportsTheFisherTransformationInFeatureOrder() throws IOException {
        String blocks = file("subject.tsv",BLOCK);
        var out = fit(0,"--block",blocks);
        var row = summary(out);
        assertEquals(.15,Double.parseDouble(row[5]),1e-12);
        assertEquals(6,Integer.parseInt(row[6]));
        assertEquals(0,Integer.parseInt(row[7]));
        var values = Files.readAllLines(out.resolve("correlations.tsv"));
        assertEquals("feature\tcorrelation\tatanh\tstatus",values.get(0));
        assertEquals(7,values.size());
        double sum = 0;
        for (int i = 1; i < values.size(); i++) {
            String[] fields = values.get(i).split("\t",-1);
            assertEquals(4,fields.length);
            assertEquals("f"+i,fields[0]);
            double rho = Double.parseDouble(fields[1]);
            assertTrue(rho > -1 && rho < 1);
            double z = .5 * Math.log((1 + rho) / (1 - rho));
            assertEquals(z,Double.parseDouble(fields[2]),1e-10);
            assertFalse(fields[3].isBlank());
            sum += z;
        }
        // 6 * .15 trims zero values per end.
        assertEquals(Math.tanh(sum / 6),Double.parseDouble(row[4]),1e-10);
        var explicit = fit(0,"--block",blocks,"--correlation","estimate","--trim","0.15");
        for (String file : List.of("results.tsv","block.tsv","correlations.tsv","variance.tsv"))
            assertEquals(Files.readString(out.resolve(file)),Files.readString(explicit.resolve(file)));
    }

    @Test void weightedTrendAndTreatRetainTheirOutputContracts() throws IOException {
        var out = fit(0,"--block",file("subject.tsv",BLOCK),"--correlation","0.25",
                "--weights",file("weights.tsv",Y),"--trend","true","--test","treat","--lfc","0.25");
        assertEquals(.25,Double.parseDouble(summary(out)[4]));
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(13,rows.size());
        assertTrue(rows.get(1).endsWith("\tNA\tNA"));
        assertFalse(Files.exists(out.resolve("joint.tsv")));
        assertFalse(Files.exists(out.resolve("correlations.tsv")));
    }

    @Test void independentFallbackIsNotCountedAsFitted() throws IOException {
        String all = "sample\tblock\na\ta\nb\tb\nc\tc\nd\td\ne\te\nf\tf\ng\tg\nh\th\n";
        var out = fit(0,"--block",file("unpaired.tsv",all));
        var row = Files.readAllLines(out.resolve("block.tsv")).get(1).split("\\t");
        assertEquals("0",row[6]);
        assertEquals("0",row[7]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Check pairing"));
    }

    @Test void omittingBlocksPreservesIndependentOutput() throws IOException {
        var old = fit(0);
        assertFalse(Files.exists(old.resolve("block.tsv")));
        assertFalse(Files.exists(old.resolve("correlations.tsv")));
        var zero = fit(0,"--block",file("subject.tsv",BLOCK),"--correlation","0");
        for (String name : List.of("results.tsv","variance.tsv","joint.tsv")) {
            var base = Files.readAllLines(old.resolve(name));
            var same = Files.readAllLines(zero.resolve(name));
            assertEquals(base.size(),same.size());
            assertEquals(base.get(0),same.get(0));
            for (int i = 1; i < base.size(); i++) {
                String[] left = base.get(i).split("\t",-1), right = same.get(i).split("\t",-1);
                assertEquals(left.length,right.length);
                for (int j = 0; j < left.length; j++) {
                    if (!left[j].equals(right[j]))
                        assertEquals(Double.parseDouble(left[j]), Double.parseDouble(right[j]), 1e-9);
                }
            }
        }
    }

    @Test void blockAlignmentAndMissingFilesNeverPublishPartialFits() throws IOException {
        fit(3,"--block",root.resolve("missing.tsv").toString());
        for (String invalid : List.of(BLOCK.replace("sample\tblock","sample\tgroup"),
                BLOCK.replace("a\tone\nb\ttwo","b\ttwo\na\tone"), BLOCK.replace("c\tthree","c\t"),
                BLOCK.replace("g\tthree","g\t  "), BLOCK.replace("f\ttwo","b\ttwo"),
                BLOCK.replace("h\tfour\n",""), BLOCK+"i\tfive\n", BLOCK.replace("a\tone","a\tone\textra")))
            fit(2,"--block",file("invalid.tsv",invalid));
    }

    @Test void invalidPoliciesAndPrecisionWeightsFailBeforePublication() throws IOException {
        String block = file("subject.tsv",BLOCK);
        fit(2,"--correlation",".1");
        fit(2,"--trim",".1");
        fit(2,"--block",block,"--correlation","0","--trim",".2");
        for (String rho : List.of("NaN","1","-1","1.1","bad"))
            fit(2,"--block",block,"--correlation",rho);
        for (String trim : List.of("NaN","-0.01","0.51"))
            fit(2,"--block",block,"--trim",trim);
        fit(2,"--block",block,"--correlation",".25","--weights",
                file("tiny.tsv",Y.replace("f1\t1\t", "f1\t1e-16\t")));
    }
}
