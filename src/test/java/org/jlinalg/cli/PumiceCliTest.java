/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PumiceCliTest {
    @TempDir Path dir;
    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, PumiceCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }
    private String write(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }
    @Test void selectFirstMinimumAcrossRegions() throws Exception {
        String cv = write("cv","gene_id\ttype\tregion\tpenalty\tcvm_v\n"
                + "g2\t250\tA\t1\t3\ng1\tloop\tB\t7\t2\ng1\ttad\tC\t2\t1\n"
                + "g1\tloop\tD\t3\t1\ng2\t1000\tE\tNA\t0\n");
        Path out = check(0,"select","--cv",cv);
        assertEquals(List.of("gene_id\ttype\tregion\tpenalty\tcvm_v","g1\ttad\tC\t2\t1.0","g2\t250\tA\t1\t3.0"),
                Files.readAllLines(out.resolve("selected.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Excluded 1"));
    }
    @Test void predictUsesTrainingCenterAndScale() throws Exception {
        String x = write("x","snp\toverlap\ta\tb\nv2\t0\t2\t1\nv1\t1\tNA\t0.5\n");
        String b = write("b","gene_id\tsnp\tweight\tcenter\tscale\tbaseline\ng\tv1\t2\t1\t0.5\t8\ng\tv2\t-1\t1\t1\t8\n");
        Path out = check(0,"predict","--dosages",x,"--weights",b);
        assertEquals(List.of("gene_id\tsample\tprediction","g\ta\t7.0","g\tb\t6.0"),
                Files.readAllLines(out.resolve("predictions.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 missing"));
    }
    @Test void missingDosageRowIsNotImputed() throws Exception {
        String x = write("x","snp\toverlap\ta\nv2\t1\t1\n");
        String b = write("b","gene_id\tsnp\tweight\tcenter\tscale\tbaseline\ng\tv1\t2\t1\t0.5\t8\n");
        check(2,"predict","--dosages",x,"--weights",b);
    }
    @Test void rejectsNegativeLoss() throws Exception {
        check(2,"select","--cv",write("cv","gene_id\ttype\tregion\tpenalty\tcvm_v\ng\tloop\tA\t2\t-1\n"));
    }
    @Test void unavailableInputIsSkipped() throws Exception {
        check(3,"select","--cv",dir.resolve("missing").toString());
    }
}
