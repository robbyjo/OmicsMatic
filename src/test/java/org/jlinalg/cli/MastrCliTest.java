/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MastrCliTest {
    @TempDir Path dir;
    private static final String META = "cell\tpatient\na\ty\nb\tx\nc\tx\nd\ty\n";

    private String save(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }

    private Path check(int expected, String... opts) throws IOException {
        Path out = dir.resolve("out");
        var args = new ArrayList<>(List.of("pseudobulk"));
        args.addAll(List.of(opts));
        args.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,MastrCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")),bytes::toString);
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"),bytes::toString);
            try (var paths = Files.list(out)) {
                assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void paperThresholdIsStrictlyAboveFifty() throws IOException {
        var meta = new StringBuilder("cell\tsubject");
        var head = new StringBuilder("gene");
        for (int i=0; i<153; i++) {
            meta.append("\nc").append(i).append('\t').append(i<50 ? "a" : i<101 ? "b" : "c");
            head.append("\tc").append(i);
        }
        Path out = check(0,"--cells",save("cells",meta.toString()),"--counts",
                save("wide",head+"\nx"+"\t1".repeat(153)+"\ny"+"\t2".repeat(153)));
        assertEquals(List.of("gene\tb_1\tc_1","x\t51\t52","y\t102\t104"),
                Files.readAllLines(out.resolve("pseudobulk.tsv")));
        assertEquals(50,Files.readAllLines(out.resolve("membership.tsv")).stream()
                .filter(x -> x.endsWith("\tbelow_minimum")).count());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Excluded 50"));
    }

    @Test void matchesRRejectionSamplingAndInteractionOrder() throws IOException {
        var cells = new StringBuilder("cell\tsubject\tcell_type");
        var head = new StringBuilder("gene");
        var values = new StringBuilder("g1");
        for (int i=1; i<=20; i++) {
            cells.append("\nc").append(i).append(i<=10 ? "\tp2" : "\tp1").append(i<=16 ? "\tB" : "\tA");
            head.append("\tc").append(i);
            values.append('\t').append(3*i-2);
        }
        Path out = check(0,"--cells",save("cells",cells.toString()),"--counts",save("counts",head+"\n"+values+"\ng2"+"\t1".repeat(20)),
                "--min-cells","3","--max-cells","5","--seed","42");
        assertEquals(List.of("gene\tp1.A_1\tp1.B_1\tp2.B_1\tp2.B_2","g1\t214\t154\t46\t58","g2\t4\t4\t4\t4"),
                Files.readAllLines(out.resolve("pseudobulk.tsv")));
        var members = Files.readAllLines(out.resolve("membership.tsv"));
        assertEquals("c2\tp2.B_1\t1\tretained",members.get(2));
        assertEquals("c6\tp2.B_2\t1\tretained",members.get(6));
        assertEquals("c15\tp1.B_1\t1\tretained",members.get(15));
    }

    @Test void sparseColumnsCountImplicitZerosInMean() throws IOException {
        Path out = sparse(0,"1 1 4\n2 1 2\n1 3 3\n2 4 7\n");
        assertEquals(List.of("gene\tx_1\ty_1","g1\t1.5\t2.0","g2\t0.0\t4.5"),Files.readAllLines(out.resolve("pseudobulk.tsv")));
    }

    private Path sparse(int code, String body) throws IOException {
        return check(code,"--cells",save("cells",META),"--genes",save("genes","gene\ng1\ng2\n"),
                "--matrix",save("matrix","%%MatrixMarket matrix coordinate integer general\n% comment\n2 4 4\n"+body),
                "--min-cells","2","--fun","mean");
    }

    @Test void naMeansUseObservedCellsBeforeScaling() throws IOException {
        Path out = check(0,"--cells",save("cells",META),"--counts",save("counts",
                "gene\ta\tb\tc\td\nG\t2\tNA\tNA\tNA\nH\t3\t0\t4\t4\n"),"--min-cells","2","--fun","mean","--scale","2");
        assertEquals(List.of("gene\tx_1\ty_1","G\tNaN\t4.0","H\t4.0\t7.0"),Files.readAllLines(out.resolve("pseudobulk.tsv")));
    }

    @Test void duplicateCoordinatesInvalidateAllOutputs() throws IOException {
        sparse(2,"1 1 4\n1 1 2\n1 3 3\n2 4 7\n");
    }

    @Test void failsOnOrderMismatch() throws IOException {
        check(2,"--cells",save("cells",META),"--counts",save("counts",
                "gene\tb\ta\tc\td\nG\t2\t1\t3\t4\nH\t3\t0\t4\t4\n"),"--min-cells","2");
    }

    @Test void skipsMissingInput() throws IOException {
        check(3,"--cells",save("cells",META),"--counts",dir.resolve("absent").toString());
    }

    @Test void rejectsAmbiguousGroupNames() throws IOException {
        check(2,"--cells",save("cells","cell\tx\ty\na\tA.B\tC\nb\tA.B\tC\nc\tA\tB.C\nd\tA\tB.C\n"),
                "--counts",save("counts","gene\ta\tb\tc\td\nG\t2\t1\t3\t4\nH\t3\t0\t4\t4\n"),"--min-cells","2");
    }

    @Test void failsClosedOnSinglePseudobulk() throws IOException {
        check(2,"--cells",save("cells",META.replace("y","x")),"--counts",
                save("counts","gene\ta\tb\tc\td\nG\t2\t1\t3\t4\nH\t3\t0\t4\t4\n"),"--min-cells","2");
    }
}
