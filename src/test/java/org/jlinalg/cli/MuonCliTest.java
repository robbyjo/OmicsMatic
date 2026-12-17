/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MuonCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, MuonCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }


    private Path counts(String data) throws IOException {
        return Files.writeString(dir.resolve("counts.tsv"),"cell\tpeak\tcount\n"+data);
    }

    @Test void frequencyUsesTotalCountAndZerosPreserveAxes() throws Exception {
        Path file = counts("a\tA\t3\na\tB\t1\nb\tA\t1\nc\tC\t0\n");
        Path out = check(0,"tfidf","--counts",file.toString());
        var rows = Files.readAllLines(out.resolve("tfidf.tsv"));
        assertEquals(4,rows.size());
        assertEquals(Math.log1p(7500)*Math.log1p(.75),Double.parseDouble(rows.get(1).split("\t")[2]),1e-13);
        assertEquals(List.of("peak","A","B","C"),Files.readAllLines(out.resolve("peaks.tsv")));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
    }

    @Test void truncatesAndPopulationScales() throws Exception {
        Path file = counts("a\tA\t1\nb\tB\t2\nc\tC\t3\n");
        Path out = check(0,"lsi","--counts",file.toString(),"--components","2");
        String[] s = Files.readAllLines(out.resolve("components.tsv")).get(1).split("\t");
        assertEquals(Math.log1p(10000)*Math.log1p(3)/Math.sqrt(2),Double.parseDouble(s[2]),1e-10);
        var z = Files.readAllLines(out.resolve("embeddings.tsv")).stream().skip(1).limit(3)
                .mapToDouble(r -> Double.parseDouble(r.split("\t")[2])).toArray();
        assertEquals(0,Arrays.stream(z).sum(),1e-12);
        assertEquals(3,Arrays.stream(z).map(x -> x*x).sum(),1e-12);
    }

    @Test void missing() throws Exception {
        check(3,"tfidf","--counts",dir.resolve("unknown").toString());
    }
    @Test void duplicate() throws Exception {
        check(2,"tfidf","--counts",counts("a\tA\t1\na\tA\t2\n").toString());
    }
    @Test void invalidFraction() throws Exception {
        check(2,"tfidf","--counts",counts("a\tA\t0.25\n").toString());
    }
    @Test void oversizedIntegerDoesNotRoundDown() throws Exception {
        check(2,"tfidf","--counts",counts("a\tA\t9007199254740993\n").toString());
    }
    @Test void tinyNegativeDoesNotUnderflowToZero() throws Exception {
        check(2,"tfidf","--counts",counts("a\tA\t1\na\tB\t-1e-600\n").toString());
    }
    @Test void impossibleRank() throws Exception {
        check(2,"lsi","--counts",counts("a\tA\t1\nb\tB\t2\n").toString(),"--components","2");
    }
    @Test void rejectsSingularInput() throws Exception {
        check(2,"lsi","--counts",counts("a\tA\t1\na\tB\t0\na\tC\t0\nb\tA\t1\nc\tA\t1\n").toString(),
                "--components","2");
    }
}
