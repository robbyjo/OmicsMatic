/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class VariantMapsCliTest {
    @TempDir Path dir;

    private void check(int expected,String needle,String groups,String areas,String min) throws IOException {
        Path g = Files.writeString(dir.resolve("groups.tsv"),"region\tvariant\tpeople\taf\n"+groups);
        Path a = Files.writeString(dir.resolve("areas.tsv"),"country\tregion\n"+areas);
        Path dst = dir.resolve("out");
        var args = new String[]{"plot","--groups",g.toString(),"--areas",a.toString(),"--min-n",min,
                "--rscript",dir.resolve("no-R").toString(),"--out",dst.toString()};
        var stream = new ByteArrayOutputStream();
        try (var log = new PrintStream(stream)) {
            assertEquals(expected,VariantMapsCli.run(args,log,log),stream::toString);
        }
        String text = stream.toString();
        assertTrue(text.contains(needle),text);
        assertTrue(text.contains(expected==3 ? "SKIP3" : "FAIL2"),text);
        assertTrue(Files.exists(dst.resolve("WARNINGS.md")));
        assertTrue(Files.exists(dst.resolve("analysis-status.json")));
        try (var files = Files.list(dst)) {
            assertFalse(files.anyMatch(f -> f.toString().matches(".*\\.(tsv|png|geojson|R)")));
        }
    }

    @Test void thresholdIsInclusiveAndMissingBackendSkips() throws IOException {
        check(3,"Cannot start","A\tv1\t200\t0\nB\tv1\t199\t0.01\n","Sweden\tA\nFinland\tB\n","200");
    }

    @Test void repeatedCountry() throws IOException {
        check(2,"Duplicate Sweden","A\tv1\t500\t0.5\nB\tv1\t600\t0.2\n","Sweden\tA\nSweden\tB\n","200");
    }

    @Test void oneVariantOnly() throws IOException {
        check(2,"one variant","A\tv1\t500\t0.5\nB\tv2\t600\t0.2\n","Sweden\tA\nFinland\tB\n","200");
    }

    @Test void invalidFrequency() throws IOException {
        check(2,"frequency fraction","A\tv1\t400\t1.25\n","Sweden\tA\n","200");
    }

    @Test void emptyAfterFiltering() throws IOException {
        check(2,"No regions meet","A\tv1\t99\t1\n","Sweden\tA\n","100");
    }

    @Test void noGeometryAssignment() throws IOException {
        check(2,"at least one country","A\tv1\t250\t0.2\nB\tv1\t205\t1\n","Sweden\tA\n","200");
    }

    @Test void repeatedRegion() throws IOException {
        check(2,"Repeated region","A\tv1\t500\t0.1\nA\tv1\t500\t0.1\n","Sweden\tA\n","200");
    }
}
