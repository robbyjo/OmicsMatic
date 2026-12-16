/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PgrmCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, PgrmCli.run(options.toArray(String[]::new),log,log), bytes::toString);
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

    private Path summarize(int code, String rows) throws Exception {
        Path in = Files.writeString(dir.resolve("input.tsv"),
                "assoc_ID\tphecode\tcategory_string\trep\tpowered\tPower\n" + rows);
        return check(code,"summarize","--input",in.toString());
    }

    @Test void missingPowerContributesOnlyToUnadjustedRate() throws Exception {
        Path o = summarize(0,"a\t010.1\tX\t1\t1\t0.80\nb\t010.1\tX\t1\t0\tNA\nc\t010.2\tY\t0\t0\t0.2\n");
        var rows = Files.readAllLines(o.resolve("rates.tsv"));
        assertEquals(6,rows.size());
        var v = rows.get(1).split("\t");
        assertEquals(2.0/3,Double.parseDouble(v[4]),1e-14);
        assertEquals(1.0,Double.parseDouble(v[7]));
        assertEquals(1.0/3,Double.parseDouble(v[8]),1e-14);
        assertEquals("2",v[9]);
        assertEquals("1",v[10]);
        assertEquals(1.0,Double.parseDouble(v[12]));
        assertTrue(rows.get(3).startsWith("phecode\t010.1\t2\t2\t"));
        assertTrue(rows.get(5).contains("\tNaN\t"));
    }

    @Test void zeroDenominatorsAndProvidedIndicatorAreRetained() throws Exception {
        Path o = summarize(0,"a\t12\tX\t1\t0\t0\nb\t13\tX\t0\t0\t0.9\n");
        String text = Files.readString(o.resolve("rates.tsv"));
        assertTrue(text.contains("Infinity"));
        assertTrue(text.contains("NaN"));
        assertTrue(Files.readString(o.resolve("WARNINGS.md")).contains("supplied flags"));
    }

    @Test void badFlag() throws Exception { summarize(2,"a\t2\tX\t2\t0\t0.5\n"); }
    @Test void badPower() throws Exception { summarize(2,"a\t2\tX\t1\t0\t1.1\n"); }
    @Test void empty() throws Exception { summarize(2,""); }
    @Test void noInput() throws Exception { check(3,"summarize","--input",dir.resolve("absent").toString()); }

    private void evaluate(int code, String odds) throws Exception {
        var p = Files.writeString(dir.resolve("test.tsv"),
                "SNP\tphecode\tcases\tcontrols\todds_ratio\tP\tL95\tU95\n1:5:A:G\t010\t10\t11\t"
                        + odds + "\t0.03\t0.6\t1.4\n");
        check(code,"evaluate","--input",p.toString(),"--build","hg38","--ancestry","ALL",
                "--rscript",dir.resolve("absent.exe").toString());
    }

    @Test void missingExecutable() throws Exception { evaluate(3,"1"); }
    @Test void invalidInterval() throws Exception { evaluate(2,"2"); }
}
