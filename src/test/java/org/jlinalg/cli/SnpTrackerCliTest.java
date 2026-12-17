/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SnpTrackerCliTest {
    @TempDir Path dir;

    @BeforeEach void setup() throws IOException {
        file("gwas.tsv","snp\tbeta\nrs45\t-0.1\n30\t0.2\nrs20\t0.4\n");
        file("m.gz","45\t44\t0\t0\t0\t0\t\t0\n30\t10\t0\t0\t0\t0\t11\t0\n44\t10\t0\t0\t0\t0\t\t0\n");
        file("h","20\t0\t0\t0\tDeleted\n11\t0\t0\t0\tRe-activated\n");
        file("c","10\t1\t0\n11\tY\t123\n");
    }

    private void file(String name, String body) throws IOException {
        try (var f = Files.newOutputStream(dir.resolve(name));
             var out = name.endsWith(".gz") ? new GZIPOutputStream(f) : f) {
            out.write(body.getBytes(UTF_8));
        }
    }

    private Path execute(int code) throws IOException {
        Path dest = dir.resolve("out");
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            int result = SnpTrackerCli.run(new String[]{"update","--id-column","snp",
                    "--input",dir.resolve("gwas.tsv").toString(),"--merge",dir.resolve("m.gz").toString(),
                    "--history",dir.resolve("h").toString(),"--coordinates",dir.resolve("c").toString(),
                    "--out",dest.toString()},console,console);
            assertEquals(code,result,log.toString(UTF_8));
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            assertFalse(Files.exists(dest.resolve("updated.tsv")));
            assertFalse(Files.exists(dest.resolve("excluded.tsv")));
            assertTrue(log.toString(UTF_8).contains(code==3?"SKIP3":"FAIL2"));
        }
        return dest;
    }

    @Test void chainAndCurrentOverridePreserveInputAndUseOneBasedCoordinates() throws IOException {
        Path dest = execute(0);
        assertEquals(List.of("updated_chr\tupdated_rsid\tupdated_bp\tsnp\tbeta",
                "1\trs10\t1\trs45\t-0.1","Y\trs11\t124\t30\t0.2"),
                Files.readAllLines(dest.resolve("updated.tsv")));
        assertEquals(List.of("input_row\tresolved_rsid\treason\tsnp\tbeta",
                "3\trs20\tDeleted\trs20\t0.4"), Files.readAllLines(dest.resolve("excluded.tsv")));
        String manifest = Files.readString(dest.resolve("manifest.yaml"));
        for (String key : List.of("input","merge","history","coordinates"))
            assertTrue(manifest.contains(key+"_sha256"));
    }

    @Test void aliasesDroppedButDuplicateDirectRowsRetainedAndLastPlacementWins() throws IOException {
        file("gwas.tsv","snp\n45\n44\nrs11\nrs11\n30\n");
        file("c","10\t1\t0\n11\tY\t123\n11\tX\t6\n");
        Path dest=execute(0);
        assertEquals(List.of("updated_chr\tupdated_rsid\tupdated_bp\tsnp",
                "X\trs11\t7\trs11","X\trs11\t7\trs11"), Files.readAllLines(dest.resolve("updated.tsv")));
        assertEquals(List.of("input_row\tresolved_rsid\treason\tsnp",
                "1\trs10\tDuplicatedRs\t45","2\trs10\tDuplicatedRs\t44","5\trs11\tDuplicatedRs\t30"),
                Files.readAllLines(dest.resolve("excluded.tsv")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("last placement"));
    }

    @Test void allDroppedIsExplicitAndRetainsReasons() throws IOException {
        file("c","10\tMulti\t0\n11\tX\t\n");
        Path dest = execute(0);
        assertEquals(1,Files.readAllLines(dest.resolve("updated.tsv")).size());
        assertEquals(List.of("1\trs10\tchr_Multi\trs45\t-0.1","2\trs11\tNoCoord\t30\t0.2",
                "3\trs20\tDeleted\trs20\t0.4"),Files.readAllLines(dest.resolve("excluded.tsv")).subList(1,4));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("NO MAPPED VARIANTS"));
    }

    @Test void missingResourceSkips() throws IOException {
        Files.delete(dir.resolve("h"));
        execute(3);
    }

    @Test void cycleRejected() throws IOException {
        file("m.gz","45\t44\t0\t0\t0\t0\t44\n44\t45\t0\t0\t0\t0\t45\n");
        assertTrue(Files.readString(execute(2).resolve("WARNINGS.md")).contains("Cycle"));
    }

    @Test void repeatedMergeSourceRejected() throws IOException {
        file("m.gz","45\t44\t0\t0\t0\t0\t44\n45\t43\t0\t0\t0\t0\t43\n");
        assertTrue(Files.readString(execute(2).resolve("WARNINGS.md")).contains("Repeated source"));
    }

    @Test void overflowRejected() throws IOException {
        file("c","10\tX\t2147483647\n");
        execute(2);
    }

    @Test void malformedIdentifierRejected() throws IOException {
        file("gwas.tsv","snp\nrs1e5\n");
        execute(2);
    }

    @Test void outputHeaderCollisionRejected() throws IOException {
        file("gwas.tsv","snp\tresolved_rsid\nrs10\trs11\n");
        execute(2);
    }
}
