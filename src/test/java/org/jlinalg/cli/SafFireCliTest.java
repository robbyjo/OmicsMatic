/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SafFireCliTest {
    @TempDir Path root;
    static final String HEADER = "#reference_name\treference_start\treference_end\treference_length\tstrand\t"
            + "query_name\tquery_start\tquery_end\tquery_length\tperID_by_events\tmatches\tmismatches\n";
    static final String FIRST = "R\t10\t30\t100\t+\tQ\t20\t40\t120\t95\t19\t1\n";
    static final String SECOND = "R\t50\t90\t100\t-\tQ\t60\t70\t120\t99\t9\t1\n";
    static final String OTHER = "R\t4\t14\t100\t+\tB\t1\t11\t15\t97\t9\t1\n";

    private Path run(int status, String body, String... flags) throws Exception {
        var input = root.resolve("test.tsv.gz");
        if (body != null) try (var gz = new GZIPOutputStream(Files.newOutputStream(input))) {
            gz.write((HEADER + body).getBytes(StandardCharsets.UTF_8));
        }
        var dir = root.resolve("out");
        var args = new ArrayList<>(List.of("plot","--input",input.toString(),"--out",dir.toString()));
        args.addAll(List.of(flags));
        var bytes = new ByteArrayOutputStream();
        var log = new PrintStream(bytes);
        assertEquals(status, SafFireCli.run(args.toArray(String[]::new),log,log), bytes.toString());
        assertTrue(Files.exists(dir.resolve("manifest.yaml")));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":" + status));
        if (status != 0) {
            String reason = status == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(reason));
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(reason));
            for (String file : List.of("plot.svg", "ribbons.tsv", "tracks.tsv", "summary.tsv"))
                assertFalse(Files.exists(dir.resolve(file)));
        } else {
            var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("plot.svg").toFile());
            assertEquals("svg", doc.getDocumentElement().getTagName());
        }
        return dir;
    }

    private List<String[]> ribbons(Path dir) throws Exception {
        try (var table = AnalysisFileSupport.open(dir.resolve("ribbons.tsv"), "row", "query", "color")) {
            return table.stream().map(r -> r.toList().toArray(String[]::new)).toList();
        }
    }

    @Test void weightedOffsetsOrientationAndScale() throws Exception {
        var dir = run(0, FIRST + SECOND + OTHER, "--from","0","--to","100");
        var rows = ribbons(dir);
        assertEquals(3, rows.size());
        var a = rows.get(0);
        var b = rows.get(1);
        // Per-track centering uses query widths 20 and 10, independent of orientation.
        assertEquals(-5, Double.parseDouble(a[2]));
        assertEquals(152, Double.parseDouble(a[3]), 1e-11);
        assertEquals(208, Double.parseDouble(a[5]), 1e-11);
        assertEquals(768, Double.parseDouble(b[5]), 1e-11);
        assertEquals(656, Double.parseDouble(b[6]), 1e-11);
        assertEquals("40.0", a[7]);
        assertEquals("60.0", rows.get(2)[7]);
        assertEquals("413.0", a[9]);
        assertEquals("363.0", b[9]);
        assertEquals("#2081f9", a[10]);
        assertEquals("#f99820", b[10]);
        assertEquals("0.5", a[11]);
        assertEquals("0.7", b[11]);
        assertEquals("B", Files.readAllLines(dir.resolve("tracks.tsv")).get(1).split("\t")[0]);
        assertFalse(Files.exists(dir.resolve("WARNINGS.md")));
    }

    @Test void singleQueryAndConstantIdentity() throws Exception {
        var a = ribbons(run(0, FIRST + OTHER,"--query","Q")).get(0);
        assertEquals("60.0",a[7]);
        assertEquals("388.0",a[9]);
        assertEquals(0.6, Double.parseDouble(a[11]));
        assertEquals(40 + 1120*10.0/1_000_040, Double.parseDouble(a[3]), 1e-11);
    }

    @ParameterizedTest @ValueSource(strings={"NA", "0", ""})
    void upstreamFallbackIsExplicit(String replacement) throws Exception {
        var d = run(0,FIRST.replace("95",replacement));
        assertEquals("100.0",ribbons(d).get(0)[8]);
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("100%"));
    }

    @Test void excludedObservations() throws Exception {
        var d = run(0,FIRST + FIRST.replace("95","0.0") + FIRST.replace("19\t1","0\t0")
                + FIRST.replace("30","11") + FIRST.replace("40","21"));
        assertEquals(1, ribbons(d).size());
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("Excluded 4"));
    }

    @Test void lowIdentityDoesNotChangeTheReportedNumber() throws Exception {
        var d = run(0,FIRST.replace("95","85") + SECOND);
        assertTrue(Double.parseDouble(ribbons(d).get(0)[9]) > 413);
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("off-scale"));
    }

    @Test void windowPaddingAndUnchangedIdentityDomain() throws Exception {
        String wide = FIRST.replace("\t100\t", "\t40000000\t");
        String outside = SECOND.replace("\t50\t90\t100\t", "\t10000091\t10000100\t40000000\t");
        var d = run(0,wide + outside,"--from","0","--to","90");
        assertEquals(1, ribbons(d).size());
        assertEquals("0.5",ribbons(d).get(0)[11]);
        assertEquals("-10.0",ribbons(d).get(0)[2]);
    }

    @Test void mixedReferenceNeedsSelection() throws Exception {
        run(2, FIRST + SECOND.replace("R", "X"));
    }

    @Test void unselectedReferenceExcluded() throws Exception {
        var d = run(0,FIRST + SECOND.replace("R", "X"),"--reference","X");
        assertEquals("2",ribbons(d).get(0)[0]);
    }

    @Test void ambiguousQueryLength() throws Exception { run(2,FIRST + SECOND.replace("120","125")); }
    @Test void missingInput() throws Exception { run(3,null); }
    @Test void badWindow() throws Exception { run(2,FIRST,"--from","40","--to","90"); }
    @Test void incompleteWindow() throws Exception { run(2,FIRST,"--from","0"); }
    @Test void invalidBounds() throws Exception { run(2,FIRST.replace("\t30\t","\t120\t")); }
    @Test void rejectedMarkup() throws Exception { run(2,FIRST.replace("Q","<script>")); }
    @Test void invalidStrand() throws Exception { run(2,FIRST.replace("+",".")); }
    @Test void onlyEmptyRows() throws Exception { run(2,FIRST.replace("19\t1","0\t0")); }
    @Test void noRows() throws Exception { run(2,""); }
    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","-1","100.1"})
    void badIdentity(String value) throws Exception { run(2,FIRST.replace("95",value)); }
}
