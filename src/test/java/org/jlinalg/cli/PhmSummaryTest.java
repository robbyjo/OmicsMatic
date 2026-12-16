/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PhmSummaryTest {
    @TempDir Path temp;

    private List<Map<String,String>> summarize(String text, Map<String,String> opts) throws Exception {
        Path input = Files.createTempFile(temp, "effects", ".tsv");
        Files.writeString(input, text);
        Map<String,String> options = new HashMap<>(opts);
        options.put("input", input.toString());
        Path out = Files.createTempDirectory(temp, "output");
        PhmSummary.run(options, out, new HashMap<>(), new ArrayList<>());
        try (var result = PhmTables.open(out.resolve("summary.tsv"), "cell_type")) {
            return result.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    @Test void groupedTiesAndSuppliedPWithoutStandardErrors() throws Exception {
        String text = "trait\ttissue\tcell_type\tlog_or\tp_value\nA\tx\tu\t-1\t0.05\n"
                + "A\tx\tv\t2\t0.05\nA\ty\tu\t1\t0.1\nB\tx\tu\t1\t1\n";
        var r = summarize(text, Map.of("by","trait,tissue","p-source","reported"));
        assertEquals("0.05", r.get(1).get("fdr"));
        assertEquals("false", r.get(0).get("positive_significant"));
        assertEquals("false", r.get(2).get("significant"));
        assertEquals("NA", r.get(0).get("lower_95"));
        assertEquals("NA", r.get(0).get("wald_p"));
    }

    @Test void waldAndSuppliedSourcesCanBeComparedIndependently() throws Exception {
        String x="cell_type\tlog_or\tstd_error\tp_value\na\t2\t1\t0.12\nb\t0\t1\t1\n";
        var r=summarize(x,Map.of());
        assertEquals(.0455002638963584,Double.parseDouble(r.get(0).get("wald_p")),1e-13);
        assertEquals(.0910005277927168,Double.parseDouble(r.get(0).get("fdr")),1e-13);
        assertEquals(.04,Double.parseDouble(r.get(0).get("lower_95")),1e-12);
        assertEquals("0.12",r.get(0).get("reported_p"));
        var s=summarize(x,Map.of("p-source","reported","by","none"));
        assertEquals("0.24",s.get(0).get("fdr"));
        assertEquals("reported",s.get(0).get("p_source"));
    }

    @Test void rejectsBadFamiliesReplicatesAndMissingPSource() {
        String h="cell_type\tlog_or\tstd_error\na\t1\t2\n";
        assertThrows(Exception.class,()->summarize(h,Map.of("by","unknown")));
        assertThrows(Exception.class,()->summarize(h+"a\t1\t2\n",Map.of()));
        assertThrows(Exception.class,()->summarize(h,Map.of("p-source","reported")));
        assertThrows(Exception.class,()->summarize(h.replace("1\t2","1\t0"),Map.of()));
    }
}
