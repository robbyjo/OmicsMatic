/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;

class RegenieImputationTest extends RegenieDosageFixture {
    private Path qc(boolean withSample, boolean bySnpId) throws Exception {
        String folder = "qc" + (++serial);
        Path out = dir.resolve(folder), list = dir.resolve(folder + ".tsv");
        Path omit = dir.resolve(folder + ".omit"), mfi = dir.resolve(folder + ".mfi");
        Files.writeString(omit, (withSample ? "i0" : "F_i0") + "\n");
        Files.writeString(list, "chrom\tbgen\tmfi\n1\t" + bgen.getFileName() + "\t" + mfi.getFileName() + "\n");
        var rows = new StringBuilder();
        if (bySnpId) {
            rows.append("one shared 101 A G 0.2 A 0.8\ntwo shared 102 A G 0.3 A 0.9\n");
        } else {
            int i = 0;
            for (String id : List.of("fraction", "uncertain", "empty", "fixed", "border", "certain")) {
                String info = i == 0 ? "0.70" : i == 1 ? "0.700000000000000001" : "0.93";
                rows.append("variant ").append(id).append(" ").append(4000000 + i++).append(" AT A NA A ")
                        .append(info).append('\n');
            }
        }
        Files.writeString(mfi, rows);
        var flags = new ArrayList<>(List.of("qc", "--input", list.toString(), "--profile", "p250-ukb",
                "--id-field", bySnpId ? "snpid" : "rsid", "--omit", omit.toString(), "--out", out.toString()));
        if (withSample) flags.addAll(List.of("--sample", sample.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(0, ImputedPanelCli.run(flags.toArray(String[]::new), log, log), bytes::toString);
        }
        return out;
    }

    @Test void panelInfoUsesPublishedDecimalsAndPrecedesModelAndMacFilters() throws Exception {
        Path qc = qc(true, false);
        Path out = run(0, true, false, "--panel-qc", qc.toString());
        assertEquals("PANEL_QC", record(out, "excluded", "fraction").get("REASON"));
        assertEquals("PANEL_QC", record(out, "excluded", "empty").get("REASON"));
        assertEquals("info", record(out, "panel-selection", "fraction").get("PANEL_DECISION"));
        var entry = record(out, "panel-selection", "uncertain");
        assertEquals("0.700000000000000001", entry.get("PANEL_INFO"));
        assertTrue(Double.parseDouble(entry.get("TRAIT_INFO")) < 0);
        assertEquals("15", record(out, "results", "uncertain").get("N"));
        assertEquals("15", record(out, "dosages", "certain").get("N_OBSERVED"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("PANEL QC"));
        Path both = run(0, true, false, "--panel-qc", qc.toString(), "--info-gt", "0");
        assertEquals("LOW_INFO", record(both, "excluded", "uncertain").get("REASON"));
    }

    @Test void maskPrecedesCovariatesAndSexRestriction() throws Exception {
        Path qc = qc(true, false);
        Path out = run(0, true, true, "--panel-qc", qc.toString(), "--sex-specific", "male", "--test", "dominant");
        assertEquals("7", record(out, "results", "certain").get("N"));
        assertEquals("DOM", record(out, "inheritance", "certain").get("TEST"));
        assertEquals("7", record(out, "inheritance", "certain").get("N_OBSERVED"));
    }

    @Test void embeddedPairsAlignByTheirOriginalKeys() throws Exception {
        Path qc = qc(false, false);
        Path out = run(0, false, false, "--panel-qc", qc.toString());
        assertEquals("15", record(out, "results", "certain").get("N"));
    }

    @Test void snpidSelectionRetainsRepeatedRsidsAndBindsAllTablesToTheSameKey() throws Exception {
        bgen = dir.resolve("duplicate.bgen");
        var records = List.of(new BgenLayout2.Variant("one", "shared", "1", 101, "A", "G"),
                new BgenLayout2.Variant("two", "shared", "1", 102, "A", "G"));
        BgenLayout2.write(bgen, ids, records, "", 8, "zlib", false, (j, block) -> {
            for (int i = 0; i < ids.size(); i++) {
                if ((i+j) % 2 == 0) block.add(1, 0, 0);
                else block.add(0, 0, 1);
            }
        });
        run(2, true, false);
        Path out = run(0, true, false, "--panel-qc", qc(true, true).toString(), "--test", "recessive");
        for (String id : List.of("one", "two")) {
            assertEquals("shared", record(out, "panel-selection", id).get("RSID"));
            for (String name : List.of("dosages", "inheritance", "results"))
                assertEquals(id, record(out, name, id).get("ID"));
        }
    }

    @Test void rejectReplacedInputsAndChangedSelectionWithoutExposingPartialTables() throws Exception {
        Path qc = qc(true, false);
        Path original = bgen;
        write("02");
        run(2, true, false, "--panel-qc", qc.toString());
        bgen = original;
        String ox = Files.readString(sample);
        Files.writeString(sample, ox.replace("F i1 0 2", "F i1 0 1"));
        run(2, true, false, "--panel-qc", qc.toString());
        Files.writeString(sample, ox);
        for (String item : List.of("keep.tsv", "extract.txt", "samples.tsv", "variants.tsv", "panel-bridge.tsv", "analysis-status.json")) {
            Path file = qc.resolve(item);
            String body = Files.readString(file);
            Files.writeString(file, body + "\n");
            Path failed = run(2, true, false, "--panel-qc", qc.toString());
            assertFalse(Files.exists(failed.resolve("panel-selection.tsv")));
            Files.writeString(file, body);
        }
        run(3, true, false, "--panel-qc", dir.resolve("missing").toString());
    }

    @Test void strictPosteriorCutoffExcludesEqualityAndRejectsConflictingSettings() throws Exception {
        Path first = run(0, false, false);
        String info = record(first, "dosages", "fraction").get("INFO");
        Path strict = run(0, false, false, "--info-gt", info);
        assertEquals("LOW_INFO", record(strict, "excluded", "fraction").get("REASON"));
        Path inclusive = run(0, false, false, "--min-info", info);
        assertEquals("15", record(inclusive, "results", "fraction").get("N"));
        run(2, false, false, "--info-gt", "0.7", "--min-info", "0.6");
        run(2, false, false, "--info-gt", "NaN");
        run(2, false, false, "--info-gt", "-0.1");
        run(2, false, false, "--info-gt", "1.01");
        run(2, false, false, "--info-gt", "1");
    }
}
