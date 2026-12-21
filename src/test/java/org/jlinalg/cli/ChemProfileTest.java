/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ChemProfileTest {
    @TempDir Path tmp;
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> manifest = new LinkedHashMap<>();
    private static final String AREAS = "SAMPLE\tPEAK\tAREA\n";
    private static final String ASSIGNMENTS = "SAMPLE\tPEAK\tTRAIT\tCLASS\tMULTIPLIER\n";
    private static final String RATIOS = "TRAIT\tNUMERATOR\tDENOMINATOR\n";
    private static final String XY = "A\t1\t2\nA\t2\t8\n";
    private static final String LABELS = "A\t1\tx\tSFA\t1\nA\t2\ty\tSFA\t1\n";

    private String file(String name, String text) throws IOException {
        return Files.writeString(tmp.resolve(name), text).toString();
    }

    private void run(String areas, String labels, String ratios) throws IOException {
        var opts = new HashMap<String,String>();
        opts.put("areas", file("areas.tsv", AREAS + areas));
        opts.put("assignments", file("assignments.tsv", ASSIGNMENTS + labels));
        if (ratios != null) opts.put("ratios", file("ratios.tsv", RATIOS + ratios));
        ChemProfile.run(opts, tmp, manifest, warnings);
    }

    private Map<String,String> profile() throws IOException {
        var lines = Files.readAllLines(tmp.resolve("profiles.tsv"));
        assertEquals("SAMPLE\tTRAIT\tKIND\tVALUE", lines.remove(0));
        var result = new LinkedHashMap<String,String>();
        for (String line : lines) {
            String[] fields = line.split("\t");
            assertEquals(4, fields.length);
            assertNull(result.put(fields[0] + "/" + fields[1] + "/" + fields[2], fields[3]));
        }
        return result;
    }

    @Test void usesCompleteCorrectedTotalAndKeepsRatioDirection() throws IOException {
        run("A\t1\t10\nA\t2\t30\nA\t3\t10\nA\t4\t30\nA\t5\t20\nA\t6\t100\n",
                "A\t6\tstandard\tEXCLUDE\t4\nA\t1\tx\tSFA\t2\nA\t2\tx\tSFA\t1\n"
                + "A\t3\ty\tSFA\t1\nA\t4\tother-fat\tOTHER\t1\nA\t5\tz\tUFA\t0.5\n",
                "x/y\tx\ty\ny/x\ty\tx\n");
        var data = profile();
        assertEquals(8, data.size());
        assertEquals(50, Double.parseDouble(data.get("A/x/COMPONENT")));
        assertEquals(10, Double.parseDouble(data.get("A/y/COMPONENT")));
        assertEquals(10, Double.parseDouble(data.get("A/z/COMPONENT")));
        assertEquals(30, Double.parseDouble(data.get("A/other-fat/COMPONENT")));
        assertEquals(60, Double.parseDouble(data.get("A/SFA/CLASS")));
        assertEquals(10, Double.parseDouble(data.get("A/UFA/CLASS")));
        assertEquals(5, Double.parseDouble(data.get("A/x/y/RATIO")));
        assertEquals(0.2, Double.parseDouble(data.get("A/y/x/RATIO")));
        var lines = Files.readAllLines(tmp.resolve("corrected.tsv"));
        assertEquals(7, lines.size());
        assertEquals("SAMPLE\tPEAK\tTRAIT\tCLASS\tAREA\tMULTIPLIER\tCORRECTED\tINCLUDED\tTOTAL", lines.get(0));
        assertEquals("A\t5\tz\tUFA\t20\t0.5\t10.0\tTRUE\t100.0", lines.get(5));
        assertEquals("A\t6\tstandard\tEXCLUDE\t100\t4\t400\tFALSE\t100.0", lines.get(6));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("R049") && s.contains("OTHER")));
        for (String name : List.of("areas", "assignments", "ratios"))
            assertEquals(FollowupSupport.hash(tmp.resolve(name + ".tsv")), manifest.get(name + "_sha256"));
    }

    @Test void omitsIncompleteGroupAndRatioInsteadOfSubstitutingZero() throws IOException {
        run(XY + "B\t1\t15\nB\t3\t5\n", LABELS + "B\t1\tx\tSFA\t1\nB\t3\tz\tOTHER\t1\n",
                "xy\tx\ty\nyx\ty\tx\n");
        var data = profile();
        assertEquals(100, Double.parseDouble(data.get("A/SFA/CLASS")));
        assertEquals(75, Double.parseDouble(data.get("B/x/COMPONENT")));
        assertEquals("NA", data.get("A/z/COMPONENT"));
        assertEquals("NA", data.get("B/y/COMPONENT"));
        assertEquals("NA", data.get("B/SFA/CLASS"));
        assertEquals("NA", data.get("B/xy/RATIO"));
        assertEquals("NA", data.get("B/yx/RATIO"));
        assertEquals(5, manifest.get("missing_values"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("missing components")));
    }

    @Test void acceptsExtraAreaColumnsAndNoRatioFile() throws IOException {
        var opts = Map.of("areas", file("raw.tsv", "SAMPLE\tPEAK\tTIME\tAREA\nA\tp\t9.1\t2.8E5\n"),
                "assignments", file("labels.tsv", ASSIGNMENTS + "A\tp\t18:1\tOTHER\t1.2\n"));
        ChemProfile.run(opts, tmp, manifest, warnings);
        var data = profile();
        assertEquals(1, data.size());
        assertEquals(100, Double.parseDouble(data.get("A/18:1/COMPONENT")));
        assertFalse(manifest.containsKey("ratios_sha256"));
    }

    @Test void rejectsBrokenJoinsInBothDirections() {
        assertThrows(IOException.class, () -> run(XY + "A\t2\t4\n", LABELS, null));
        for (String bad : List.of("A\t1\tx\tSFA\t1\n", LABELS + "B\t2\ty\tSFA\t1\n",
                LABELS + "A\t1\tx\tSFA\t1\n", LABELS.replace("A\t2", "B\t2")))
            assertThrows(IOException.class, () -> run(XY, bad, null));
        assertFalse(Files.exists(tmp.resolve("profiles.tsv")));
        assertFalse(Files.exists(tmp.resolve("corrected.tsv")));
    }

    @Test void rejectsInconsistentMembershipIdentifiersAndEmptyTotal() {
        for (String bad : List.of("A\t1\tx\tSFA\t1\nA\t2\tx\tMUFA\t1\n", LABELS.replace("SFA", "x"),
                LABELS.replace("SFA", "EXCLUDE"), LABELS.replace("SFA", "exclude")))
            assertThrows(IOException.class, () -> run(XY, bad, null));
        assertThrows(IOException.class, () -> run(XY + "B\t1\t1\n", LABELS + "B\t1\tx\tOTHER\t1\n", null));
        assertThrows(IOException.class, () -> run(XY + "B\t1\t1\n", LABELS + "B\t1\tstd\tEXCLUDE\t1\n", null));
    }

    @Test void rejectsUnsafeCorrectionAndNonpositiveAreas() {
        for (String bad : List.of("0", "-1", "Inf", "NaN", "NA", "1e400", "1e-400")) {
            assertThrows(IOException.class, () -> run("A\t1\t" + bad + "\n", "A\t1\tx\tSFA\t1\n", null));
            assertThrows(IOException.class, () -> run("A\t1\t1\n", "A\t1\tx\tSFA\t" + bad + "\n", null));
        }
        assertThrows(IOException.class, () -> run("A\t1\t1e200\n", "A\t1\tx\tSFA\t1e200\n", null));
        assertThrows(IOException.class, () -> run("A\t1\t1e-200\n", "A\t1\tx\tSFA\t1e-200\n", null));
        assertThrows(IOException.class, () -> run("A\t1\t1e308\nA\t2\t1e308\n", LABELS, null));
    }

    @Test void checksRatiosAgainstComponentIdentifiersOnly() {
        for (String bad : List.of("", "r\tx\tmissing\n", "r\tx\tSFA\n", "r\tx\tx\n", "x\tx\ty\n",
                "SFA\tx\ty\n", "r\tx\ty\nr\ty\tx\n", "r\tx\ty\nrr\tr\ty\n"))
            assertThrows(IOException.class, () -> run(XY, LABELS, bad));
        assertThrows(IOException.class, () -> run(XY + "A\t3\t1\n",
                LABELS + "A\t3\tstd\tEXCLUDE\t1\n", "r\tx\tstd\n"));
    }

    @Test void missingFileOrHeaderOnlyAreaTableSkips() throws IOException {
        var opts = Map.of("areas", file("raw.tsv", AREAS + XY), "assignments", file("labels.tsv", ASSIGNMENTS + LABELS),
                "ratios", tmp.resolve("absent.tsv").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> ChemProfile.run(opts, tmp, manifest, warnings));
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> run("", LABELS, null));
        assertFalse(Files.exists(tmp.resolve("profiles.tsv")));
    }
}
