/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.ArrayList;
import java.io.IOException;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkHetScreenTest {
    @TempDir Path dir;
    private final List<Sample> samples = List.of(
            new Sample("a", "1", true, 0), new Sample("a", "2", true, 0),
            new Sample("b", "1", true, 0), new Sample("b", "2", true, 0));
    private final String groups = "FID\tIID\tGROUP\nb\t1\ty\na\t1\tx\nb\t2\ty\na\t2\tx\n";
    private final HashMap<String,Object> meta = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private List<String> screen(String sd, String boundary, String groupText, double... rates) throws IOException {
        var opts = new HashMap<String,String>();
        opts.put("cutoff", "1");
        opts.put("sd", sd);
        if (boundary != null) opts.put("boundary", boundary);
        if (groupText != null)
            opts.put("groups", Files.writeString(dir.resolve("input.tsv"), groupText).toString());
        PlinkHetScreen.write(dir, opts, meta, warnings, samples, new int[]{0,1,2,3}, rates);
        return Files.readAllLines(dir.resolve("screen.tsv")).stream().skip(1)
                .map(s -> s.substring(s.lastIndexOf('\t') + 1)).toList();
    }

    @Test void strictBoundaryLeavesTwoExactTiesAlonePerGroup() throws IOException {
        assertEquals(List.of("KEEP","KEEP","KEEP","KEEP"), screen("population", null, groups, 0, .2, .3, .9));
        assertEquals("strict", meta.get("screen_boundary"));
        assertEquals(64, meta.get("groups_sha256").toString().length());
        assertEquals(3, Files.readAllLines(dir.resolve("groups.tsv")).size());
    }

    @Test void inclusiveBoundaryFlagsAllFourTies() throws IOException {
        assertEquals(List.of("REVIEW","REVIEW","REVIEW","REVIEW"),
                screen("population", "inclusive", groups, 0, .2, .3, .9));
    }

    @Test void sampleDivisorChangesDecision() throws IOException {
        assertEquals(List.of("KEEP","KEEP","KEEP","KEEP"), screen("sample", "inclusive", groups, 0, .2, .3, .9));
    }

    @Test void noCallsAndDegenerateGroupsWithholdJudgment() throws IOException {
        assertEquals(List.of("UNRESOLVED","NO_CALLS","UNRESOLVED","UNRESOLVED"),
                screen("sample", "strict", groups, .8, Double.NaN, .2, .2));
        String s = Files.readString(dir.resolve("groups.tsv"));
        assertTrue(s.contains("TOO_FEW") && s.contains("ZERO_SD"));
        assertFalse(warnings.isEmpty());
    }

    @Test void missingRateDoesNotEnterDenominator() throws IOException {
        assertEquals(List.of("KEEP","REVIEW","NO_CALLS","KEEP"),
                screen("sample", "strict", null, .1, .7, Double.NaN, .1));
        assertTrue(Files.readString(dir.resolve("groups.tsv")).contains("ALL\t4\t3\t0.3\t"));
    }

    @Test void rejectMismatchedLabelsAndBoundary() {
        for (String bad : List.of(groups.replace("b\t1","a\t1"), groups.replace("b\t1","z\t1"),
                groups.replace("b\t1\ty\n",""), groups.replace("\tx", "\t "), groups.replace("FID", "ID")))
            assertThrows(IOException.class, () -> screen("sample", null, bad, .2, .4, .3, .9));
        assertThrows(IOException.class, () -> screen("population", "other", groups, .2, .4, .3, .9));
    }
}
