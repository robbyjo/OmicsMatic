/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class AbiSdsCurvesTest {
    @TempDir Path folder;
    private final List<String> warnings = new ArrayList<>();

    private static final String MANIFEST = "Content-Type: rq\r\nImplementation-Version: 7500 Software v2.3\r\n"
            + "Specification-Version: 1.1.1\r\n\r\n";
    private static final String HEADER = "Session Name\t\r\nWell\tSample Name\tDetector\tTask\tCt\tAvg Ct"
            + "\tCt SD\tDelta Ct\tQty\tAvg Qty\tQty SD\r\n";
    private static final String TSV = "sample_id\twell\tdetector\tthreshold\n";
    private static final String FIRST = "sample 1\tA1\t18s\t4\n";
    private static final String CURVE = "1\t2\t8\t16";

    private static String trace(int n, String ct, String signal) {
        return n + "\tsample 1\t18s\tTarget\t" + ct + "\t3.9\t0.1\t\t\t\t\r\n"
                + "Rn values\t100\t102\t108\t116\r\nDelta Rn values\t" + signal + "\r\n"
                + "Study Values\t3.9\t18s\tsample 1\r\nDDCT Values\t" + n + "\t\tsample 1\t18s\tTarget\t3.9\r\n";
    }

    private static void add(ZipOutputStream out, String member, String text) throws IOException {
        out.putNextEntry(new ZipEntry(member));
        out.write(text.getBytes(StandardCharsets.UTF_8));
        out.closeEntry();
    }

    private Path archive(String manifest, String rows, String... other) throws IOException {
        Path path = folder.resolve("plate.eds");
        try (ZipOutputStream out = new ZipOutputStream(Files.newOutputStream(path))) {
            add(out, "apldbio/sds/Manifest.mf", manifest);
            add(out, "apldbio/sds/analysis_result.txt", HEADER + rows);
            for (String member : other) add(out, member, "ignored");
        }
        return path;
    }

    private Path table(String rows) throws IOException {
        return Files.writeString(folder.resolve("thresholds.tsv"), TSV + rows);
    }

    private boolean run(String rows, String thresholds) throws IOException {
        return AbiSdsCurves.analyze(archive(MANIFEST, rows), table(thresholds), folder, warnings);
    }

    @Test
    void exactJoinInEdsOrderAndLogInterpolationIndependentOfReportedCt() throws IOException {
        String rows = trace(95, "1.75", CURVE) + trace(0, "3.25", CURVE)
                + trace(12, "Undetermined", "-2\t1\t4\t9") + trace(2, "2.75", CURVE);
        assertTrue(run(rows, FIRST + "sample 1\tB1\t18s\t4\nsample 1\tH12\t18s\t4\nsample 1\tA3\t18s\t8\n"));
        assertEquals(List.of(TSV.strip() + "\tcycles\treported_ct\tcq\tabs_difference\tstatus\tcrossings",
                "sample 1\tH12\t18s\t4\t4\t1.75\t2.5\t0.75\tOK\t1",
                "sample 1\tA1\t18s\t4\t4\t3.25\t2.5\t0.75\tOK\t1",
                "sample 1\tB1\t18s\t4\t4\tUndetermined\t3.0\tNA\tOK\t1",
                "sample 1\tA3\t18s\t8\t4\t2.75\t3.0\t0.25\tOK\t1"),
                Files.readAllLines(folder.resolve("curves.tsv")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("B1")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("7900HT SDS 1.5.1")));
        assertThrows(IOException.class, () -> run(trace(0, "1.75", CURVE), FIRST));
        assertEquals(5, Files.readAllLines(folder.resolve("curves.tsv")).size());
    }

    @Test
    void keepsAndFlagsEveryUnresolvedTrace() throws IOException {
        String rows = trace(0, "2", "1\t2\t3\t2") + trace(1, "2", "1\t5\t1\t8")
                + trace(2, "2", "4\t5\t6\t7") + trace(3, "2", "-1\t8\t9\t10")
                + trace(4, "2", "1\t4\t4\t8") + trace(5, "2", "1\t2\t8\t2");
        StringBuilder thresholds = new StringBuilder();
        for (int j = 1; j <= 6; j++) thresholds.append("sample 1\tA").append(j).append("\t18s\t4\n");
        assertFalse(run(rows, thresholds.toString()));
        List<String> output = Files.readAllLines(folder.resolve("curves.tsv"));
        assertEquals(7, output.size());
        String[] status = {"NO_CROSSING\t0", "MULTIPLE_CROSSINGS\t2", "AMBIGUOUS_START\t0",
                "NONPOSITIVE_BRACKET\t1", "AMBIGUOUS_CROSSING\t1", "AMBIGUOUS_CROSSING\t1"};
        for (int i = 1; i <= 6; i++) {
            assertTrue(output.get(i).endsWith("\t2\tNA\tNA\t" + status[i - 1]));
            int well = i;
            assertTrue(warnings.stream().anyMatch(s -> s.contains("A" + well + " ")));
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"sample 1\tA1\t18S\t4", "sample 1\tA01\t18s\t4", "sample 1\tA1\t18s\t-1",
            "sample 1\tA1\t18s\tNaN", "sample 1\tA1\t18s\t0", "sample 1\tA1\t18s\t1e309",
            "sample 1\tA1\t18s\t4\tx", "sample 1\tA1\t18s", "sample 1 \tA1\t18s\t4",
            FIRST + FIRST, FIRST + "sample 1\tA2\t18s\t4", ""})
    void requiresUniqueCompleteThresholdMatching(String thresholds) {
        assertThrows(IOException.class, () -> run(trace(0, "3.5", CURVE), thresholds));
        assertFalse(Files.exists(folder.resolve("curves.tsv")));
    }

    @Test
    void rejectsMalformedOrUnpairedCurveRecordsBeforeWriting() {
        String valid = trace(0, "3.5", CURVE);
        for (String invalid : List.of(valid + valid, trace(96, "2", CURVE), trace(0, "2", "1\t2\t3"),
                trace(0, "2", "1\t2\tNaN\t6"), valid.replace("Delta Rn values", "Rn values"),
                valid + "Delta Rn values\t1\t2\t3\t4\n", valid.substring(0, valid.indexOf("Rn values")))) {
            assertThrows(IOException.class, () -> run(invalid, FIRST));
            assertFalse(Files.exists(folder.resolve("curves.tsv")));
        }
    }

    @Test
    void acceptsOnlyKnownMixedSeparatorMetadataAndChecksAliases() throws IOException {
        String prefix = "APLDBIO\\SDS\\CALIBRATIONS/";
        Path thresholds = table(FIRST);
        String row = trace(0, "2", CURVE);
        for (String[] names : List.of(new String[]{prefix + "x.ini"}, new String[]{prefix + "../outside"},
                new String[]{prefix + "peaks.ini", "apldbio/sds/calibrations/peaks.ini"})) {
            Path invalid = archive(MANIFEST, row, names);
            assertThrows(IOException.class, () -> AbiSdsCurves.analyze(invalid, thresholds, folder, warnings));
        }
        Path valid = archive(MANIFEST, row, prefix + "background.ini", prefix + "peaks.ini",
                prefix + "rnasep.ini", prefix + "uniformity.ini", prefix + "puredye.ini");
        assertTrue(AbiSdsCurves.analyze(valid, thresholds, folder, warnings));
    }

    @Test
    void rejectsOtherSoftwareAndUnsafeOrOversizedZipMembers() throws IOException {
        Path thresholds = table(FIRST);
        String row = trace(0, "2", CURVE);
        for (String mismatch : List.of(MANIFEST.replace("2.3", "2.2"), MANIFEST.replace("rq", "other"),
                MANIFEST + "Implementation-Version: other\n", MANIFEST + "x".repeat(16385))) {
            Path zip = archive(mismatch, row);
            assertThrows(IOException.class, () -> AbiSdsCurves.analyze(zip, thresholds, folder, warnings));
        }
        for (String name : List.of("../outside", "C:/outside", "a\\b", "apldbio/sds/MANIFEST.MF")) {
            Path zip = archive(MANIFEST, row, name);
            assertThrows(IOException.class, () -> AbiSdsCurves.analyze(zip, thresholds, folder, warnings));
        }
        assertFalse(Files.exists(folder.resolve("curves.tsv")));
    }
}
