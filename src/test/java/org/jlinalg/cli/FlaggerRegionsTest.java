/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FlaggerRegionsTest {
    @TempDir Path tmp;
    private static final String C = "HG002#1#c";
    private static final String HEADER = "region\tcontig\tstart\tend\n";
    private static final String BED = "track name=\"HG002.hifi\"\n"
            + C+"\t6\t9\tErr\n"+C+"\t0\t8\tHap\n"+C+"\t7\t10\tErr\n"
            + C+"\t12\t15\tUnk\nHG002#2#m#MT\t0\t4\tCol\nHG002#2#d\t0\t3\tDup\n";
    private int index;
    private Path output() { return tmp.resolve("analysis"+index); }

    private String run(int code, String bed, String regions) throws IOException {
        index++;
        var tracks = Files.writeString(tmp.resolve("tracks.tsv"),"subject\tbed\nHG002\tinput.bed\n");
        if (bed!=null) Files.writeString(tmp.resolve("input.bed"),bed);
        var args = new ArrayList<>(List.of("regions","--input",tracks.toString(),"--out",output().toString()));
        if (regions!=null) args.addAll(List.of("--regions",Files.writeString(tmp.resolve("queries"),HEADER+regions).toString()));
        var result = new ByteArrayOutputStream();
        try (var log = new PrintStream(result)) {
            assertEquals(code,FlaggerCli.run(args.toArray(String[]::new),log,log),result.toString());
        }
        if (code!=0) {
            assertTrue(Files.readString(output().resolve("WARNINGS.md")).contains(code==2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(output().resolve("unreliable")));
            assertFalse(Files.exists(output().resolve("contigs.tsv")));
        }
        return result.toString();
    }

    @Test void inclusivePaperSumsAndRawFiltersStaySeparateFromUnion() throws IOException {
        String notice = run(0,BED,null);
        assertTrue(notice.contains("overlapping"));
        var historical = Files.readAllLines(output().resolve("table5.tsv"));
        assertEquals("HG002\tpat\t8\t0\t9\t0\t4\t12\t57.14\t21",historical.get(1));
        assertEquals("HG002\tmat\t0\t4\t0\t5\t0\t9\t100.0\t9",historical.get(2));
        var physical = Files.readAllLines(output().resolve("contigs.tsv"));
        assertEquals(C+"\t0\t15\t13\t6\t7\t2\t3\t2\tINCOMPLETE",physical.get(1));
        String filtered = BED.replace(C+"\t0\t8\tHap\n","");
        assertEquals(filtered,Files.readString(output().resolve("unreliable/HG002.bed")));
        assertEquals(filtered.replace("HG002#2#m#MT\t0\t4\tCol\n",""),
                Files.readString(output().resolve("unreliable/HG002.no_MT.bed")));
    }

    @Test void exactBoundariesMissingSpansAndConflictingLabels() throws IOException {
        run(0,BED,"a\t"+C+"\t0\t6\nb\t"+C+"\t6\t8\nc\t"+C+"\t8\t10\nd\t"+C
                +"\t10\t12\ne\tHG002#1#absent\t0\t2\nf\t"+C+"\t14\t16\n");
        var result = Files.readAllLines(output().resolve("regions.tsv"));
        assertEquals(7,result.size());
        assertTrue(result.get(1).endsWith("\t6\t6\t0\t0\t0\t0\tHAP_ONLY"));
        assertTrue(result.get(2).endsWith("\t2\t0\t2\t2\t2\t0\tCONFLICT"));
        assertTrue(result.get(3).endsWith("\t2\t0\t2\t0\t1\t0\tFLAGGED"));
        assertTrue(result.get(4).endsWith("\t0\t0\t0\t0\t0\t2\tNO_COVERAGE"));
        assertTrue(result.get(5).endsWith("\t0\t0\t0\t0\t0\t2\tNO_COVERAGE"));
        assertTrue(result.get(6).endsWith("\t1\t0\t1\t0\t0\t1\tINCOMPLETE"));
    }

    @Test void missingInputSkips() throws IOException {
        assertTrue(run(3,null,null).contains("Restore"));
    }

    @Test void invalidBedAndUnsupportedLabelsFailClosed() throws IOException {
        for (String s : List.of("",C+"\t0\t0\tErr",C+"\t1\t4\tBad","HG003#2#a\t1\t3\tHap",
                "chr11\t1\t2\tErr",C+"\t0\t9223372036854775807\tHap")) run(2,s,null);
    }

    @Test void invalidRegionsFailClosed() throws IOException {
        for (String s : List.of("","a\t"+C+"\t2\t2\n","a\t"+C+"\t0\t1\na\t"+C+"\t1\t2\n",
                "a\tHG003#1#c\t0\t1\n","a\tchr11\t0\t10\n")) run(2,BED,s);
    }

    @Test void coverageUsesLongCoordinates() throws IOException {
        run(0,C+"\t0\t4000000000\tHap\n","wide\t"+C+"\t1\t4000000000\n");
        assertTrue(Files.readString(output().resolve("regions.tsv")).contains("\t3999999999\t3999999999\t"));
    }
}
