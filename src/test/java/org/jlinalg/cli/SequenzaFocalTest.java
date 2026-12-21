/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SequenzaFocalTest {
    @TempDir Path root;
    private static final String SUMMARY="tumor_id\tsegment\tnarrowest_width\tnarrowest_majCN\tnarrowest_minCN"
            +"\thighest_width\thighest_majCN\thighest_minCN\tn_segments\n";
    private static final String SEGMENTS="tumor_id\t#CHROM\tstart_pos\tend_pos\tmajCN\tminCN\n";
    private static final String TILES="chrom\tstart\tend\n";

    private String table(String contents) throws IOException {
        return Files.writeString(Files.createTempFile(root,"data",".tsv"),contents).toString();
    }

    private Path run(int code,String... args) throws IOException {
        Path dir=root.resolve(UUID.randomUUID().toString());
        var options=new ArrayList<>(List.of("focal","--out",dir.toString()));
        options.addAll(List.of(args));
        var log=new ByteArrayOutputStream();
        try (PrintStream p=new PrintStream(log)) {
            assertEquals(code,SequenzaCli.run(options.toArray(String[]::new),p,p),log::toString);
        }
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        for (String f:List.of("focal.tsv","contributions.tsv","excluded.tsv"))
            assertEquals(code==0,Files.isRegularFile(dir.resolve(f)),f);
        return dir;
    }

    private static List<String[]> body(Path dir,String file) throws IOException {
        return Files.readAllLines(dir.resolve(file+".tsv")).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }

    @Test void summariesDistinguishKnownExtremaAndPropagateUnknownTotals() throws IOException {
        String input=table(SUMMARY
                +"d\tchr10:1-5000000\t250000\t4\t1\t250000\t8\t0\t3\n"
                +"a\tchr2:1-5000000\t1000000\t2\t1\t2000000\t6\t2\t3\n"
                +"b\tchr2:1-5000000\t1000000\t3\t0\t2000000\t8\t1\t2\n"
                +"c\tchr2:1-5000000\t500000\t5\t0\t2000000\t5\t1\t3\n"
                +"e\tchrY:1-5000000\t500000\t2\t0\t750000\t3\t1\t2\n"
                +"f\tchrX:1-5000000\t500000\t2\t0\t500000\t2\t0\t1\n");
        Path dir=run(0,"--input",input);
        var scores=body(dir,"focal");
        assertEquals(2,scores.size());
        assertArrayEquals(new String[]{"chr2","1","5000000","3","15.0","9.5","NA"},scores.get(0));
        assertArrayEquals(new String[]{"chr10","1","5000000","1","16.0","32.0","32.0"},scores.get(1));
        assertEquals(List.of("NA","4.0","10.0","32.0"),body(dir,"contributions").stream().map(r->r[11]).toList());
        assertEquals(List.of("single_segment","chrY"),body(dir,"excluded").stream().map(r->r[5]).toList());
        String warning=Files.readString(dir.resolve("WARNINGS.md"));
        for (String key:List.of("COHORT FILTERS SKIPPED","CENTROMERE FILTERS SKIPPED","MAXIMUM UNAVAILABLE","SUBSET ONLY"))
            assertTrue(warning.contains(key),key);
    }

    @Test void rawUsesFirstTiesFullWidthsInclusiveOverlapAndShortFinalTile() throws IOException {
        String tiles=table(TILES+"chr22\t50000001\t50818468\nchr1\t5000001\t10000000\nchr1\t1\t5000000\n");
        String input=table(SEGMENTS
                +"a\tchr1\t500001\t1000001\t1\t0\n"
                +"a\tchr1\t1100001\t1600001\t4\t1\n"
                +"a\tchr1\t1650001\t2400001\t9\t0\n"
                +"a\tchr1\t2500001\t4000001\t10\t3\n"
                +"a\tchr1\t4000001\t5000001\t10\t2\n"
                +"a\tchr1\t5100001\t5600001\t2\t0\n"
                +"b\tchr22\t50000001\t50100001\t2\t0\n"
                +"b\tchr22\t50318468\t50818468\t6\t0\n"
                +"x\tchr1\t1\t5000001\t40\t0\n"
                +"y\tchr3\t1\t1000001\t40\t0\n");
        Path dir=run(0,"--segments",input,"--tiles",tiles);
        var scores=body(dir,"focal");
        assertEquals(3,scores.size());
        assertEquals(2.0,Double.parseDouble(scores.get(0)[4]));
        assertEquals(20.0/3,Double.parseDouble(scores.get(0)[5]),1e-13);
        assertEquals(12.0,Double.parseDouble(scores.get(0)[6]));
        assertArrayEquals(new String[]{"chr1","5000001","10000000","1","4.0","10.0","10.0"},scores.get(1));
        assertArrayEquals(new String[]{"chr22","50000001","50818468","1","20.0","12.0","20.0"},scores.get(2));
        var parts=body(dir,"contributions");
        assertEquals("5",parts.get(0)[8]);
        assertEquals("3.0",parts.get(0)[7]);
        assertEquals("2",parts.get(1)[8]);
        assertEquals(List.of("width_ge_5000000","outside_supplied_tiles"),
                body(dir,"excluded").stream().map(r->r[5]).toList());
    }

    @Test void distinguishesSegmentContainmentFromTileOverlapAndUsesStrictCohortFilters() throws IOException {
        String centers=table("chromosome\texclude_start\texclude_end\nchr1\t6000000\t6500000\n");
        String cohort=table("tumor_id\tcellularity\ttmb\na\t0.21\t1001\nb\t0.20\t1001\nc\t0.9\t1000\n");
        String tiles=table(TILES+"chr1\t1\t5000000\nchr2\t1\t5000000\n");
        StringBuilder rows=new StringBuilder(SEGMENTS);
        rows.append("a\tchr1\t1\t2000001\t2\t0\n")
            .append("a\tchr1\t3000001\t4999999\t3\t0\n")
            .append("a\tchr1\t5000000\t7500000\t4\t0\n");
        for (String id:List.of("a","b","c","absent"))
            rows.append(id).append("\tchr2\t1\t1000001\t2\t0\n")
                .append(id).append("\tchr2\t2000001\t4000001\t3\t0\n");
        Path dir=run(0,"--segments",table(rows.toString()),"--tiles",tiles,"--cohort",cohort,"--centromeres",centers);
        assertEquals(1,body(dir,"contributions").size());
        assertArrayEquals(new String[]{"chr2","1","5000000","1","2.0","1.5","2.0"},body(dir,"focal").get(0));
        assertEquals(List.of("within_padded_centromere","overlaps_padded_centromere","cellularity_le_0.20",
                "tmb_le_1000","not_in_cohort"),body(dir,"excluded").stream().map(r->r[5]).toList());
    }

    @Test void emptySelectionCannotMasqueradeAsZeroScore() throws IOException {
        var dir=run(0,"--input",table(SUMMARY+"a\tchr1:1-5000000\t1000\t1\t0\t1000\t1\t0\t1\n"));
        assertTrue(body(dir,"focal").isEmpty());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void rejectsInvalidRowsMixedInputsAndMissingFilesWithoutPublishingTables() throws IOException {
        String row="a\tchr2:1-5000000\t100000\t2\t0\t500000\t5\t1\t2\n";
        String tiles=table(TILES+"chr1\t1\t5000000\n");
        run(2,"--input",table(SUMMARY+row+row));
        run(2,"--input",table(SUMMARY+row.replace("\t2\t0","\tNaN\t0")));
        run(2,"--input",table(SUMMARY+row.replace("500000\t5","500000\t1")));
        run(2,"--input",table(SUMMARY+row),"--tiles",tiles);
        run(2,"--segments",table(SEGMENTS+"a\tchr1\t4\t4\t3\t1\n"),"--tiles",tiles);
        run(2,"--segments",table(SEGMENTS+"a\tchr1\t1\t2\t3\t1\n"),"--tiles",table(TILES+"chr1\t1\t4999999\n"));
        run(3,"--input",root.resolve("missing.tsv").toString());
    }
}
