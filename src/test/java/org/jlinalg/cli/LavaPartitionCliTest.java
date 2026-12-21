/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LavaPartitionCliTest {
    @TempDir Path tmp;
    private int runNumber;

    private static final String BREAKS = "RANK\tMETRIC\tMETRIC_MIN\tINDEX_FILT\tINDEX_ALL\tPOSITION\tPOS_LOWER\tPOS_UPPER";
    private static final String BLOCKS = "start\tstop\tsize.filt\tsize.all";
    private static final String PANEL = "samples\tvariants\tretained\tmin_size\twindow\tmaf\tsplit_prop\tmargin\tmaximum\trefine";
    private static final String METRICS = "INDEX_FILT\tMETRIC";

    // Variant-major BED codes. Eight diploid samples, completely called.
    // A1 counts for A are 00002222 and for B are 00220022. The two vectors
    // are orthogonal after centering, while replicas within a group have r²=1.
    private static final int A = 0x00ff, B = 0x0f0f, RARE = 0xfffe;

    // For these eight samples z = ±1 / float(sqrt(8/7)). With float products
    // the identical-column correlation rounds to the next float above 1.
    private static final double REPLICA_R2 = Math.nextUp(1f) * Math.nextUp(1f);

    private Path part(String suffix) {
        return tmp.resolve("panel." + suffix);
    }

    private static int[] groups(int... patterns) {
        int[] rows = new int[60*patterns.length];
        for (int i=0; i<patterns.length; i++) Arrays.fill(rows,60*i,60*(i+1),patterns[i]);
        return rows;
    }

    private void writePanel(String chromosome, int[] patterns) throws IOException {
        var fam = new StringBuilder();
        for (int i=0; i<8; i++) fam.append("F S").append(i).append(" 0 0 2 -9\n");
        Files.writeString(part("fam"),fam);
        var bim = new StringBuilder();
        try (var bed = Files.newOutputStream(part("bed"))) {
            bed.write(new byte[] {0x6c,0x1b,1});
            for (int i=0; i<patterns.length; i++) {
                bed.write(patterns[i]);
                bed.write(patterns[i] >>> 8);
                bim.append(chromosome).append("\trs").append(i).append("\t0\t").append(i+1).append("\tA\tC\n");
            }
        }
        Files.writeString(part("bim"),bim);
    }

    private Path run(int expected, String... options) throws IOException {
        Path dest = tmp.resolve("result-" + ++runNumber);
        var args = new ArrayList<>(List.of("--ref-prefix",tmp.resolve("panel").toString(),"--out",dest.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int status = LavaPartitionCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,status,args+" "+log.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(dest.resolve("work")));
        if (expected!=0) {
            for (String name : List.of("panel.tsv","breaks.tsv","blocks.tsv","metrics.tsv"))
                assertFalse(Files.exists(dest.resolve(name)),name);
        }
        if (expected==3) {
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
            assertTrue(log.toString(StandardCharsets.UTF_8).contains("SKIP3"));
        }
        return dest;
    }

    private static List<String[]> rows(Path dest, String name, String header, int count) throws IOException {
        var lines = Files.readAllLines(dest.resolve(name));
        assertEquals(count+1,lines.size(),name);
        assertEquals(header,lines.get(0),name);
        int width = header.split("\t",-1).length;
        var data = new ArrayList<String[]>();
        for (int i=1; i<=count; i++) {
            String[] fields = lines.get(i).split("\t",-1);
            assertEquals(width,fields.length,name+" line "+(i+1));
            data.add(fields);
        }
        return data;
    }

    private static void cut(String[] row, int rank, double metric, int filtered, int all,
                            int pos, String lower, String upper) {
        assertEquals(rank,Integer.parseInt(row[0]));
        assertEquals(metric,Double.parseDouble(row[1]),1e-7);
        assertEquals(metric,Double.parseDouble(row[2]),1e-7);
        assertEquals(filtered,Integer.parseInt(row[3]));
        assertEquals(all,Integer.parseInt(row[4]));
        assertEquals(pos,Integer.parseInt(row[5]));
        assertEquals(lower,row[6]);
        assertEquals(upper,row[7]);
    }

    @Test void fullWindowUsesAllCrossingPairsAndSourceEndpointConvention() throws IOException {
        writePanel("X",groups(A,B));
        var dest = run(0,"--min-size","50","--margin","0","--metric","true","--refine","false");
        var p = rows(dest,"panel.tsv",PANEL,1).get(0);
        assertArrayEquals(new String[]{"8","120","120","50","200"},Arrays.copyOf(p,5));
        assertEquals(.01,Double.parseDouble(p[5]));
        assertEquals(.1,Double.parseDouble(p[6]));
        assertEquals(0.0,Double.parseDouble(p[7]));
        assertEquals(.25,Double.parseDouble(p[8]));
        assertEquals("false",p[9]);
        var metric = rows(dest,"metrics.tsv",METRICS,119);
        for (int i=0; i<119; i++) {
            assertEquals(i,Integer.parseInt(metric.get(i)[0]));
            // There are (i+1)*(119-i) crossing pairs. Only equal patterns contribute.
            double expected = i<60 ? (59-i)/(119.0-i) : (i-59)/(i+1.0);
            assertEquals(expected*REPLICA_R2,Double.parseDouble(metric.get(i)[1]),1e-12,"cut after "+i);
        }
        var breaks = rows(dest,"breaks.tsv",BREAKS,3);
        cut(breaks.get(0),0,0,0,0,1,"NA","NA");
        cut(breaks.get(1),1,0,59,59,61,"60","61");
        cut(breaks.get(2),0,0,120,120,120,"NA","NA");
        // The author's size fields subtract indices, and the final stop is last BP minus one.
        var blocks = rows(dest,"blocks.tsv",BLOCKS,2);
        assertArrayEquals(new String[]{"1","60","59","59"},blocks.get(0));
        assertArrayEquals(new String[]{"61","119","61","61"},blocks.get(1));
    }

    @Test void twoMarkerWindowRanksFirstMinimumAndSplitsAgain() throws IOException {
        writePanel("XY",groups(A,B,A));
        var dest = run(0,"--min-size","50","--window","2","--margin","0","--metric","true","--refine","false");
        var metrics = rows(dest,"metrics.tsv",METRICS,179);
        for (int i=0; i<179; i++) {
            int offset = Math.min(Math.abs(i-59),Math.abs(i-119));
            double expected = offset==0 ? 0 : offset==1 ? 2.0/3 : 1;
            assertEquals(expected*REPLICA_R2,Double.parseDouble(metrics.get(i)[1]),1e-12,"cut after "+i);
        }
        var breaks = rows(dest,"breaks.tsv",BREAKS,4);
        cut(breaks.get(1),1,0,59,59,61,"60","61");
        cut(breaks.get(2),2,0,119,119,121,"120","121");
        var blocks = rows(dest,"blocks.tsv",BLOCKS,3);
        assertArrayEquals(new String[]{"1","60","59","59"},blocks.get(0));
        assertArrayEquals(new String[]{"61","120","60","60"},blocks.get(1));
        assertArrayEquals(new String[]{"121","179","61","61"},blocks.get(2));
    }

    @Test void rareVariantsShiftOriginalIndicesWithoutEnteringFilteredLd() throws IOException {
        int[] patterns = new int[122];
        Arrays.fill(patterns,0,61,A);
        Arrays.fill(patterns,61,122,B);
        // One heterozygote among eight samples gives minor allele frequency 1/16.
        patterns[10] = patterns[100] = RARE;
        writePanel("X",patterns);
        var dest = run(0,"--min-size","50","--maf","0.1","--refine","false","--margin","0");
        assertFalse(Files.exists(dest.resolve("metrics.tsv")));
        var p = rows(dest,"panel.tsv",PANEL,1).get(0);
        assertEquals("122",p[1]);
        assertEquals("120",p[2]);
        var breaks = rows(dest,"breaks.tsv",BREAKS,3);
        cut(breaks.get(1),1,0,59,60,62,"61","62");
        var blocks = rows(dest,"blocks.tsv",BLOCKS,2);
        assertArrayEquals(new String[]{"1","61","59","60"},blocks.get(0));
        assertArrayEquals(new String[]{"62","121","61","62"},blocks.get(1));
    }

    @Test void exactDoubleMinimumUsesSourceIndexAndZeroMafDisablesRefinement() throws IOException {
        writePanel("X",groups(A,B));
        var dest = run(0,"--min-size","60","--maf","0","--refine","true","--margin","0");
        assertEquals("false",rows(dest,"panel.tsv",PANEL,1).get(0)[9]);
        var breaks = rows(dest,"breaks.tsv",BREAKS,3);
        // N == 2*minimum forces cut index 60, one past the global minimum at 59.
        cut(breaks.get(1),1,1.0/61,60,60,62,"61","62");
    }

    @Test void repeatedIdsAndTiedCoordinatesRemainInBedOrder() throws IOException {
        writePanel("X",groups(A,B));
        var lines = Files.readAllLines(part("bim"));
        lines.set(1,lines.get(0));
        Files.write(part("bim"),lines);
        var dest = run(0,"--min-size","50","--margin","0","--refine","false");
        cut(rows(dest,"breaks.tsv",BREAKS,3).get(1),1,0,59,59,61,"60","61");
        assertEquals("120",rows(dest,"panel.tsv",PANEL,1).get(0)[2]);
    }

    @Test void missingTrioAndNoAdmissibleCutsSkipWithoutProducts() throws IOException {
        run(3);
        writePanel("X",groups(A,B));
        run(3,"--metric","true"); // Default minimum is 2,500 markers.
        writePanel("X",groups(A,A));
        run(3,"--min-size","50","--maximum","0.25","--metric","true");
        // The upstream threshold is strictly positive and can exceed one.
        var dest = run(0,"--min-size","50","--maximum","1.01","--margin","0","--refine","false");
        assertEquals(REPLICA_R2,Double.parseDouble(rows(dest,"breaks.tsv",BREAKS,3).get(1)[1]),1e-12);
        Files.delete(part("fam"));
        run(3,"--min-size","50");
    }

    @Test void rejectsMixedChromosomesDescendingCoordinatesAndEmptyIntervals() throws IOException {
        writePanel("X",groups(A,B));
        var lines = Files.readAllLines(part("bim"));
        String saved = lines.get(1);
        for (String bad : List.of("2\trs1\t0\t2\tA\tC","X\trs1\t0\t4\tA\tC")) {
            lines.set(1,bad);
            Files.write(part("bim"),lines);
            run(2,"--min-size","50","--metric","true");
        }
        lines.set(1,saved);
        for (int i=0; i<lines.size(); i++) lines.set(i,"X\trs"+i+"\t0\t1\tA\tC");
        Files.write(part("bim"),lines);
        run(2,"--min-size","50","--metric","true");
    }

    @Test void malformedBinaryOrMetadataDoesNotPublishPartialResults() throws IOException {
        writePanel("X",groups(A,B));
        byte[] bed = Files.readAllBytes(part("bed"));
        Files.write(part("bed"),Arrays.copyOf(bed,bed.length-1));
        run(2,"--min-size","50");
        bed[2] = 0;
        Files.write(part("bed"),bed);
        run(2,"--min-size","50");
        writePanel("X",groups(A,B));
        Files.writeString(part("bim"),"X bad 0 NaN A G\n",StandardOpenOption.APPEND);
        run(2,"--min-size","50");
    }

    @Test void rejectsOutOfRangeAndMalformedParameters() throws IOException {
        writePanel("X",groups(A,B));
        for (String[] option : List.of(
                new String[]{"--min-size","49"}, new String[]{"--window","0"},
                new String[]{"--maf","0.41"}, new String[]{"--maf","-0.01"},
                new String[]{"--split-prop","0.41"}, new String[]{"--split-prop","-0.01"},
                new String[]{"--margin","0.11"}, new String[]{"--margin","-0.01"},
                new String[]{"--maximum","0"}, new String[]{"--maximum","NaN"},
                new String[]{"--metric","1"}, new String[]{"--refine","yes"}))
            run(2,option);
    }
}
