/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class WarpExomeNativeTest {
    @TempDir Path root;
    private static final String HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:100\n@SQ\tSN:chr1\tLN:100\n";
    private String file(String name,String data) throws IOException {
        return Files.writeString(root.resolve(name),data).toString();
    }
    private Map<String,String> resources() throws IOException {
        var opts = new HashMap<String,String>();
        opts.put("targets",file("capture.interval_list",HEADER+"chr1\t1\t5\t+\tdiscarded\nchr1\t11\t20\t+\ta\n"
                +"chr1\t11\t20\t-\tb\nchr1\t20\t25\t+\tc\n"));
        opts.put("sites-bed",file("ref.bed","chr1\t0\t1\tA\tC\nchr1\t9\t10\tA\tC\nchr1\t10\t11\tG\tC\n"
                +"chr1\t19\t20\tA\tT\nchr1\t20\t21\tA\tT\nchr1\t25\t26\tA\tT\nchr2\t10\t11\tG\tC\n"));
        opts.put("sites-ud",file("ref.UD","001\t-0.1\nb\n002.0\t-0.10\nd\ne\nf\ng\n"));
        opts.put("sites-mu",file("ref.mu","site1\t1\nsite2\t0\nsite3\t0.10\nsite4\t1.1180\nsite5\t2\nsite6\t0\nsite7\t0\n"));
        opts.put("bait-set","capture"); return opts;
    }
    @Test void targetOverlapRetainsAllThreeRowsAtTheirOriginalPositions() throws Exception {
        var opts=resources(); Path out=Files.createDirectory(root.resolve("out"));
        var report=WarpExomeNative.run("contamination-resources",opts,out);
        assertEquals(List.of("0","0","2","3","1","0","0"),Files.readAllLines(out.resolve("target_overlap_counts.txt")));
        assertEquals(List.of("chr1\t10\t11\tG\tC","chr1\t19\t20\tA\tT","chr1\t20\t21\tA\tT"),Files.readAllLines(out.resolve("capture.ref.bed")));
        assertEquals(List.of("002.0\t-0.10","d","e"),Files.readAllLines(out.resolve("capture.ref.UD")));
        assertEquals(List.of("site3\t0.10","site4\t1.1180","site5\t2"),Files.readAllLines(out.resolve("capture.ref.mu")));
        assertEquals(3L,report.get("retained_sites")); assertEquals(1L,report.get("target_intervals_starting_at_one"));
        assertFalse(((List<?>)report.get("warnings")).isEmpty());
    }

    @Test void zeroOverlapsAndUnequalResourceLengthsGiveExplicitFailures() throws Exception {
        var opts=resources();
        opts.put("targets",file("no-overlaps.interval_list",HEADER+"chr1\t1\t100\t+\tfirst-base\n"));
        assertTrue(assertThrows(IOException.class,()->WarpExomeNative.run("contamination-resources",opts,root)).getMessage().contains("No VerifyBamID"));
        opts.put("sites-ud",file("short.UD","A\n"));
        assertTrue(assertThrows(IOException.class,()->WarpExomeNative.run("contamination-resources",opts,root)).getMessage().contains("row counts differ"));
    }

    @Test void adjustedFreemixUsesReleasedFactorAndRetainsAboveOneValues() throws Exception {
        String data=file("source.selfSM","FREEMIX\tRG\tFREELK1\tFREELK0\n0.9\tALL\t-300\t0\n");
        var opts=new HashMap<>(Map.of("self-sm",data));
        var report=WarpExomeNative.run("contamination",opts,root);
        assertEquals(1.2,Double.parseDouble(Files.readString(root.resolve("contamination.txt"))),1e-14);
        assertEquals(List.of(),report.get("warnings"));
        opts.put("factor","1.0");
        assertFalse(((List<?>)WarpExomeNative.run("contamination",opts,root).get("warnings")).isEmpty());
        assertEquals(.9,Double.parseDouble(Files.readString(root.resolve("contamination.txt"))));
    }

    @Test void selfSmRequiresOneEstimateWithNonzeroLikelihoodEvidence() throws IOException {
        String header = "FREELK0\tFREELK1\tFREEMIX\n";
        for (String rows : List.of("","0\t0.0\t0.2\n","1\t2\t0.2\n3\t4\t0.3\n")) {
            String path=file("test.selfSM",header+rows);
            assertThrows(IOException.class,()->WarpExomeNative.run("contamination",Map.of("self-sm",path),root));
            assertFalse(Files.exists(root.resolve("contamination.txt")));
        }
    }

    @Test void scatterSortsAndUnifiesIntervalsBeforeBandSplittingAndAllowsOverflow() throws Exception {
        String intervals=file("calling.interval_list",HEADER+"chr1\t32\t32\t+\ttail\nchr2\t10\t19\t-\ty\n"
                +"chr2\t24\t26\t-\tz\nchr2\t3\t13\t+\tx\nchr1\t11\t25\t-\tb\n");
        var opts=Map.of("intervals",intervals,"scatter-count","3","break-bands","10");
        var r=WarpExomeNative.run("scatter",opts,root);
        assertEquals(36L,r.get("unique_bases"));assertEquals(6,r.get("normalized_interval_rows"));assertEquals(3,r.get("interval_count"));
        assertEquals(List.of("shard\tpath\tintervals\tbases","1\tout/temp_0001_of_3/1scattered.interval_list\t2\t17",
                "2\tout/temp_0002_of_3/2scattered.interval_list\t2\t12","3\tout/temp_0003_of_3/3scattered.interval_list\t2\t7"),Files.readAllLines(root.resolve("scatter.tsv")));
        assertEquals(List.of("chr2\t3\t9\t+\tx|y.1","chr2\t10\t19\t+\tx|y.2"),body(1,3));
        assertEquals(List.of("chr2\t24\t26\t-\tz","chr1\t11\t19\t-\tb.1"),body(2,3));
        assertEquals(List.of("chr1\t20\t25\t-\tb.2","chr1\t32\t32\t+\ttail"),body(3,3));
    }

    private List<String> body(int shard,int count) throws IOException {
        var file=root.resolve(String.format(java.util.Locale.ROOT,"out/temp_%04d_of_%d/%dscattered.interval_list",shard,count,shard));
        return Files.readAllLines(file).stream().filter(line->!line.startsWith("@")).toList();
    }

    @Test void aWideIntervalCanYieldFewerShardsAndCountOneFailsInTheOriginalTask() throws Exception {
        String source=file("single.interval_list",HEADER+"chr1\t5\t99\t-\tgene\n");
        var opts=new HashMap<>(Map.of("intervals",source,"scatter-count","6","break-bands","0"));
        var r=WarpExomeNative.run("scatter",opts,root);
        assertEquals(1,r.get("interval_count"));assertFalse(((List<?>)r.get("warnings")).isEmpty());
        assertEquals(List.of("chr1\t5\t99\t-\tgene"),body(1,6));
        opts.put("scatter-count","1");
        assertTrue(assertThrows(IOException.class,()->WarpExomeNative.run("scatter",opts,root)).getMessage().contains("Picard expects a file"));
    }
}
