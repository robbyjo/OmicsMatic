/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LeidenNativeCliTest {
    @TempDir Path directory;
    private static final List<String> IDS = List.of("z","y","x","a","b","c","alone");
    private static final String NODES = "obs_id\n" + String.join("\n",IDS) + "\n";
    private static final String HEADER = "source\ttarget\tweight\n";
    private static final String EDGES = HEADER + "y\tz\t1\nx\ty\t1\nz\tx\t1\n"
            + "b\ta\t1\nc\tb\t1\na\tc\t1\na\tx\t0.5\n";
    private static final List<String> TRIANGLES = List.of("0","0","0","1","1","1","2");

    @Test void rbPreservesIdsIsolateAndUndirectedWeightsAndRepeatsWithTheSameSeed() throws IOException {
        Path out = graph(0,"rb","--resolution","1","--iterations","-1");
        checkClusters(out,IDS,TRIANGLES);
        // The two communities each have strength 6.5. Q = 6/6.5 - 2*(1/2)^2.
        checkQuality(out,"rb",1,5.5,11.0/26);
        var edges = read(out,"graph.tsv","source","target","weight");
        assertEquals(7,edges.size());
        var seen = new java.util.HashSet<String>();
        for (var edge : edges) {
            String first = edge.get("source"), second = edge.get("target");
            assertTrue(IDS.contains(first) && IDS.indexOf(first) < IDS.indexOf(second));
            assertTrue(seen.add(first + second));
            assertEquals(first.equals("x") && second.equals("a") ? 0.5 : 1, number(edge,"weight"));
        }
        assertEquals(java.util.Set.of("zy","zx","yx","ab","ac","bc","xa"),seen);
        Path again = graph(0,"again","--resolution","1","--iterations","-1");
        for (String file : List.of("results.tsv","graph.tsv","quality.tsv"))
            assertEquals(-1L,Files.mismatch(out.resolve(file),again.resolve(file)));
    }

    @Test void cpmReportsLooplessRawQualityAndSizeSquaredNormalizedQuality() throws IOException {
        Path out = graph(0,"cpm","--objective","cpm","--resolution","0.5","--iterations","2");
        checkClusters(out,IDS,TRIANGLES);
        // 2*(6 - .5*6) counts unordered internal pairs twice. The normalized
        // form also subtracts gamma for each of the seven vertices.
        checkQuality(out,"cpm",0.5,6,5.0/26);
    }

    @Test void warmSweepStopsAtFirstQualifiedResolution() throws IOException {
        Path out = graph(0,"sweep","--objective","cpm","--resolution-sweep","0.01,0.5,2","--split-ratio","2");
        var trace = read(out,"sweep.tsv","resolution","n_clusters","size_0","size_1","ratio","qualified");
        assertEquals(2,trace.size());
        checkStep(trace.get(0),0.01,2,6,1,0);
        checkStep(trace.get(1),0.5,3,3,3,1);
        var labels = read(out,"sweep-memberships.tsv","resolution","obs_id","cluster");
        assertEquals(14,labels.size());
        for (int i = 0; i < labels.size(); i++) {
            int cell = i % 7;
            assertEquals(IDS.get(cell),labels.get(i).get("obs_id"));
            assertEquals(i < 7 ? 0.01 : 0.5,number(labels.get(i),"resolution"));
            String first = cell == 6 ? "1" : "0";
            assertEquals(i < 7 ? first : TRIANGLES.get(cell),labels.get(i).get("cluster"));
        }
        checkClusters(out,IDS,TRIANGLES);
    }

    @Test void equalityDoesNotQualifyAndExhaustedSweepRetainsOnlyDiagnostics() throws IOException {
        Path out = graph(2,"exhausted","--objective","cpm","--resolution-sweep","0.01,0.5","--split-ratio","1");
        var trace = read(out,"sweep.tsv","resolution","n_clusters","size_0","size_1","ratio","qualified");
        assertEquals(2,trace.size());
        checkStep(trace.get(1),0.5,3,3,3,0);
        assertEquals(14,read(out,"sweep-memberships.tsv","resolution","obs_id","cluster").size());
    }

    @Test void exactEuclideanMatrixGraphConnectsBothTripletsWithoutABridge() throws IOException {
        Path matrix = Files.writeString(directory.resolve("pcs.tsv"),
                "obs_id\tPC1\tPC2\nz\t0\t0\ny\t1\t0\nx\t3\t0\na\t30\t0\nb\t31\t0\nc\t33\t0\n");
        Path out = run(0,"matrix","--matrix",matrix.toString(),"--neighbors","2");
        checkClusters(out,IDS.subList(0,6),TRIANGLES.subList(0,6));
        var edges = read(out,"graph.tsv","source","target","weight");
        assertEquals(6,edges.size());
        // Positive directed distances are 1,3,1,2,2,3 repeated twice.
        for (var edge : edges) {
            int a = IDS.indexOf(edge.get("source")), b = IDS.indexOf(edge.get("target"));
            assertEquals(a/3,b/3);
            double[] coords = {0,1,3,30,31,33};
            double d = coords[a]-coords[b];
            assertEquals(Math.exp(-d*d/8),number(edge,"weight"),1e-12);
        }
    }

    @Test void invalidGraphsAreRejectedWithoutMemberships() throws IOException {
        int n = 0;
        for (String edge : List.of("z\ty\t1","y\tz\t2","z\tz\t1","a\tmissing\t1","z\talone\tNaN",
                "z\talone\tInfinity","z\talone\t0","z\talone\t-1","a\talone"))
            supplied(2,"invalid"+n++,NODES,EDGES+edge+"\n");
        supplied(2,"duplicate",NODES+"z\n",EDGES);
        supplied(2,"empty",NODES,HEADER);
    }

    @Test void malformedParametersAreRejected() throws IOException {
        graph(2,"zero","--iterations","0");
        graph(2,"badres","--resolution","NaN");
        graph(2,"descending","--objective","cpm","--resolution-sweep","1,0.5","--split-ratio","2");
        graph(2,"wrongobjective","--objective","rb","--resolution-sweep","0.5,1","--split-ratio","2");
        graph(2,"mix","--objective","cpm","--resolution","1","--resolution-sweep","0.5,1","--split-ratio","2");
        graph(2,"badcut","--objective","cpm","--resolution-sweep","0.5,1","--split-ratio","0");
    }

    @Test void missingGraphIsAnActionableSkip() throws IOException {
        Path nodes = Files.writeString(directory.resolve("nodes.tsv"),NODES);
        Path out = run(3,"absent","--nodes",nodes.toString(),"--graph",directory.resolve("missing.tsv").toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("missing.tsv"));
    }

    private static double number(Map<String,String> row, String key) {
        return Double.parseDouble(row.get(key));
    }

    private static void checkStep(Map<String,String> row, double resolution, int clusters,
                                  int largest, int second, int qualified) {
        assertEquals(resolution,number(row,"resolution"));
        assertEquals(clusters,number(row,"n_clusters"));
        assertEquals(largest,number(row,"size_0"));
        assertEquals(second,number(row,"size_1"));
        assertEquals((double)largest/second,number(row,"ratio"),1e-12);
        assertEquals(qualified,number(row,"qualified"));
    }

    private static void checkClusters(Path out, List<String> ids, List<String> labels) throws IOException {
        var table = read(out,"results.tsv","obs_id","cluster");
        assertEquals(ids,table.stream().map(r -> r.get("obs_id")).toList());
        assertEquals(labels,table.stream().map(r -> r.get("cluster")).toList());
    }

    private static void checkQuality(Path out, String objective, double resolution,
                                     double raw, double normalized) throws IOException {
        var table = read(out,"quality.tsv","resolution","objective","quality",
                "normalized_quality","n_clusters","iterations");
        assertEquals(1,table.size());
        var row = table.get(0);
        assertEquals(objective,row.get("objective"));
        assertEquals(resolution,number(row,"resolution"));
        assertEquals(raw,number(row,"quality"),1e-12);
        assertEquals(normalized,number(row,"normalized_quality"),1e-12);
        assertEquals(3,number(row,"n_clusters"));
        assertTrue(number(row,"iterations") >= 1);
    }

    private static List<Map<String,String>> read(Path out, String file, String... columns) throws IOException {
        var rows = new ArrayList<Map<String,String>>();
        try (var table = AnalysisFileSupport.open(out.resolve(file),columns)) {
            for (var row : table) rows.add(row.toMap());
        }
        return rows;
    }

    private Path graph(int code, String name, String... options) throws IOException {
        return supplied(code,name,NODES,EDGES,options);
    }

    private Path supplied(int code, String name, String nodes, String edges, String... options) throws IOException {
        var args = new ArrayList<>(List.of("--nodes",Files.writeString(directory.resolve(name+"-nodes.tsv"),nodes).toString(),
                "--graph",Files.writeString(directory.resolve(name+"-graph.tsv"),edges).toString()));
        args.addAll(List.of(options));
        return run(code,name,args.toArray(String[]::new));
    }

    private Path run(int expected, String name, String... extra) throws IOException {
        Path out = directory.resolve(name);
        var args = new ArrayList<>(List.of("--method","leiden","--engine","java","--seed","17","--out",out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int code = CellEmbeddingCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,code,log.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            String token = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(token));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(token));
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }
}
