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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScanpyNeighborsCliTest {
    @TempDir Path tmp;
    private static final String LINE = "cell\tPC1\tPC2\na\t0\t0\nb\t1\t0\nc\t4\t0\nd\t5.5\t0\ne\t16\t0\n";
    private record Edge(String cell, String neighbor) {}

    @Test void umapUnionsReciprocalMembershipsAndSymmetrizesOneWayEdges() throws IOException {
        Path out = run(0, "umap", LINE, "--n-neighbors", "3");
        var distances = distances(out);
        assertEquals(10, distances.size());
        check(distances, "a", "b", 1, 1);
        check(distances, "a", "c", 2, 4);
        check(distances, "c", "b", 2, 3);
        assertFalse(distances.containsKey(new Edge("c","a")));
        var weights = weights(out);
        // Each row has one nearest neighbor with weight 1. With k=3, the second
        // membership is log2(3)-1 up to the UMAP bandwidth search tolerance.
        double p = Math.log(3)/Math.log(2)-1;
        assertEquals(1, weights.get(new Edge("a","b")), 1e-7);
        assertEquals(p, weights.get(new Edge("c","a")), 2e-5);
        assertEquals(2*p-p*p, weights.get(new Edge("b","c")), 2e-5);
        assertFalse(weights.containsKey(new Edge("a","e")));
    }

    @Test void gaussianKernelUsesLocalMedianOfSquaredDistancesAndReverseEdges() throws IOException {
        Path out = run(0, "gauss", LINE, "--n-neighbors", "3", "--method", "gauss");
        // a sees b,c at 1,4. c sees d,b at 1.5,3. Only a selected the other cell.
        double va = (1 + 16)/2.0, vc = (2.25 + 9)/2.0;
        double expected = Math.sqrt(2*Math.sqrt(va*vc)/(va+vc))*Math.exp(-16/(va+vc));
        var weights = weights(out);
        assertEquals(expected, weights.get(new Edge("c","a")), 1e-10);
        assertFalse(weights.containsKey(new Edge("a","e")));
    }

    @Test void twoNeighborsIncludeSelfAndBreakDistanceTiesByInputIndex() throws IOException {
        String points = "cell\tPC1\tPC2\ncenter\t0\t2\nz\t1\t2\na\t-1\t2\nfar\t4\t2\n";
        Path out = run(0, "ties", points, "--n-neighbors", "2", "--method", "umap");
        var rows = distances(out);
        assertEquals(4, rows.size());
        check(rows,"center","z",1,1);
        check(rows,"far","z",1,3);
        assertFalse(rows.containsKey(new Edge("center","a")));
        var weights = weights(out);
        assertEquals(6, weights.size());
        for (double weight : weights.values()) assertEquals(1, weight, 1e-7);
    }

    @Test void gzipQuotedCellIdsAndChoiceOfMetricPreserveIdentity() throws IOException {
        String points = "cell\tPC1\tPC2\n\"sample A\"\t1\t0\nb\t4\t4\nc\t0\t7\nd\t-3\t-5\n";
        for (String metric : List.of("euclidean", "manhattan", "cosine")) {
            double expected = switch (metric) {
                case "euclidean" -> 5;
                case "manhattan" -> 7;
                default -> 1 - 1/Math.sqrt(2);
            };
            var rows = distances(run(0, metric + "-gz", points, "--n-neighbors","2","--metric",metric));
            check(rows,"sample A","b",1,expected);
        }
        var first = distances(run(0,"first",points,"--n-neighbors","2","--n-pcs","1"));
        check(first,"sample A","c",1,1);
    }

    @Test void defaultNeighborhoodHasFourteenOtherCells() throws IOException {
        var points = new StringBuilder("cell\tPC1\tPC2\n");
        for (int i = 0; i < 16; i++) points.append("x").append(i).append('\t').append(i*i).append("\t0\n");
        var rows = distances(run(0, "default", points.toString()));
        assertEquals(16*14, rows.size());
        check(rows,"x0","x14",14,196);
        assertFalse(rows.containsKey(new Edge("x0","x15")));
    }

    @Test void malformedMatricesAndInvalidOptionsFailWithoutPublishingGraphs() throws IOException {
        run(2, "dup", LINE.replace("\nb\t", "\na\t"), "--n-neighbors","3");
        run(2, "header", LINE.replace("PC2", "PC1"), "--n-neighbors","3");
        run(2, "nan", LINE.replace("5.5", "NaN"), "--n-neighbors","3");
        run(2, "width", LINE.replace("16\t0", "16"), "--n-neighbors","3");
        run(2, "small", LINE, "--n-neighbors","1");
        run(2, "large", LINE, "--n-neighbors","5");
        run(2, "pcs", LINE, "--n-neighbors","3", "--n-pcs","3");
        run(2, "badmetric", LINE, "--n-neighbors","3", "--metric","unknown");
        run(2, "badkernel", LINE, "--n-neighbors","3", "--method","unknown");
    }

    @Test void absentInputSkipsWithoutPublishingGraphs() throws IOException {
        run(3, "missing", null, "--n-neighbors", "3");
    }

    @Test void jaccardAveragesOneSidedSharedNeighborScoresAndDropsZeros() throws IOException {
        Path out = run(0,"overlap",LINE,"--n-neighbors","3","--method","jaccard");
        var graph = weights(out);
        assertEquals(1.0/3, graph.get(new Edge("a","b")),1e-12);
        assertEquals(1.0/6, graph.get(new Edge("a","c")),1e-12);
        assertFalse(graph.containsKey(new Edge("a","d")));
        Path empty = run(0,"isolates",LINE,"--n-neighbors","2","--method","jaccard");
        assertTrue(weights(empty).isEmpty());
        assertTrue(Files.readString(empty.resolve("WARNINGS.md")).contains("no positive edges"));
    }

    @Test void explicitZeroDistancesAndCutoffTiesRemainAuditable() throws IOException {
        String data = "cell\tlatent_2\nz\t0\na\t1\nb\t-1\nc\t1\n";
        Path out = run(0,"zeros",data,"--n-neighbors","2","--solver","bisection");
        check(distances(out),"a","c",1,0);
        String report = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(report.contains("cutoff") && report.contains("zero-distance"));
        run(2,"degenerate",data,"--n-neighbors","2","--method","gauss");
        run(2,"solver",data,"--n-neighbors","2","--method","gauss","--solver","newton");
        run(2,"unknown",data,"--n-neighbors","2","--solver","other");
    }

    @Test void exportedGraphCanBeReadByCellEmbedWithoutDoubleCounting() throws IOException {
        Path out = run(0,"export",LINE,"--n-neighbors","3","--export-umap","true");
        var ids = UmapTables.nodes(out.resolve("results/nodes.tsv"));
        assertEquals(List.of("a","b","c","d","e"),ids);
        var graph = UmapTables.graph(out.resolve("results/graph.tsv"),ids);
        var wanted = weights(out);
        assertEquals(wanted.size(),graph.weights().length);
        for (int i = 0; i < ids.size(); i++)
            for (int p = graph.offsets()[i]; p < graph.offsets()[i+1]; p++)
                assertEquals(wanted.get(new Edge(ids.get(i),ids.get(graph.columns()[p]))),graph.weights()[p],0);
    }

    private static void check(Map<Edge,Map<String,String>> rows, String src, String dst, int rank, double distance) {
        var row = rows.get(new Edge(src,dst));
        assertNotNull(row);
        assertEquals(rank, Integer.parseInt(row.get("rank")));
        assertEquals(distance, Double.parseDouble(row.get("distance")), 1e-8);
    }

    private static Map<Edge,Map<String,String>> distances(Path out) throws IOException {
        var result = new HashMap<Edge,Map<String,String>>();
        try (var rows = AnalysisFileSupport.open(out.resolve("results/distances.tsv"),"cell","neighbor","rank","distance")) {
            for (var row : rows) {
                var edge = new Edge(row.get("cell"),row.get("neighbor"));
                assertNotEquals(edge.cell(),edge.neighbor());
                assertNull(result.put(edge,row.toMap()));
            }
        }
        return result;
    }

    private static Map<Edge,Double> weights(Path out) throws IOException {
        var result = new HashMap<Edge,Double>();
        try (var rows = AnalysisFileSupport.open(out.resolve("results/connectivities.tsv"),"cell","neighbor","connectivity")) {
            for (var row : rows) {
                var edge = new Edge(row.get("cell"),row.get("neighbor"));
                assertNotEquals(edge.cell(),edge.neighbor());
                double value = Double.parseDouble(row.get("connectivity"));
                assertTrue(value > 0 && value <= 1.000001);
                assertNull(result.put(edge,value));
            }
        }
        result.forEach((edge,v) -> assertEquals(v, result.get(new Edge(edge.neighbor(),edge.cell())), 1e-7));
        return result;
    }

    private Path run(int expected, String name, String contents, String... options) throws IOException {
        boolean gzip = name.endsWith("-gz");
        Path matrix = tmp.resolve(name + (gzip ? ".tsv.gz" : ".tsv"));
        if (gzip) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(matrix))) {
                stream.write(contents.getBytes(StandardCharsets.UTF_8));
            }
        } else if (contents != null) Files.writeString(matrix, contents);
        Path out = tmp.resolve(name);
        var args = new ArrayList<>(List.of("neighbors", "--matrix", matrix.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = ScanpyWorkflowCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, log.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("results/distances.tsv")));
            assertFalse(Files.exists(out.resolve("results/connectivities.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        }
        return out;
    }
}
