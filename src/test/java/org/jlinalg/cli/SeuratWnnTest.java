/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratWnnTest {
    @TempDir Path dir;
    private static final String HEADER = "cell pc1 pc2";
    private static final String[] A = {"01 1 0","1 1 1","2 0 1","3 -2 1","4 -1 -1","5 0 -2","6 1 -1"};
    private static final String[] B = {"01 1 2","1 -4 1","2 1 -2","3 1 -1","4 2 1","5 -1 -2","6 1 0"};
    private static final String[] OPT = {"--k","3","--range","5"};

    private Path table(String header,String... rows) throws IOException {
        StringJoiner text = new StringJoiner("\n","","\n").add(header);
        for (String row : rows) text.add(row);
        return Files.writeString(Files.createTempFile(dir,"table with spaces ",".tsv"),text.toString().replace(' ','\t'));
    }

    private Path run(int expected,Path a,Path b,String... extras) throws IOException {
        var output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("seurat-groups","wnn","--first",a.toString(),"--second",b.toString(),
                "--out",output.toString()));
        args.addAll(List.of(extras));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,JLinAlgCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertTrue(Files.exists(output.resolve("WARNINGS.md")));
        for (String file : List.of("weights","neighbors","wknn","wsnn"))
            assertEquals(expected==0,Files.exists(output.resolve(file+".tsv")),file);
        if (expected!=0) assertTrue(log.toString(UTF_8).contains(expected==3 ? "SKIP3" : "FAIL2"));
        return output;
    }

    private List<String> field(Path result,String name,String column) throws IOException {
        List<String> lines = Files.readAllLines(result.resolve(name+".tsv"));
        int index = Arrays.asList(lines.get(0).split("\t")).indexOf(column);
        return lines.stream().skip(1).map(line -> line.split("\t",-1)[index]).toList();
    }

    private double first(Path result,String name,String column) throws IOException {
        return Double.parseDouble(field(result,name,column).get(0));
    }

    @Test void alignExactIdsAndCheckFullGraph() throws Exception {
        Path a = table(HEADER,A);
        Path ref = run(0,a,table(HEADER,B),OPT);
        var reordered = B.clone();
        Collections.reverse(Arrays.asList(reordered));
        Path out = run(0,a,table(HEADER,reordered),OPT);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Reordered"));
        for (String file : List.of("weights","neighbors","wknn","wsnn"))
            assertEquals(-1,Files.mismatch(out.resolve(file+".tsv"),ref.resolve(file+".tsv")));
        var cells = field(out,"weights","cell");
        assertEquals(List.of("01","1","2","3","4","5","6"),cells);
        var x = field(out,"weights","first");
        var y = field(out,"weights","second");
        for (int i=0; i<7; i++) assertEquals(1,Double.parseDouble(x.get(i))+Double.parseDouble(y.get(i)),1e-14);
        assertEquals(21,field(out,"neighbors","rank").size());
        var sets = new HashMap<String,Set<String>>();
        for (String id : cells) sets.put(id,new HashSet<>());
        for (String row : Files.readAllLines(out.resolve("neighbors.tsv")).subList(1,22)) {
            String[] r = row.split("\t");
            assertNotEquals(r[0],r[2]);
            assertTrue(sets.get(r[0]).add(r[2]));
            assertTrue(Double.parseDouble(r[3]) >= 0);
        }
        for (String graph : List.of("wknn","wsnn")) {
            var lines = Files.readAllLines(out.resolve(graph+".tsv"));
            Map<String,Double> edges = new HashMap<>();
            for (String line : lines.subList(1,lines.size())) {
                String[] r = line.split("\t");
                assertNull(edges.put(r[0]+":"+r[1],Double.valueOf(r[2])));
            }
            for (String u : cells) for (String v : cells) {
                Set<String> common = new HashSet<>(sets.get(u));
                common.retainAll(sets.get(v));
                boolean connected = u.equals(v) || sets.get(u).contains(v) || sets.get(v).contains(u);
                double expected = graph.equals("wsnn") ? common.size()/(6.-common.size()) : (connected ? 1 : 0);
                assertEquals(expected,edges.getOrDefault(u+":"+v,0.),1e-14);
            }
        }
    }

    @Test void exactTieOrderUsesRowIndex() throws Exception {
        double[][] x = {{0,0},{1,0},{0,-1},{-1,0},{0,1}};
        var r = SeuratWnnInput.exact(x,3,4);
        assertArrayEquals(new int[]{0,1,2},r.within()[0]);
        assertArrayEquals(new int[]{1,2,3},r.candidates()[0]);
    }

    @Test void tiePoolExtendsPastK() throws Exception {
        int[][] rows = {{0,1,2},{1,3,4},{2,4,5},{3,0,5},{4,5,0},{5,2,3}};
        double[][] x = {{0},{1},{2},{3},{7},{10}};
        double[] sigma = new SeuratWnnGraph(rows).bandwidth(x,new double[6],2,List.of("0","1","2","3","4","5"));
        assertEquals(2*(3+7+10)/3.,sigma[0],1e-14);
    }

    @Test void identicalInputsBalanceWeights() throws Exception {
        Path out = run(0,table(HEADER,A),table(HEADER,A),OPT);
        for (String value : field(out,"weights","first")) assertEquals(.5,Double.parseDouble(value));
        assertEquals(Math.sqrt(2-Math.sqrt(2)),first(out,"weights","nearest_first"),1e-14);
    }

    @Test void selectedDimensionsAndUnscaledDistances() throws Exception {
        String[] padded = Arrays.stream(B).map(s -> s.replaceFirst(" "," 999 ")).toArray(String[]::new);
        Path a = table(HEADER,A);
        Path out = run(0,a,table("cell drop pc1 pc2",padded),"--second-dims","2:3","--l2","false",
                "--sd-scale","1.4","--prune","1","--k","3","--range","5");
        assertEquals(1,first(out,"weights","nearest_first"));
        assertTrue(field(out,"wsnn","weight").stream().allMatch(s -> Double.parseDouble(s)==1));
        assertTrue(field(out,"wsnn","cell").size()>=7);
    }

    @Test void missingOrUnsupportedInputs() throws Exception {
        Path a = table(HEADER,A), b = table(HEADER,B);
        run(3,a,dir.resolve("missing.tsv"),OPT);
        run(3,a,b,"--first-knn",a.toString());
        run(3,a,b,"--smooth","true");
    }

    @Test void failOnMismatchedCellsAndDuplicates() throws Exception {
        Path a = table(HEADER,A);
        run(2,a,a,OPT);
        run(2,a,table(HEADER,Arrays.copyOf(B,6)),OPT);
        run(2,a,table(HEADER,"x 1 0","x 2 1"),OPT);
    }

    @Test void failOnUnusableNumbers() throws Exception {
        Path a = table(HEADER,A);
        for (String bad : List.of("NaN","Infinity","0x1.0p3","1e-900","NA","0")) {
            String[] b = B.clone();
            b[0] = "01 "+bad+" 0";
            run(2,a,table(HEADER,b),OPT);
        }
    }

    @Test void rejectBadOptions() throws Exception {
        Path a = table(HEADER,A), b = table(HEADER,B);
        run(2,a,b);
        run(2,a,b,"--range","3","--k","3");
        run(2,a,b,"--first-dims","2:3");
        run(2,a,b,"--first-dims","2:2");
        run(2,a,b,"--sd-scale","0");
        run(2,a,b,"--prune","1.1");
    }

    @Test void rejectCoincidentCellsAndZeroBandwidth() throws Exception {
        String[] b = B.clone();
        b[0] = "01 1 0";
        run(2,table(HEADER,A),table(HEADER,b),OPT);
        assertThrows(IOException.class, () -> new SeuratWnnGraph(new int[][]{{0,1},{1,0}})
                .bandwidth(new double[][]{{1},{2}},new double[]{1,1},1,List.of("a","b")));
    }

    @Test void malformedRankTablesDoNotFallBackToExact() throws Exception {
        String h = "cell rank weight_cell weight_distance candidate";
        Path a = table(HEADER,A), b = table(HEADER,B);
        Path second = table(h,"01 1 01 0 01");
        for (String row : List.of("01 2 2 12 2","01 2 1 1 01","01 3 1 0 3","01 2 x 0 1","01 2 1 0.76536686473 1")) {
            Path first = table(h,"01 1 01 0 01",row);
            run(2,a,b,"--k","3","--range","5","--first-knn",first.toString(),"--second-knn",second.toString());
        }
    }
}
