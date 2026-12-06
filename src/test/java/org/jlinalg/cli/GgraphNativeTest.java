/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GgraphNativeTest {
    @TempDir Path dir;

    Map<String,String> input(String nodes,String edges) throws Exception {
        Path v = dir.resolve("v.tsv"), e = dir.resolve("e.tsv");
        Files.writeString(v,nodes); Files.writeString(e,edges);
        return new HashMap<>(Map.of("nodes",v.toString(),"edges",e.toString()));
    }

    @Test void frMatchesOriginalDisconnectedGraphAndUsesExplicitWeights() throws Exception {
        var opts = input("name\na\nb\nc\nd\n","from\tto\tweight\na\tb\t1\nb\tc\t5\na\tc\t50\n");
        opts.putAll(Map.of("algorithm","fr","seed","47","iterations","5"));
        GgraphNative.run("layout",opts,dir);
        var rows = GgraphNative.Table.read(dir.resolve("nodes.tsv")).rows();
        // ggraph 2.1.0 create_layout with igraph 2.0.3, set.seed(47), unit attraction.
        double[] x = {.78106371186027346,.91180996563523831,1.30021320866913270,-.78474412417152994};
        double[] y = {1.36440992802790539,.76720441539660134,1.08266562506007413,.41655241673350396};
        for (int i = 0; i < 4; i++) {
            assertEquals(x[i],Double.parseDouble(rows.get(i)[1]),1e-14);
            assertEquals(y[i],Double.parseDouble(rows.get(i)[2]),1e-14);
        }
        opts.put("weights","weight");
        GgraphNative.run("layout",opts,dir);
        assertNotEquals(rows.get(0)[1], GgraphNative.Table.read(dir.resolve("nodes.tsv")).rows().get(0)[1]);
    }

    @Test void linearOrderAndDirectionalArcsPreserveMissingAndInfiniteWidths() throws Exception {
        var opts = input("name\tcategory\nB\t1\nA\t2\nC\t3\nD\t4\n",
            "from\tto\tvalue\nB\tA\t1\nA\tB\tNA\nA\tC\t4\nC\tD\tInf\nC\tC\t50\n");
        opts.put("algorithm","linear");
        GgraphNative.run("layout",opts,dir);
        assertEquals(List.of("name\tx\ty\tcategory","B\t1.0\t0.0\t1","A\t2.0\t0.0\t2","C\t3.0\t0.0\t3","D\t4.0\t0.0\t4"),
            Files.readAllLines(dir.resolve("nodes.tsv")));
        opts.remove("algorithm");
        opts.putAll(Map.of("nodes",dir.resolve("nodes.tsv").toString(),"geometry","arc","points","3","width-column","value","width-min",".5","width-max","1.5"));
        GgraphNative.run("edge-paths",opts,dir);
        var paths = GgraphNative.Table.read(dir.resolve("paths.tsv")).rows();
        assertEquals(12,paths.size());
        assertEquals(.375,Double.parseDouble(paths.get(1)[4]),1e-15);
        assertEquals(-.375,Double.parseDouble(paths.get(4)[4]),1e-15);
        assertEquals("0.5",paths.get(0)[5]); assertEquals("NA",paths.get(3)[5]);
        assertEquals("1.5",paths.get(6)[5]); assertEquals("Inf",paths.get(9)[5]);
        assertEquals(16,GgraphNative.Table.read(dir.resolve("control-points.tsv")).rows().size());
        assertEquals(5,GgraphNative.Table.read(dir.resolve("edges.tsv")).rows().size());
        opts.put("fold","true"); GgraphNative.run("edge-paths",opts,dir);
        assertEquals(.375,Double.parseDouble(GgraphNative.Table.read(dir.resolve("paths.tsv")).rows().get(4)[4]),1e-15);
    }

    @Test void coincidentNodesAreRemovedFromLinkButPreservedByLink0() throws Exception {
        var opts = input("name\tx\ty\na\t0\t1\nb\t0\t1\nc\t3\t-2\n","from\tto\tw\na\tb\t100\nb\tc\t2\nb\tc\t2\n");
        opts.putAll(Map.of("points","3","width-column","w"));
        var info = GgraphNative.run("edge-paths",opts,dir);
        assertEquals(1,info.get("removed_coincident_edges"));
        var rows = GgraphNative.Table.read(dir.resolve("paths.tsv")).rows();
        assertArrayEquals(new String[]{"2","2","0.5","1.5","-0.5","3.5"},rows.get(1));
        assertEquals("3",rows.get(5)[0]);
        opts.remove("points"); opts.put("geometry","link0");
        GgraphNative.run("edge-paths",opts,dir);
        rows = GgraphNative.Table.read(dir.resolve("paths.tsv")).rows();
        assertEquals("6.0",rows.get(1)[5]); assertEquals("1.0",rows.get(2)[5]);
        assertEquals(6,rows.size());
    }

    @Test void rejectsUnknownNodesAndAlgorithmOptionConflicts() throws Exception {
        var opts = input("name\na\n","from\tto\na\tb\n");
        opts.put("algorithm","linear");
        assertThrows(IllegalArgumentException.class,()->GgraphNative.run("layout",opts,dir));
        Files.writeString(Path.of(opts.get("edges")),"from\tto\n");
        opts.put("seed","1");
        assertThrows(IllegalArgumentException.class,()->GgraphNative.run("layout",opts,dir));
        opts.put("algorithm","fr"); opts.remove("seed");
        assertThrows(IllegalArgumentException.class,()->GgraphNative.run("layout",opts,dir));
    }
}
