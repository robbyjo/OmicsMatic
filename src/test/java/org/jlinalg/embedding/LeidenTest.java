/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import static org.junit.jupiter.api.Assertions.*;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Random;
import org.junit.jupiter.api.Test;

class LeidenTest {
    @Test void connectedNondecreasingPartitionsFromArbitraryWarmStarts() {
        var r = new Random(184);
        for (int t = 0; t < 60; t++) {
            int n = 4 + r.nextInt(30);
            var edges = new ArrayList<Leiden.Edge>();
            for (int i = 0; i < n; i++)
                for (int j = i+1; j < n; j++)
                    if (i == 0 && j == 1 || r.nextDouble() < 0.17)
                        edges.add(new Leiden.Edge(i,j,0.01 + r.nextDouble()*3));
            var graph = edges.toArray(Leiden.Edge[]::new);
            int[] warm = r.ints(n,0,n/2).toArray();
            int[] copy = warm.clone();
            for (var objective : Leiden.Objective.values()) {
                double gamma = 0.01 + r.nextDouble()*1.2;
                var fit = Leiden.fit(n,graph,objective,gamma,-1,0.01,new Random(t),warm);
                assertTrue(fit.stable());
                assertArrayEquals(copy,warm);
                assertEquals(n,Arrays.stream(fit.sizes()).sum());
                assertEquals(raw(graph,fit.membership(),objective,gamma),fit.quality(),1e-10);
                assertTrue(fit.quality()+1e-10 >= raw(graph,warm,objective,gamma));
                for (int c = 0; c < fit.sizes().length; c++) {
                    if (c > 0) assertTrue(fit.sizes()[c-1] >= fit.sizes()[c]);
                    boolean[] visited = new boolean[n];
                    int reached = 0;
                    for (int i = 0; i < n; i++) if (fit.membership()[i] == c) {
                        visited[i] = true;
                        reached++;
                        break;
                    }
                    for (int pass = 0; pass < n; pass++) {
                        int before = reached;
                        for (var edge : graph) {
                            int i = edge.from(), j = edge.to();
                            if (fit.membership()[i] == c && fit.membership()[j] == c && visited[i] != visited[j]) {
                                visited[i] = visited[j] = true;
                                reached++;
                            }
                        }
                        if (reached == before) break;
                    }
                    assertEquals(fit.sizes()[c],reached);
                }
            }
        }
    }

    private static double raw(Leiden.Edge[] graph, int[] labels, Leiden.Objective objective, double gamma) {
        double total = 0, raw = 0;
        double[] degree = new double[labels.length];
        for (var edge : graph) {
            total += 2*edge.weight();
            degree[edge.from()] += edge.weight();
            degree[edge.to()] += edge.weight();
            if (labels[edge.from()] == labels[edge.to()]) raw += 2*edge.weight();
        }
        for (int i = 0; i < labels.length; i++)
            for (int j = 0; j < labels.length; j++)
                if (labels[i] == labels[j])
                    raw -= objective == Leiden.Objective.RB ? gamma*degree[i]*degree[j]/total : i == j ? 0 : gamma;
        return raw;
    }

    @Test void rejectMalformedEdgeSetsAndInvalidWarmStarts() {
        var edge = new Leiden.Edge(0,1,1);
        for (var bad : new Leiden.Edge[][]{{edge,edge},{new Leiden.Edge(1,0,1)},
                {new Leiden.Edge(0,1,Double.NaN)},{new Leiden.Edge(0,0,1)},{new Leiden.Edge(0,2,1)}})
            assertThrows(IllegalArgumentException.class,() ->
                    Leiden.fit(2,bad,Leiden.Objective.RB,1,2,0.01,new Random(1),null));
        assertThrows(IllegalArgumentException.class,() -> Leiden.fit(2,new Leiden.Edge[]{edge},
                Leiden.Objective.CPM,1,2,0.01,new Random(1),new int[]{0,2}));
    }
}
