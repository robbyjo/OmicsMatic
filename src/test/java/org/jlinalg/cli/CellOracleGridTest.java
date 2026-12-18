/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;

import static org.jlinalg.cli.CellOracleGrid.*;
import static org.junit.jupiter.api.Assertions.*;

class CellOracleGridTest {
    private static final Cell A = new Cell(.2, .1, 1, -1, 2, 3);
    private static final Cell B = new Cell(3.8, 1.9, -2, -.75, .25, -.5);
    private static final Cell C = new Cell(2.4, .3, .5, 1.2, -.4, 2.5);

    private static void point(Point p, double... expected) {
        assertArrayEquals(expected, new double[]{p.x(), p.y(), p.mass(), p.dx(), p.dy(), p.rx(), p.ry()}, 2e-14);
    }

    @Test void usesGlobalLimitsSequentialPaddingAndRawDensity() {
        Point[] g = project(List.of(A, B, C), 3, 2, .5, 0, 4, 0, 2);
        assertEquals(9, g.length);
        assertEquals(2.00125, g[1].x(), 1e-15);
        assertEquals(g[0].y(), g[1].y());
        assertEquals(g[0].x(), g[3].x());
        assertEquals(1.000625, g[3].y(), 1e-15);
        point(g[0], -.1, -.05, .46543118868444955, .46393598967359506, -.45885231303668966,
                .9236854221167974, 1.3947983670424942);
        point(g[4], 2.00125, 1.000625, .3194938145433921, .11100641324837524, .3453749921138803,
                -.11512499737129345, .7402459435304952);
        point(g[8], 4.1025, 2.05125, .46589076824210796, -.9214050284426631, -.34132439990916985,
                .11377479996972327, -.22049357447119067);
    }

    @Test void fullyIncludedTieAveragesBothShiftsAtHighMass() {
        List<Cell> cells = List.of(new Cell(0, 2, 1, 4, -8, 10), new Cell(0, 2, -5, 2, 4, 2));
        Point[] g = project(cells, 3, 2, .5, 0, 1, 2, 2);
        double sigma = .5 * (1.050625 / 2) / 2;
        double mass = 2 * Math.exp(-.5 * Math.pow(.025 / sigma, 2)) / (Math.sqrt(2 * Math.PI) * sigma);
        assertTrue(mass > 1);
        point(g[0], -.025, 2, mass, -2, 3, -2, 6);
        assertEquals(g[0], g[3]);
    }

    @Test void underflowYieldsZeroMassAndZeroShifts() {
        Point[] g = project(List.of(A), 3, 1, .00001, 0, 4, 0, 2);
        point(g[8], 4.1025, 2.05125, 0, 0, 0, 0, 0);
    }

    @Test void cutoffChecksAllTiedShiftsIncludingRandomizedOnes() {
        Cell p = new Cell(0, 1, 1, 2, 3, 4);
        Cell q = new Cell(1, 0, 1, 2, 3, 5);
        var error = assertThrows(IllegalArgumentException.class,
                () -> project(List.of(p, p, q), 2, 1, .5, 0, 1, 0, 1));
        assertTrue(error.getMessage().contains("tie"));
        assertThrows(IllegalArgumentException.class,
                () -> project(List.of(A, new Cell(.2, .1, 2, -1, 2, 3)), 3, 1, .5, 0, 4, 0, 2));
        assertArrayEquals(project(List.of(p), 4, 1, .5, 0, 1, 0, 1),
                project(List.of(p, p, p), 4, 1, .5, 0, 1, 0, 1));
    }

    @Test void boundedSelectionMatchesIndependentFullSort() {
        Random r = new Random(54);
        var cells = new ArrayList<Cell>();
        for (int i = 0; i < 178; i++) cells.add(new Cell(r.nextDouble(), r.nextDouble(),
                r.nextGaussian(), r.nextGaussian(), r.nextGaussian(), r.nextGaussian()));
        double sigma = .7 * 1.050625 / 6;
        for (int k : new int[]{1, 2, 7, 100, 177, 178}) {
            for (Point p : project(cells, 7, k, .7, 0, 1, 0, 1)) {
                var all = new ArrayList<>(cells);
                all.sort(Comparator.comparingDouble(c -> Math.hypot(c.x() - p.x(), c.y() - p.y())));
                double[] sums = new double[5];
                for (Cell c : all.subList(0, k)) {
                    double z = Math.hypot(c.x() - p.x(), c.y() - p.y()) / sigma;
                    double w = Math.exp(-.5 * z * z) / (Math.sqrt(2 * Math.PI) * sigma);
                    double[] shifts = {1, c.dx(), c.dy(), c.rx(), c.ry()};
                    for (int j = 0; j < sums.length; j++) sums[j] += w * shifts[j];
                }
                for (int j = 1; j < sums.length; j++) sums[j] /= Math.max(1, sums[0]);
                assertArrayEquals(sums, new double[]{p.mass(), p.dx(), p.dy(), p.rx(), p.ry()}, 2e-12);
            }
        }
    }

    @Test void rejectsInvalidGridAndInput() {
        var cells = List.of(A);
        for (int k : new int[]{-1, 0, 2})
            assertThrows(IllegalArgumentException.class, () -> project(cells, 3, k, .5, 0, 4, 0, 2));
        for (int n : new int[]{-1, 0, 1, 50_000})
            assertThrows(IllegalArgumentException.class, () -> project(cells, n, 1, .5, 0, 4, 0, 2));
        for (double s : new double[]{0, -1, Double.POSITIVE_INFINITY, Double.NaN})
            assertThrows(IllegalArgumentException.class, () -> project(cells, 3, 1, s, 0, 4, 0, 2));
        assertThrows(IllegalArgumentException.class, () -> project(List.of(), 3, 1, .5, 0, 4, 0, 2));
        assertThrows(IllegalArgumentException.class, () -> project(cells, 3, 1, .5, 4, 0, 0, 2));
        assertThrows(IllegalArgumentException.class, () -> project(cells, 3, 1, .5, 0, 0, 0, 0));
        assertThrows(IllegalArgumentException.class, () -> project(cells, 3, 1, .5, 0, 4, 0, Double.NaN));
    }

    @Test void rejectsNonfiniteCellsAndOutputOverflow() {
        for (Cell c : List.of(new Cell(.1, .1, 0, 0, Double.NaN, 0),
                new Cell(Double.NEGATIVE_INFINITY, 0, 0, 0, 0, 0),
                new Cell(0, 0, Double.MAX_VALUE, 0, 0, 0))) {
            assertThrows(IllegalArgumentException.class, () -> project(List.of(c), 4, 1, .5, 0, 1, 0, 1));
        }
    }
}
