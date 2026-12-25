/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;
import org.jlinalg.cli.ReporterBounds.Range;
import static org.junit.jupiter.api.Assertions.*;

class ReporterBoundsTest {
    private static final int[][] TWO = {{0,1,2},{3,4,5}};

    private static double log2(double x) { return Math.log(x)/Math.log(2); }

    private static void covers(Range r, double x, String label) {
        assertTrue(r.contains(x), () -> label+" excludes "+x+" from "+r);
    }

    @Test void decimalStepDependsOnMagnitudeAndSignificantDigits() throws IOException {
        for (String s : List.of("58256","58256.0","5.8256E4")) {
            Range r = ReporterBounds.log(s, 5);
            covers(r, log2(58255.5), s);
            covers(r, log2(58256.5), s);
            covers(r, log2(58255.90693), s);
        }
        Range tiny = ReporterBounds.log("0.0012345", 5);
        covers(tiny, log2(0.00123445), "small lower");
        covers(tiny, log2(0.00123455), "small upper");
        Range boundary = ReporterBounds.log("1e5", 5);
        covers(boundary, log2(99995), "power of ten lower");
        covers(boundary, log2(100005), "power of ten upper");
        Range fewer = ReporterBounds.log("12340", 4);
        covers(fewer, log2(12335), "four digits lower");
        covers(fewer, log2(12345), "four digits upper");
    }

    @Test void invalidOrOffGridMeasurementsCannotBecomePointValues() {
        for (String s : List.of("", "NA", "0", "0.0", "-1", "1e-999", "1e999", "NaN",
                "Infinity", "0x1p1", "58256.1", "0.000123456"))
            assertThrows(IOException.class, () -> ReporterBounds.log(s, 5), s);
    }

    @Test void medianCoversAllEndpointOrderingsWithOddAndEvenCounts() {
        // Several intervals can exchange order at the middle of the sorted column.
        for (int n : new int[]{1, 4, 5, 6}) {
            Range[][] box = new Range[n][6];
            for (int i=0; i<n; i++) for (int j=0; j<6; j++) {
                double x = (i+j)%3 - j;
                box[i][j] = new Range(x-0.25*i, x+0.5*(n-i));
            }
            Range[] medians = ReporterBounds.medians(box);
            assertEquals(6, medians.length);
            for (int j=0; j<6; j++) for (int mask=0; mask<(1<<n); mask++) {
                double[] sample = new double[n];
                for (int i=0; i<n; i++)
                    sample[i] = (mask & (1<<i))==0 ? box[i][j].lo() : box[i][j].hi();
                Arrays.sort(sample);
                covers(medians[j], (sample[(n-1)/2]+sample[n/2])/2, "median channel "+j);
            }
        }
    }

    private static void checkTest(Range[] box, int[][] groups, double[] x) {
        var band = ReporterBounds.test(box, groups);
        var t = PerseusStatistics.two(x, groups[0], groups[1], false, 0);
        covers(band.effect(), t.difference(), "difference");
        covers(band.se(), t.se(), "pooled SE");
        covers(band.p(), t.p(), "two-sided P");
    }

    @Test void pooledBoundsCoverEveryCornerAndEveryBalancedGrouping() {
        var stream = new PerseusStatistics.Draws(7);
        Range[] box = {new Range(-2,-1), new Range(0,2), new Range(-1,0),
                       new Range(0.25,0.5), new Range(0.5,3), new Range(-0.5,1)};
        for (int d=0; d<24; d++) {
            int[][] groups = d==0 ? TWO : stream.balance(TWO);
            for (int mask=0; mask<64; mask++) {
                double[] row = new double[6];
                for (int j=0; j<6; j++) row[j] = (mask & (1<<j))==0 ? box[j].lo() : box[j].hi();
                checkTest(box, groups, row);
            }
        }
    }

    @Test void possibleZeroWithinGroupVariancePreservesPerseusConvention() {
        Range a = new Range(1,1.25), b = new Range(-1,-0.75);
        Range[] box = {a,a,a,b,b,b};
        checkTest(box, TWO, new double[]{1,1,1,-1,-1,-1});
        checkTest(box, TWO, new double[]{1,1,1.25,-1,-1,-0.75});
        checkTest(box, TWO, new double[]{1,1,1.00001,-1,-1,-1});
    }

    private static PerseusStatistics.Report checkDecisions(ReporterBounds.Decision[] bands,
                                                           double[][] point, int draws, int seed) {
        var observed = PerseusStatistics.permutation(point, TWO, false, 0, draws, seed);
        assertEquals(point.length, bands.length);
        for (int i=0; i<bands.length; i++) {
            covers(bands[i].q(), observed.q()[i], "permutation q for row "+i);
            switch (bands[i].status()) {
                case "STABLE_PASS" -> assertTrue(observed.selected()[i], "unexpected loss at "+i);
                case "STABLE_FAIL" -> assertFalse(observed.selected()[i], "unexpected gain at "+i);
                case "UNRESOLVED" -> { }
                default -> fail("Unknown decision "+bands[i].status());
            }
        }
        return observed;
    }

    @Test void seededPooledPermutationsCoverPointsTiesAndJointPerturbations() {
        Random rng = new Random(144);
        int n = 23;
        for (int[] setting : new int[][]{{1,0},{19,-7},{43,7},{31,101}}) {
            int draws = setting[0], seed = setting[1];
            Range[][] box = new Range[n][6];
            for (int i=0; i<n-1; i++) for (int j=0; j<6; j++) {
                double center = rng.nextGaussian() + (j<3 && i%3==0 ? 8 : 0);
                double width = switch (i%4) {
                    case 0 -> 0;
                    case 1 -> 0.00003;
                    case 2 -> 0.05;
                    default -> 1.25;
                };
                box[i][j] = new Range(center-width, center+width);
            }
            box[n-1] = box[0].clone(); // A tied observed P must share its denominator.
            var bands = ReporterBounds.decisions(box, draws, seed);
            for (int k=0; k<20; k++) {
                double[][] point = new double[n][6];
                for (int i=0; i<n; i++) for (int j=0; j<6; j++) {
                    Range r = box[i][j];
                    point[i][j] = switch (k) {
                        case 0 -> r.lo();
                        case 1 -> r.hi();
                        case 2 -> (r.lo()+r.hi())/2;
                        default -> r.lo()+rng.nextDouble()*(r.hi()-r.lo());
                    };
                }
                var observed = checkDecisions(bands, point, draws, seed);
                assertEquals(observed.q()[0], observed.q()[n-1]);
            }
        }
    }

    @Test void incompatibleSelectionOutcomesRequireUnresolvedStatus() {
        Range[][] box = new Range[1][6];
        Arrays.fill(box[0], new Range(-2,2));
        var decisions = ReporterBounds.decisions(box, 41, 7);
        var high = checkDecisions(decisions, new double[][]{{1,1.1,1.2,-1,-1.1,-1.2}}, 41, 7);
        var nullRow = checkDecisions(decisions, new double[][]{{-1,0,1,-1,0,1}}, 41, 7);
        assertTrue(high.selected()[0]);
        assertFalse(nullRow.selected()[0]);
        assertEquals("UNRESOLVED", decisions[0].status());
    }
}
