/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.List;
import org.jlinalg.stats.NumpyRandomState;

/** Three-state sibling IBD model for unphased hard calls. See docs/snipar.md. */
final class SniparModel {
    private SniparModel() {}

    record Marker(String id, long bp, double cm, byte[] calls, double frequency) {}
    record Segment(int first, int last, int state) {} // Inclusive endpoints.
    record Path(byte[] raw, byte[] smoothed, int observed, List<Segment> segments) {}

    /** np.random.randint with replacement on the sorted, pair-expanded set of sibling rows. */
    static int[] sample(int[] rows, NumpyRandomState rng) {
        int[] draw = new int[Math.min(1000, rows.length)];
        int mask = Integer.highestOneBit(rows.length - 1) * 2 - 1;
        for (int i = 0; i < draw.length; i++) {
            int index;
            do { index = rng.nextInt() & mask; } while (index >= rows.length);
            draw[i] = rows[index];
        }
        return draw;
    }

    static double adjustedR2(Marker a, Marker b, int[] draw) {
        int n = 0, sx = 0, sy = 0, xx = 0, xy = 0, yy = 0;
        for (int row : draw) {
            int x = a.calls[row], y = b.calls[row];
            if (x < 0 || y < 0) continue;
            n++;
            sx += x;
            sy += y;
            xx += x*x;
            xy += x*y;
            yy += y*y;
        }
        double vx = n*xx - sx*sx, vy = n*yy - sy*sy, cov = n*xy - sx*sy;
        if (n <= 2 || vx == 0 || vy == 0)
            throw new IllegalArgumentException("Undefined LD for " + a.id + " and " + b.id
                    + ". Use more genotyped siblings or filter rare and low-call markers");
        double r2 = cov*cov / (vx*vy);
        return r2 - (1-r2)/(n-2);
    }

    static double[] scores(List<Marker> markers, int[] draw) {
        double[] scores = new double[markers.size()];
        java.util.Arrays.fill(scores, 1.0);
        for (int i = 0; i < markers.size(); i++) {
            Marker a = markers.get(i);
            for (int j = i+1; j < markers.size(); j++) {
                Marker b = markers.get(j);
                if (b.cm - a.cm >= 1.0) break;
                double r = adjustedR2(a,b,draw);
                scores[i] += r;
                scores[j] += r;
            }
            if (!(scores[i] > 0) || !Double.isFinite(1/scores[i]))
                throw new IllegalArgumentException("Unusable LD score for " + a.id
                        + ". Check the genetic map and the sibling sample size");
        }
        return scores;
    }

    // For IBD1 the shared allele is drawn once. Conditional on that allele
    // the remaining two alleles are independent. IBD2 shares the whole call.
    static double[] emissions(double f, double error, double score) {
        double q = 1-f;
        double[][] obs = {{1-error, error/2, 0}, {error, 1-error, error}, {0, error/2, 1-error}};
        double[] result = new double[27];
        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
                double[] x = obs[a], y = obs[b];
                double x0 = q*x[0]+f*x[1], x1 = q*x[1]+f*x[2];
                double y0 = q*y[0]+f*y[1], y1 = q*y[1]+f*y[2];
                int start = 9*a + 3*b;
                result[start] = Math.log((q*x0+f*x1)*(q*y0+f*y1)) / score;
                result[start+1] = Math.log(q*x0*y0 + f*x1*y1) / score;
                result[start+2] = Math.log(q*q*x[0]*y[0] + 2*f*q*x[1]*y[1] + f*f*x[2]*y[2]) / score;
            }
        }
        return result;
    }

    static final class Chromosome {
        final List<Marker> markers;
        final double[] ld;
        private final double[][] emission;
        private final double[] stay, change, split;

        Chromosome(List<Marker> markers, int[] draw, double error) {
            this.markers = markers;
            ld = scores(markers, draw);
            int n = markers.size();
            emission = new double[n][];
            stay = new double[n];
            change = new double[n];
            split = new double[n];
            for (int i = 0; i < n; i++) {
                Marker m = markers.get(i);
                emission[i] = emissions(m.frequency,error,ld[i]);
                if (i == 0) continue;
                double distance = m.cm - markers.get(i-1).cm;
                double r = 1 - Math.pow((1 + Math.exp(-distance/50))/2, 4);
                stay[i] = Math.log(1-r);
                change[i] = Math.log(r);
                split[i] = Math.log(r/2);
            }
        }

        Path infer(int first, int second, double minimumCm) {
            int n = markers.size(), observed = 0;
            byte[] pointers = new byte[3*n], raw = new byte[n];
            double s0 = Math.log(0.25), s1 = Math.log(0.5), s2 = s0;
            for (int i = 0; i < n; i++) {
                if (i > 0) {
                    // There is no direct transition between states 0 and 2.
                    // Strict comparisons keep the lowest state on ties.
                    double a = s0+stay[i], b = s0+change[i], c = s1+split[i];
                    if (c > a) { a = c; pointers[3*i] = 1; }
                    if (s1+stay[i] > b) { b = s1+stay[i]; pointers[3*i+1] = 1; }
                    if (s2+change[i] > b) { b = s2+change[i]; pointers[3*i+1] = 2; }
                    pointers[3*i+2] = 1;
                    if (s2+stay[i] > c) { c = s2+stay[i]; pointers[3*i+2] = 2; }
                    s0 = a;
                    s1 = b;
                    s2 = c;
                }
                byte[] calls = markers.get(i).calls;
                if (calls[first] >= 0 && calls[second] >= 0) {
                    observed++;
                    int offset = 9*calls[first] + 3*calls[second];
                    s0 += emission[i][offset];
                    s1 += emission[i][offset+1];
                    s2 += emission[i][offset+2];
                }
            }
            if (!Double.isFinite(Math.max(s0, Math.max(s1,s2))))
                throw new IllegalArgumentException("No finite path. Check LD, map and error probability");
            raw[n-1] = (byte) (s0 >= s1 && s0 >= s2 ? 0 : s1 >= s2 ? 1 : 2);
            for (int i = n-1; i > 0; i--) raw[i-1] = pointers[3*i + raw[i]];
            byte[] path = smooth(raw, markers, minimumCm);
            return new Path(raw,path,observed,segments(path));
        }
    }

    static List<Segment> segments(byte[] states) {
        List<Segment> parts = new ArrayList<>();
        int start = 0;
        for (int i = 1; i <= states.length; i++) {
            if (i == states.length || states[i] != states[start]) {
                parts.add(new Segment(start,i-1,states[start]));
                start = i;
            }
        }
        return parts;
    }

    static byte[] smooth(byte[] raw, List<Marker> markers, double minimumCm) {
        byte[] path = raw.clone();
        var parts = segments(raw);
        if (parts.size() == 1) return path;
        for (int i = 0; i < parts.size(); i++) {
            Segment part = parts.get(i);
            if (markers.get(part.last).cm - markers.get(part.first).cm >= minimumCm) continue;
            boolean isLast = i == parts.size()-1;
            int replacement = parts.get(isLast ? i-1 : i+1).state;
            if (i > 0 && !isLast && parts.get(i-1).state != replacement) continue;
            // snipar 0.0.25 uses the last index as an exclusive slice bound
            // for the final multi-marker run. A final singleton is replaced.
            int stop = isLast && part.first < part.last ? part.last : part.last+1;
            java.util.Arrays.fill(path,part.first,stop,(byte)replacement);
        }
        return path;
    }
}
