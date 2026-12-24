/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import java.util.Comparator;
import java.util.Random;

/**
 * Weighted undirected Leiden clustering after Traag, Waltman and van Eck (2019),
 * doi:10.1038/s41598-019-41695-z. Seeded Java draws are implementation specific.
 */
public final class Leiden {
    private Leiden() {}

    public enum Objective { RB, CPM }
    public record Edge(int from, int to, double weight) {}
    public record Fit(int[] membership, int[] sizes, double quality, double normalizedQuality,
                      int iterations, int levels, boolean stable) {}

    // Internal edges of contracted vertices are constant during moves. Carry the full
    // original node mass through contraction and score on the original graph.
    private record Level(int[] offsets, int[] targets, double[] weights, double[] mass) {
        int n() { return mass.length; }

        static Level build(int n, Edge[] edges, Objective objective) {
            int[] offsets = new int[n+1];
            long prev = -1;
            for (Edge e : edges) {
                long pair = ((long)e.from << 32) | (e.to & 0xffffffffL);
                if (e.from < 0 || e.from >= e.to || e.to >= n || pair <= prev
                        || !(e.weight > 0) || !Double.isFinite(e.weight))
                    throw new IllegalArgumentException("Supply unique sorted edges i < j with finite positive weights");
                prev = pair;
                offsets[e.from+1]++;
                offsets[e.to+1]++;
            }
            for (int i = 0; i < n; i++) offsets[i+1] += offsets[i];
            int[] next = offsets.clone(), targets = new int[offsets[n]];
            double[] weight = new double[targets.length], mass = new double[n];
            for (Edge e : edges) {
                int left = next[e.from]++, right = next[e.to]++;
                targets[left] = e.to;
                targets[right] = e.from;
                weight[left] = weight[right] = e.weight;
                mass[e.from] += e.weight;
                mass[e.to] += e.weight;
            }
            if (objective == Objective.CPM) Arrays.fill(mass,1);
            return new Level(offsets,targets,weight,mass);
        }

        Level contract(int[] group, int count) {
            int[] first = new int[count], next = new int[n()];
            Arrays.fill(first,-1);
            double[] totals = new double[count];
            for (int i = n()-1; i >= 0; i--) {
                int c = group[i];
                next[i] = first[c];
                first[c] = i;
                totals[c] += mass[i];
            }
            int[] starts = new int[count+1], to = new int[targets.length], index = new int[count];
            double[] w = new double[weights.length];
            Arrays.fill(index,-1);
            int size = 0;
            for (int c = 0; c < count; c++) {
                for (int i = first[c]; i >= 0; i = next[i]) {
                    for (int p = offsets[i]; p < offsets[i+1]; p++) {
                        int other = group[targets[p]];
                        if (other == c) continue;
                        if (index[other] < starts[c]) {
                            index[other] = size;
                            to[size++] = other;
                        }
                        w[index[other]] += weights[p];
                    }
                }
                starts[c+1] = size;
            }
            return new Level(starts,Arrays.copyOf(to,size),Arrays.copyOf(w,size),totals);
        }
    }

    /** Sorted unique edges. Optional initial labels must be in [0,n). Use -1 for convergence. */
    public static Fit fit(int n, Edge[] edges, Objective objective, double resolution,
                          int iterations, double beta, Random random, int[] initial) {
        if (n < 2 || edges.length == 0 || edges.length > Integer.MAX_VALUE/2 || objective == null
                || !Double.isFinite(resolution) || resolution <= 0 || !Double.isFinite(beta) || beta <= 0
                || iterations != -1 && iterations < 1)
            throw new IllegalArgumentException("Check graph size, resolution, iterations and beta");
        Level base = Level.build(n,edges,objective);
        double twice = 2 * Arrays.stream(edges).mapToDouble(Edge::weight).sum();
        double gamma = objective == Objective.CPM ? resolution : resolution / twice;
        if (!Double.isFinite(twice) || !Double.isFinite(gamma) || !(gamma > 0)
                || !Double.isFinite(objective == Objective.RB ? resolution*twice : gamma*n*n))
            throw new IllegalArgumentException("Rescale the edge weights or resolution before clustering");
        int[] labels = initial == null ? sequence(n) : initial.clone();
        if (labels.length != n || Arrays.stream(labels).anyMatch(c -> c < 0 || c >= n))
            throw new IllegalArgumentException("Invalid initial membership");
        canonical(labels);
        int passes = 0, levels = 0;
        boolean stable;
        do {
            int[] before = labels.clone();
            levels += optimize(base,labels,gamma,beta,random);
            canonical(labels);
            stable = Arrays.equals(before,labels);
            passes++;
            if (passes >= 1000 && iterations == -1 && !stable)
                throw new IllegalStateException("No stable partition after 1000 passes. Inspect scale or set --iterations");
        } while (iterations == -1 ? !stable : passes < iterations);

        int[] sizes = new int[1 + Arrays.stream(labels).max().orElseThrow()];
        double[] mass = new double[sizes.length];
        for (int i = 0; i < n; i++) {
            sizes[labels[i]]++;
            mass[labels[i]] += base.mass[i];
        }
        double within = 2 * Arrays.stream(edges).filter(e -> labels[e.from] == labels[e.to])
                .mapToDouble(Edge::weight).sum();
        double raw = within - Arrays.stream(mass).map(v ->
                gamma * v * (objective == Objective.CPM ? v-1 : v)).sum();
        double normalized = (raw - (objective == Objective.CPM ? resolution*n : 0)) / twice;
        if (!Double.isFinite(raw) || !Double.isFinite(normalized))
            throw new IllegalArgumentException("Nonfinite quality. Inspect weights and resolution");
        return new Fit(labels,sizes,raw,normalized,passes,levels,stable);
    }

    private static int optimize(Level level, int[] result, double gamma, double beta, Random rng) {
        int[] map = sequence(level.n());
        int[] labels = result.clone();
        int levels = 0;
        while (true) {
            levels++;
            move(level,labels,gamma,rng);
            int communities = connected(level,labels);
            if (communities == level.n()) break;
            int[] group = refine(level,labels,gamma,beta,rng);
            int count = compact(group);
            if (count == level.n()) {
                // No reduction from refinement. Contract the connected parent partition.
                group = labels;
                count = communities;
            }
            int[] warm = new int[count];
            for (int i = 0; i < group.length; i++) warm[group[i]] = labels[i];
            for (int i = 0; i < map.length; i++) map[i] = group[map[i]];
            level = level.contract(group,count);
            labels = warm;
        }
        for (int i = 0; i < result.length; i++) result[i] = labels[map[i]];
        return levels;
    }

    private static int[] sequence(int n) {
        int[] a = new int[n];
        Arrays.setAll(a,i -> i);
        return a;
    }

    private static int[] permutation(int n, Random rng) {
        int[] a = sequence(n);
        for (int i = n-1; i > 0; i--) {
            int j = rng.nextInt(i+1);
            int t = a[i];
            a[i] = a[j];
            a[j] = t;
        }
        return a;
    }

    private static int compact(int[] labels) {
        int[] id = new int[labels.length];
        Arrays.fill(id,-1);
        int count = 0;
        for (int i = 0; i < labels.length; i++) {
            if (id[labels[i]] < 0) id[labels[i]] = count++;
            labels[i] = id[labels[i]];
        }
        return count;
    }

    private static void canonical(int[] labels) {
        int count = compact(labels);
        int[] size = new int[count], rank = new int[count];
        for (int label : labels) size[label]++;
        Integer[] order = new Integer[count];
        Arrays.setAll(order,i -> i);
        Arrays.sort(order,Comparator.comparingInt((Integer i) -> -size[i]));
        for (int i = 0; i < count; i++) rank[order[i]] = i;
        for (int i = 0; i < labels.length; i++) labels[i] = rank[labels[i]];
    }

    /** Split disconnected induced components after moves, including isolates in warm starts. */
    private static int connected(Level g, int[] labels) {
        int[] component = new int[g.n()], queue = new int[g.n()];
        Arrays.fill(component,-1);
        int count = 0;
        for (int root = 0; root < g.n(); root++) {
            if (component[root] >= 0) continue;
            component[root] = count++;
            queue[0] = root;
            int end = 1;
            for (int h = 0; h < end; h++) {
                int v = queue[h];
                for (int p = g.offsets[v]; p < g.offsets[v+1]; p++) {
                    int u = g.targets[p];
                    if (component[u] < 0 && labels[u] == labels[v]) {
                        component[u] = component[v];
                        queue[end++] = u;
                    }
                }
            }
        }
        System.arraycopy(component,0,labels,0,g.n());
        return count;
    }

    // Fast local moving. Revisit affected neighbors outside the new community.
    private static void move(Level g, int[] label, double gamma, Random random) {
        int n = g.n(), free = 0;
        int[] count = new int[n], empty = new int[n], touched = new int[n];
        double[] totals = new double[n], links = new double[n];
        for (int v = 0; v < n; v++) {
            count[label[v]]++;
            totals[label[v]] += g.mass[v];
        }
        for (int c = 0; c < n; c++) if (count[c] == 0) empty[free++] = c;
        int[] queue = permutation(n,random);
        boolean[] active = new boolean[n];
        Arrays.fill(active,true);
        int head = 0, left = n;
        while (left > 0) {
            int v = queue[head];
            head = (head + 1) % n;
            left--;
            active[v] = false;
            int old = label[v];
            double mass = g.mass[v];
            totals[old] -= mass;
            if (--count[old] == 0) {
                totals[old] = 0;
                empty[free++] = old;
            }
            int size = 0;
            for (int p = g.offsets[v]; p < g.offsets[v+1]; p++) {
                int c = label[g.targets[p]];
                if (links[c] == 0) touched[size++] = c;
                links[c] += g.weights[p];
            }
            int choice = old;
            double best = links[old] - gamma * mass * totals[old];
            if (best < 0) {
                choice = empty[free-1];
                best = 0;
            }
            for (int p = 0; p < size; p++) {
                int c = touched[p];
                double gain = links[c] - gamma * mass * totals[c];
                if (gain > best + 8*Math.ulp(Math.max(best,links[c]))) {
                    choice = c;
                    best = gain;
                }
                links[c] = 0;
            }
            if (count[choice]++ == 0) free--;
            totals[choice] += mass;
            if (old == choice) continue;
            label[v] = choice;
            for (int p = g.offsets[v]; p < g.offsets[v+1]; p++) {
                int u = g.targets[p];
                if (!active[u] && label[u] != choice) {
                    queue[(head+left) % n] = u;
                    left++;
                    active[u] = true;
                }
            }
        }
    }

    // Each candidate is a singleton still in its parent. Both sides of a merge
    // must meet the resolution-dependent cut bound against the rest of that parent.
    private static int[] refine(Level g, int[] parent, double gamma, double beta, Random random) {
        int n = g.n();
        int[] label = sequence(n), touched = new int[n];
        boolean[] joined = new boolean[n];
        double[] mass = g.mass.clone(), total = new double[n], boundary = new double[n];
        double[] links = new double[n], score = new double[n];
        for (int v = 0; v < n; v++) {
            total[parent[v]] += mass[v];
            for (int p = g.offsets[v]; p < g.offsets[v+1]; p++)
                if (parent[g.targets[p]] == parent[v]) boundary[v] += g.weights[p];
        }
        for (int v : permutation(n,random)) {
            double whole = total[parent[v]];
            if (joined[v] || boundary[v] < gamma * mass[v] * (whole-mass[v])) continue;
            int size = 0;
            for (int p = g.offsets[v]; p < g.offsets[v+1]; p++) {
                int u = g.targets[p];
                if (parent[v] != parent[u]) continue;
                int c = label[u];
                if (links[c] == 0) touched[size++] = c;
                links[c] += g.weights[p];
            }
            double best = 0;
            for (int j = 0; j < size; j++) {
                int c = touched[j];
                score[j] = boundary[c] >= gamma * mass[c] * (whole-mass[c])
                        ? links[c] - gamma * mass[v] * mass[c] : -1;
                best = Math.max(best,score[j]);
            }
            // Sample exp(gain / beta), including the option of remaining a singleton.
            double stay = Math.exp(-best/beta), sum = stay;
            for (int j = 0; j < size; j++) {
                score[j] = score[j] < 0 ? 0 : Math.exp((score[j]-best)/beta);
                sum += score[j];
            }
            double draw = random.nextDouble() * sum;
            double cumulative = stay;
            for (int j = 0; j < size && draw >= cumulative; j++) {
                cumulative += score[j];
                if (draw < cumulative) {
                    int c = touched[j];
                    label[v] = c;
                    joined[v] = joined[c] = true;
                    mass[c] += mass[v];
                    boundary[c] += boundary[v] - 2*links[c];
                }
            }
            for (int j = 0; j < size; j++) links[touched[j]] = 0;
        }
        return label;
    }
}
