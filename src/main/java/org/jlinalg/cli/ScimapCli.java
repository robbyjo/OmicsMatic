/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import org.apache.commons.math3.special.Erf;
import org.jlinalg.cli.SpatialProfiles.Cell;

/** Radius-based pairwise interaction analysis as in scimap 2.3.5. */
final class ScimapCli {
    private ScimapCli() {}

    private static final String HELP = """
            scimap interactions --cells CELLS.tsv [--radius 30] [--permutations 1000] [--seed 42] --out NEW
              TSV fields: image, cell, x, y, phenotype. Supply coordinates in micrometers.
              Each image is analyzed independently. The radius includes its boundary and excludes self.
              The permutation test shuffles the neighbor labels of directed cell pairs.
              SKIP3. Restore a missing input. FAIL2. Check coordinates, IDs, radius and available memory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("interactions")) throw new IllegalArgumentException("Choose interactions");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("cells","radius","permutations","seed","out"));
            return VariantScoreAnalysis.execute("scimap",args[0],opts,out,err,(dir,m,w) -> {
                double radius = number(opts.getOrDefault("radius","30"),"radius");
                if (radius <= 0) throw new IOException("Choose a positive radius in micrometers");
                int repeats = positive(opts.getOrDefault("permutations","1000"),"permutations");
                if (repeats < 2) throw new IOException("Use at least two permutations to estimate sample SD");
                long seed = Long.parseLong(opts.getOrDefault("seed","42"));
                Pin pin = input(opts,"cells");
                var data = new SpatialProfiles(pin);
                data.describe(m,pin);
                m.put("radius_um",radius);
                m.put("permutations",repeats);
                m.put("seed",seed);
                var rng = new Random(seed);
                long edges = 0, isolated = 0;
                try (var pairs = output(dir,"interactions.tsv","image","phenotype","neighbour_phenotype",
                            "observed","null_mean","null_sd","count","pvalue");
                     var counts = output(dir,"images.tsv","image","cells","isolated","directed_pairs")) {
                    for (var item : data.images.entrySet()) {
                        var stats = new Counts(item.getValue(),data.types,radius);
                        counts.printRecord(item.getKey(),item.getValue().size(),stats.isolated,stats.numEdges);
                        isolated += stats.isolated;
                        edges += stats.numEdges;
                        if (stats.numEdges > 0) stats.test(pairs,item.getKey(),repeats,rng);
                    }
                }
                if (edges == 0) throw new IOException("No neighbors in any image. Check coordinate units and radius");
                if (isolated > 0) w.add("Excluded " + isolated + " isolated cells from interaction tests. "
                        + "See images.tsv. Missing pairs are untested.");
                m.put("directed_pairs",edges);
                m.put("isolated",isolated);
                pin.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See scimap --help.");
            return 2;
        }
    }

    private static void checkWorkspace(long bytes) throws IOException {
        Runtime r = Runtime.getRuntime();
        if (bytes > (r.maxMemory()-r.totalMemory()+r.freeMemory())*.80)
            throw new IOException("Insufficient permutation workspace. Split by image or increase -Xmx");
    }

    private static final class Counts {
        private final int[] observed, margins;
        private final List<String> names;
        private final int n, numEdges;
        private int isolated;

        Counts(List<Cell> cells, List<String> labels, double radius) throws IOException {
            var index = new LinkedHashMap<Integer,Integer>();
            for (Cell c : cells) index.computeIfAbsent(c.type(),t -> index.size());
            names = index.keySet().stream().map(labels::get).toList();
            n = names.size();
            int length = Math.multiplyExact(n,n);
            checkWorkspace(48L*length);
            observed = new int[length];
            margins = new int[n];
            // Sweep on x, checking only active y coordinates inside the enclosing square.
            var sorted = cells.toArray(Cell[]::new);
            Arrays.sort(sorted,Comparator.comparingDouble(Cell::x));
            var active = new TreeMap<Double,Deque<Integer>>();
            int left = 0, total = 0;
            var connected = new boolean[sorted.length];
            for (int i=0; i<sorted.length; i++) {
                Cell c = sorted[i];
                while (left<i && c.x()-sorted[left].x() > radius) {
                    double y = sorted[left++].y();
                    var queue = active.get(y);
                    queue.removeFirst();
                    if (queue.isEmpty()) active.remove(y);
                }
                int a = index.get(c.type());
                double low = Math.nextDown(c.y()-radius), high = Math.nextUp(c.y()+radius);
                for (var candidates : active.subMap(low,true,high,true).values()) {
                    for (int j : candidates) {
                        Cell other = sorted[j];
                        if (Math.hypot(c.x()-other.x(), c.y()-other.y()) > radius) continue;
                        if (total > Integer.MAX_VALUE-10)
                            throw new IOException("Too many directed pairs. Check coordinate scale and radius");
                        int b = index.get(other.type());
                        observed[a*n+b]++;
                        observed[b*n+a]++;
                        margins[a]++;
                        margins[b]++;
                        connected[i] = connected[j] = true;
                        total += 2;
                    }
                }
                active.computeIfAbsent(c.y(),k -> new ArrayDeque<>()).addLast(i);
            }
            for (boolean found : connected) if (!found) isolated++;
            numEdges = total;
        }

        void test(VariantScoreAnalysis.TableWriter file, String image, int repeats, Random rng)
                throws IOException {
            // Each undirected contact contributes two directed records. Consequently the
            // receiver counts equal the sender margins. Shuffle receiver slots, not cells.
            int length = observed.length;
            checkWorkspace(32L*length + 4L*numEdges);
            int[] receiver = new int[numEdges], trial = new int[length];
            long[] sum = new long[length];
            double[] mean = new double[length], m2 = new double[length];
            for (int b=0; b<repeats; b++) {
                int pos = 0;
                for (int i=0; i<n; i++) {
                    Arrays.fill(receiver,pos,pos+margins[i],i);
                    pos += margins[i];
                }
                Arrays.fill(trial,0);
                for (int j=numEdges-1; j>0; j--) {
                    int other = rng.nextInt(j+1);
                    int tmp = receiver[j];
                    receiver[j] = receiver[other];
                    receiver[other] = tmp;
                }
                pos = 0;
                for (int i=0; i<n; i++)
                    for (int j=0; j<margins[i]; j++) trial[i*n+receiver[pos++]]++;
                for (int t=0; t<length; t++) {
                    sum[t] += trial[t];
                    double delta = trial[t]-mean[t];
                    mean[t] += delta/(b+1);
                    m2[t] += delta*(trial[t]-mean[t]);
                }
            }
            for (int i=0; i<n; i++) {
                if (margins[i] == 0) continue;
                int max = Arrays.stream(observed,i*n,(i+1)*n).max().orElseThrow();
                for (int j=0; j<n; j++) {
                    if (margins[j] == 0) continue;
                    int t = i*n+j;
                    double mu = (double)sum[t]/repeats;
                    double sd = Math.sqrt(m2[t]/(repeats-1));
                    double diff = observed[t]-mu;
                    double z = diff == 0 ? 0 : diff/sd;
                    double p = Erf.erfc(Math.abs(z)/Math.sqrt(2));
                    // scimap divides each row by one population and then by its own maximum.
                    double count = (diff < 0 ? -1.0 : 1.0)*observed[t]/max;
                    file.printRecord(image,names.get(i),names.get(j),observed[t],mu,sd,count,p);
                }
            }
        }
    }
}
