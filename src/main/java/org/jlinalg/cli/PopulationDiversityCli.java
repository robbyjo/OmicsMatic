/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Pairwise population distances on supplied numeric categories or complete count tables. */
final class PopulationDiversityCli {
    private PopulationDiversityCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                population-diversity windows|counts --input table.tsv --out NEW [--min-sites 1] [--min-data 0.01]
                Tab-separated window and site columns first, one row per supplied site.
                windows: remaining headers population:copy, values 0,1,2,3 or . (missing).
                counts: remaining headers population, values n0,n1,n2,n3. Complete fixed membership only.
                Writes pi, dxy and distance-based Fst. Supply invariant sites for per-site estimates.
                SKIP3 restore missing input. FAIL2 check the header, data and options.
                See docs/literature/population-diversity.md.""");
            return 0;
        }
        try {
            boolean counts = args[0].equals("counts");
            if (!counts && !args[0].equals("windows")) throw new IOException("Choose windows or counts");
            var opts = options(Arrays.copyOfRange(args, 1, args.length), Set.of("input","out","min-sites","min-data"));
            return execute("population-diversity",args[0],opts,out,err,(dir,m,w) -> {
                var input = AnalysisFileSupport.input(opts,"input");
                int min = integer(opts,"min-sites",1,1,Integer.MAX_VALUE);
                double fraction = number(opts,"min-data",0.01);
                if (!(fraction >= 0 && fraction <= 1)) throw new IOException("Use --min-data between 0 and 1");
                try (var in = textReader(input.path());
                     var groups = output(dir,"populations.tsv","window","population","sites","copies","pairs","coverage","pi");
                     var pairs = output(dir,"pairs.tsv","window","population1","population2","sites","pairs","coverage",
                             "dxy","pooled_pairs","pooled_coverage","pi_total","pi_within","fst")) {
                    var analysis = new Analysis(in.readLine(),counts,min,fraction);
                    Set<String> closed = new HashSet<>();
                    String line;
                    long lineNumber = 1;
                    while ((line = in.readLine()) != null) {
                        lineNumber++;
                        String[] fields = line.split("\t",-1);
                        if (fields.length != analysis.index.length + 2 || !valid(fields[0]) || !valid(fields[1]))
                            throw new IOException("Check columns and identifiers on row " + lineNumber);
                        if (!fields[0].equals(analysis.window)) {
                            if (!closed.add(fields[0])) throw new IOException("Group all rows of window " + fields[0]);
                            if (analysis.window != null) analysis.finish(groups,pairs);
                            analysis.window = fields[0];
                        }
                        if (!analysis.sites.add(fields[1])) throw new IOException("Repeated site on row " + lineNumber);
                        if (counts) analysis.tally(fields,lineNumber);
                        else analysis.observe(fields,lineNumber);
                    }
                    if (closed.isEmpty()) throw new IOException("Supply at least one site");
                    analysis.finish(groups,pairs);
                    m.put("windows",closed.size());
                    m.put("populations",analysis.names.size());
                    m.put("min_sites",min);
                    m.put("min_data",fraction);
                    m.put("input_sha256",input.sha256());
                    if (analysis.missing > 0) w.add(analysis.missing + " missing copy calls. Distances use only sites observed for each pair.");
                    if (analysis.undefined > 0) w.add(analysis.undefined + " rows contain NA. Check shared sites, pair coverage, population sizes and zero pooled diversity.");
                }
                input.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See population-diversity --help.");
            return 2;
        }
    }

    private static boolean valid(String s) {
        return !s.isBlank() && s.equals(s.strip()) && s.chars().noneMatch(Character::isISOControl);
    }

    private static String show(double value) {
        return Double.isFinite(value) ? Double.toString(value) : "NA";
    }

    // Sum over unordered pairs. The source's coverage denominator includes missing self-comparisons.
    private record Distances(long pairs, double sum) {
        double coverage(long cells, int multiplicity) { return 1 - (double)(cells - multiplicity * pairs) / cells; }
        double mean(double coverage, double min) { return pairs > 0 && coverage >= min ? sum / pairs : Double.NaN; }
        Distances add(Distances d) { return new Distances(pairs + d.pairs, sum + d.sum); }
    }

    private static final class Analysis {
        final int min;
        final double fraction;
        final boolean counts;
        final List<String> names;
        final int[] index, sizes, shared, unequal;
        final long[][] differences;
        final Set<String> sites = new HashSet<>();
        String window;
        long missing, undefined;

        Analysis(String header, boolean counts, int min, double fraction) throws IOException {
            this.min = min;
            this.fraction = fraction;
            this.counts = counts;
            String[] h = header == null ? new String[0] : header.split("\t",-1);
            if (h.length < 3 || !h[0].equals("window") || !h[1].equals("site"))
                throw new IOException("Start the header with window, site and at least one population column");
            int n = h.length - 2;
            if (n > 4096) throw new IOException("Use up to 4096 copies or supply complete counts");
            index = new int[n];
            var labels = new LinkedHashMap<String,Integer>();
            var keys = new HashSet<String>();
            for (int i=0; i<n; i++) {
                String[] parts = h[i+2].split(":",-1);
                if (parts.length != (counts ? 1 : 2) || !valid(parts[0]) || (!counts && !valid(parts[1]))
                        || !keys.add(h[i+2]))
                    throw new IOException(counts ? "Use unique population headers" : "Use unique population:copy headers");
                index[i] = labels.computeIfAbsent(parts[0], k -> labels.size());
            }
            names = List.copyOf(labels.keySet());
            if (names.size() > 256) throw new IOException("Use at most 256 populations per run");
            sizes = new int[names.size()];
            if (!counts) for (int i : index) sizes[i]++;
            shared = new int[counts ? 0 : n*(n-1)/2];
            unequal = new int[shared.length];
            differences = new long[names.size()][names.size()];
        }

        void observe(String[] row, long number) throws IOException {
            int p = 0;
            int[] calls = new int[index.length];
            for (int i=0; i<index.length; i++) {
                String s = row[i+2];
                if (s.equals(".")) {
                    missing++;
                    calls[i] = -1;
                    p += i;
                    continue;
                }
                if (s.length() != 1 || s.charAt(0) < '0' || s.charAt(0) > '3')
                    throw new IOException("Use a single category 0 to 3 or . on row " + number);
                calls[i] = s.charAt(0) - '0';
                for (int j=0; j<i; j++,p++) {
                    if (calls[j] < 0) continue;
                    shared[p]++;
                    if (calls[j] != calls[i]) unequal[p]++;
                }
            }
        }

        // With complete observations all pair denominators equal the number of sites.
        void tally(String[] row, long number) throws IOException {
            int[][] categories = new int[index.length][4];
            for (int i=0; i<index.length; i++) {
                String[] fields = row[i+2].split(",",-1);
                if (fields.length != 4) throw new IOException("Supply four counts per population on row " + number);
                int total = 0;
                for (int k=0; k<4; k++) {
                    int x;
                    try { x = Integer.parseInt(fields[k]); }
                    catch (NumberFormatException ex) { throw new IOException("Invalid count on row " + number); }
                    if (x < 0 || x > 1_000_000 - total) throw new IOException("Use 1 to 1000000 total copies on row " + number);
                    total += x;
                    categories[i][k] = x;
                }
                if (total == 0 || (sites.size() > 1 && sizes[i] != total))
                    throw new IOException("Supply complete fixed membership within each window or use windows mode. Check row " + number);
                sizes[i] = total;
                for (int j=0; j<=i; j++) {
                    long diff = (long)total * sizes[j];
                    for (int k=0; k<4; k++) diff -= (long)categories[i][k] * categories[j][k];
                    differences[j][i] = Math.addExact(differences[j][i], i == j ? diff / 2 : diff);
                }
            }
        }

        void finish(TableWriter groups, TableWriter pairs) throws IOException {
            int g = names.size(), p = 0;
            var sums = new double[g][g];
            var n = new long[g][g];
            if (counts) {
                for (int i=0; i<g; i++) for (int j=i; j<g; j++) {
                    if (sites.size() >= min) {
                        sums[i][j] = (double)differences[i][j] / sites.size();
                        n[i][j] = (long)sizes[i] * (i == j ? sizes[i]-1 : sizes[j]) / (i == j ? 2 : 1);
                    }
                    differences[i][j] = 0;
                }
            } else {
                for (int i=0; i<index.length; i++) for (int j=0; j<i; j++,p++) {
                    if (shared[p] >= min) {
                        int a = Math.min(index[i],index[j]), b = Math.max(index[i],index[j]);
                        sums[a][b] += (double)unequal[p] / shared[p];
                        n[a][b]++;
                    }
                }
                Arrays.fill(shared,0);
                Arrays.fill(unequal,0);
            }
            var within = new Distances[g];
            var pi = new double[g];
            for (int i=0; i<g; i++) {
                within[i] = new Distances(n[i][i],sums[i][i]);
                double cov = within[i].coverage((long)sizes[i]*sizes[i],2);
                pi[i] = within[i].mean(cov,fraction);
                if (!Double.isFinite(pi[i])) undefined++;
                groups.printRecord(window,names.get(i),sites.size(),sizes[i],n[i][i],cov,show(pi[i]));
            }
            for (int i=0; i<g; i++) for (int j=i+1; j<g; j++) {
                var between = new Distances(n[i][j],sums[i][j]);
                double cov = between.coverage((long)sizes[i]*sizes[j],1);
                double dxy = between.mean(cov,fraction);
                var pool = within[i].add(within[j]).add(between);
                long total = sizes[i] + sizes[j];
                double coverage = pool.coverage(total*total,2);
                double pooled = pool.mean(coverage,fraction);
                double weight = (double)sizes[i] / total;
                double mean = weight*pi[i] + (1-weight)*pi[j];
                double fst = pooled > 0 ? 1 - mean/pooled : Double.NaN;
                if (!Double.isFinite(dxy) || !Double.isFinite(fst)) undefined++;
                pairs.printRecord(window,names.get(i),names.get(j),sites.size(),n[i][j],cov,show(dxy),
                        pool.pairs,coverage,show(pooled),show(mean),show(fst));
            }
            sites.clear();
        }
    }
}
