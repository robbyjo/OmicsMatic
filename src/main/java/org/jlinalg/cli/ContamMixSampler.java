/* SPDX-License-Identifier: GPL-3.0-or-later
 * Based on contamMix runChains.R and contam_gibbs.cpp, Copyright 2012, 2013 Philip Johnson. */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Beta;
import jdistlib.Gamma;
import jdistlib.rng.RandomEngine;
import org.jlinalg.mrpresso.MrPressoRandom;

final class ContamMixSampler {
    private ContamMixSampler() {}
    /** R set.seed, Mersenne-Twister and inversion normals for JDistlib's Rmath samplers. */
    private static final class RStream extends RandomEngine {
        private static final long serialVersionUID = 1L;
        private final transient MrPressoRandom rng;
        RStream(MrPressoRandom rng) { this.rng = rng; }
        @Override public double nextDouble() { return rng.uniform(); }
        @Override public double nextGaussian() { return rng.standardNormal(); }
        @Override public float nextFloat() { return (float)nextDouble(); }
        @Override public int nextInt() { return (int)(long)(nextDouble() * 0x1.0p32); }
        @Override public long nextLong() { return ((long)nextInt() << 32) | Integer.toUnsignedLong(nextInt()); }
        @Override public RandomEngine clone() { return new RStream(new MrPressoRandom(rng.state())); }
    }
    private record Data(List<double[]> likelihoods, int genomes, double error, long denominator, int better, int informative) {}
    private static Data load(Path mn, List<String> warnings) throws IOException {
        String footer = null;
        try (var in = FollowupSupport.textReader(mn)) {
            for (String line; (line = in.readLine()) != null; ) {
                if (line.isBlank()) continue;
                if (footer != null) throw new IOException("Unexpected data after M/N error footer");
                if (line.startsWith("#error:") && line.substring(7).matches("\\s.*")) footer = line.trim();
            }
        }
        if (footer == null) throw new IOException("Missing #error: footer. Regenerate the per-read M/N file");
        String[] fields = footer.split("\\s+");
        if (fields.length != 3) throw new IOException("Expected error and fixed-base denominator in M/N footer");
        double error = Double.parseDouble(fields[1]);
        long denominator = Long.parseLong(fields[2]);
        if (!Double.isFinite(error) || error < 0 || error > 0.15 || denominator < 0 || (denominator == 0 && error != 0))
            throw new IOException("Invalid error footer or estimated error exceeds 0.15. Check panel and read alignments");
        if (denominator == 0) warnings.add("The M/N file has no fixed bases for error calibration. The source uses 1e-6. Check fixed-site coverage.");
        if (error == 0) error = 1e-6;
        int genomes = 0, better = 0, informative = 0;
        var likelihoods = new ArrayList<double[]>();
        try (var in = FollowupSupport.textReader(mn)) {
            for (String line; (line = in.readLine()) != null; ) {
                if (line.isBlank()) continue;
                if (line.trim().equals(footer)) break;
                String[] row = line.trim().split("\\s+");
                int k = (row.length - 1) / 2;
                if (row.length % 2 != 1 || k < 2 || genomes > 0 && genomes != k)
                    throw new IOException("Inconsistent per-read match/mismatch pairs; supply two or more genomes");
                genomes = k;
                double[] probability = new double[k];
                int authenticMatches = Integer.parseInt(row[1]);
                boolean betterMatch = false, varies = false, positive = false;
                for (int j = 0; j < k; j++) {
                    int matches = Integer.parseInt(row[2*j + 1]);
                    int mismatches = Integer.parseInt(row[2*j + 2]);
                    if (matches < 0 || mismatches < 0) throw new IOException("Negative M/N count");
                    probability[j] = Math.pow(1 - error, matches) * Math.pow(error, mismatches);
                    betterMatch |= matches > authenticMatches;
                    varies |= probability[j] != probability[0];
                    positive |= probability[j] > 0;
                }
                if (!positive) throw new IOException("Every genomic likelihood underflowed for a read. Check read length, mismatches and the error estimate");
                if (betterMatch) better++;
                if (varies) informative++;
                likelihoods.add(probability);
            }
        }
        if (likelihoods.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No informative reads in M/N input. Check read filters and panel coverage");
        if (informative == 0) warnings.add("Every read has identical likelihood across genomes. The data cannot distinguish authentic and contaminating reads; report this result as uninformative.");
        return new Data(likelihoods, genomes, error, denominator, better, informative);
    }
    static void run(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Data data = load(ContamMixCli.input(o, "mn"), warnings);
        int iterations = FollowupSupport.integer(o, "iterations", 50000, 4, Integer.MAX_VALUE);
        int chains = FollowupSupport.integer(o, "chains", 3, 1, Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(o, "seed", 1, Integer.MIN_VALUE + 1, Integer.MAX_VALUE);
        double alpha = FollowupSupport.number(o, "alpha", 0.1);
        if (alpha <= 0) throw new IOException("Use a positive finite --alpha for a proper Dirichlet prior");
        boolean all = FollowupSupport.bool(o, "record-all", false);
        var rng = new RStream(new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION));
        if ((long)iterations * chains > Runtime.getRuntime().maxMemory() / 32)
            throw new IOException("Requested chain diagnostics exceed the Java heap. Increase -Xmx or reduce chains or iterations");
        var authentic = new double[chains][iterations];
        var likelihood = new double[chains][iterations];
        try (var out = Files.newBufferedWriter(dir.resolve("trace.tsv"))) {
            out.write("chain\titeration\tauthentic\tlog_likelihood");
            if (all) for (int j = 1; j < data.genomes; j++) out.write("\tcontaminant_" + j);
            out.write('\n');
            for (int c = 0; c < chains; c++) {
                final double[] prop = new double[data.genomes];
                final int[] counts = new int[data.genomes];
                dirichlet(prop, counts, 0, alpha, rng);
                for (int i = 0; i < iterations; i++) {
                    Arrays.fill(counts, 0);
                    double logLik = 0;
                    for (double[] read : data.likelihoods) {
                        double total = 0;
                        for (int j = 0; j < prop.length; j++) total += prop[j] * read[j];
                        if (!(total > 0)) throw new IOException("Mixture likelihood underflow. Inspect the reads and increase the prior concentration if appropriate");
                        logLik += Math.log(total);
                        double draw = rng.nextDouble() * total;
                        double cumulative = 0;
                        int selected = 0;
                        while (selected < prop.length) {
                            cumulative += prop[selected] * read[selected];
                            if (cumulative > draw) break;
                            selected++;
                        }
                        if (selected == prop.length) throw new IOException("Numerical failure allocating a read. Verify the per-read likelihoods");
                        counts[selected]++;
                    }
                    likelihood[c][i] = logLik;
                    authentic[c][i] = prop[0];
                    out.write((c + 1) + "\t" + (i + 1) + "\t" + prop[0] + "\t" + logLik);
                    if (all) for (int j = 1; j < prop.length; j++) out.write("\t" + prop[j]);
                    out.write('\n');
                    prop[0] = Beta.random(1.0 + counts[0], 1.0 + data.likelihoods.size() - counts[0], rng);
                    dirichlet(prop, counts, 1, alpha, rng);
                    for (int j = 1; j < prop.length; j++) prop[j] *= 1 - prop[0];
                }
            }
        }
        ContamMixSummary.write(dir, authentic, likelihood, data.error, warnings);
        manifest.put("genomes", data.genomes);
        manifest.put("reads", data.likelihoods.size());
        manifest.put("discriminating_reads", data.informative);
        manifest.put("reads_matching_another_genome_better", data.better);
        manifest.put("error_rate", data.error);
        manifest.put("fixed_bases", data.denominator);
        manifest.put("rng", "R Mersenne-Twister/Inversion, serial chains");
        manifest.put("seed", seed);
        manifest.put("alpha", alpha);
        manifest.put("iterations", iterations);
        manifest.put("chains", chains);
        manifest.put("record_all", all);
    }
    private static void dirichlet(double[] p, int[] counts, int start, double alpha, RStream rng) throws IOException {
        double sum = 0;
        for (int j = start; j < p.length; j++) {
            p[j] = Gamma.random(alpha + counts[j], 1.0, rng);
            sum += p[j];
        }
        if (!Double.isFinite(sum) || sum <= 0) throw new IOException("Degenerate Dirichlet draw. Check the prior concentration");
        for (int j = start; j < p.length; j++) p[j] /= sum;
    }
}
