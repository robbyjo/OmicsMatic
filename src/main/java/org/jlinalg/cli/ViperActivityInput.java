/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class ViperActivityInput {
    record Expression(List<String> genes, List<String> samples, double[][] values) {}
    record Edge(String target, double mode, double weight) {}
    record Network(String name, Map<String,List<Edge>> regulons) {}
    private ViperActivityInput() {}

    static Expression expression(Path input) throws IOException {
        try (var in = FollowupSupport.textReader(input)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Expression matrix is empty.");
            String[] f = header.split("\t", -1);
            if (f.length < 2 || !f[0].equals("gene")) throw new IOException("Expression header must start with gene followed by sample IDs.");
            List<String> samples = List.copyOf(Arrays.asList(f).subList(1, f.length));
            if (samples.stream().anyMatch(String::isBlank) || new HashSet<>(samples).size() != samples.size())
                throw new IOException("Supply unique nonempty sample IDs.");
            Set<String> seen = new HashSet<>();
            List<String> genes = new ArrayList<>();
            List<double[]> values = new ArrayList<>();
            String line;
            while ((line = in.readLine()) != null) {
                f = line.split("\t", -1);
                if (f.length != samples.size()+1 || f[0].isBlank() || !seen.add(f[0]))
                    throw new IOException("Check expression row width and unique gene ID on row " + (genes.size()+2));
                double[] row = new double[samples.size()];
                for (int j=0; j<row.length; j++) {
                    String token = f[j+1];
                    row[j] = token.equals("NA") || token.equals("NaN") ? Double.NaN : finite(token, "expression");
                }
                genes.add(f[0]);
                values.add(row);
            }
            if (genes.isEmpty()) throw new IOException("Provide at least one expression gene.");
            return new Expression(genes, samples, values.toArray(double[][]::new));
        }
    }

    static List<Network> networks(Path path) throws IOException {
        var all = new LinkedHashMap<String,Network>();
        var seen = new HashSet<List<String>>();
        try (var in = FollowupSupport.textReader(path)) {
            if (!"network\tregulator\ttarget\ttfmode\tlikelihood".equals(in.readLine()))
                throw new IOException("Regulon header must be network, regulator, target, tfmode, likelihood (tab-separated).");
            String line;
            while ((line = in.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length != 5 || f[0].isBlank() || f[1].isBlank() || f[2].isBlank())
                    throw new IOException("Each edge requires three nonempty IDs, tfmode and likelihood.");
                if (!seen.add(List.of(f[0], f[1], f[2]))) throw new IOException("Duplicate regulon edge: " + line);
                double mode = finite(f[3], "tfmode"), weight = finite(f[4], "likelihood");
                if (Math.abs(mode) > 1 || weight < 0) throw new IOException("Supply tfmode in [-1,1] and nonnegative likelihood.");
                var network = all.computeIfAbsent(f[0], id -> new Network(id, new LinkedHashMap<>()));
                network.regulons().computeIfAbsent(f[1], id -> new ArrayList<>()).add(new Edge(f[2], mode, weight));
            }
        }
        if (all.isEmpty()) throw new IOException("No regulon edges supplied.");
        return List.copyOf(all.values());
    }

    static int[] groups(Path path, List<String> samples, String first, String second) throws IOException {
        if (first.isBlank() || second.isBlank() || first.equals(second)) throw new IOException("Choose two different nonempty group labels.");
        var group = new HashMap<String,String>();
        try (var in = FollowupSupport.textReader(path)) {
            if (!"sample\tgroup".equals(in.readLine())) throw new IOException("Expected group header sample and group (tab-separated).");
            String line;
            while ((line = in.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length != 2 || f[0].isBlank() || f[1].isBlank() || group.putIfAbsent(f[0], f[1]) != null)
                    throw new IOException("Expected one row per sample with a nonempty group.");
            }
        }
        if (!group.keySet().equals(new HashSet<>(samples))) throw new IOException("Group-file sample IDs must exactly match expression columns.");
        int[] codes = new int[samples.size()];
        for (int j=0; j<codes.length; j++) {
            String label = group.get(samples.get(j));
            codes[j] = label.equals(first) ? 1 : label.equals(second) ? 2 : 0;
        }
        if (Arrays.stream(codes).filter(k -> k==1).count()<2 || Arrays.stream(codes).filter(k -> k==2).count()<2)
            throw new IOException("Both selected groups need at least two samples.");
        return codes;
    }

    static double finite(String token, String name) throws IOException {
        try {
            double v = Double.parseDouble(token);
            if (Double.isFinite(v)) return v;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite " + name + " value, received " + token);
    }
}
