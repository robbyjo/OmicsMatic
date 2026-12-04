/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Read Vireo's final calls without reconstructing labels from rounded probabilities. */
final class VireoAssignments {
    private VireoAssignments() {}
    private static final String HEADER = "cell\tdonor_id\tprob_max\tprob_doublet\tn_vars\tbest_singlet\tbest_doublet\tdoublet_logLikRatio";

    record Counts(Map<String,Integer> byLabel, int cells, int singlets, int doublets, int unassigned) {}

    static List<String> samples(Path file, boolean vcf) throws IOException {
        try (var in = IbdSegments.reader(file)) {
            List<String> names = new ArrayList<>();
            if (vcf) {
                String line;
                do { line = in.readLine(); } while (line != null && line.startsWith("##"));
                if (line == null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                    throw new IOException("Missing VCF sample header in " + file);
                String[] fields=line.split("\t",-1);
                names.addAll(Arrays.asList(fields).subList(9,fields.length));
            } else {
                String line;
                while ((line = in.readLine()) != null) names.add(line);
            }
            if (names.isEmpty() || names.stream().anyMatch(n -> n.isBlank() || n.chars().anyMatch(Character::isWhitespace))
                    || new HashSet<>(names).size() != names.size())
                throw new IOException("Empty, duplicate or whitespace-containing identifiers in " + file);
            return names;
        }
    }

    static Counts extract(Path calls, Path singlets, List<String> expectedCells) throws IOException {
        Map<String,Integer> counts = new TreeMap<>();
        Set<String> seen = new HashSet<>();
        int selected = 0;
        try (var in = IbdSegments.reader(calls); var out = Files.newBufferedWriter(singlets)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Unrecognized Vireo donor_ids.tsv header");
            out.write("cell\tdonor_id\n");
            String line;
            while ((line = in.readLine()) != null) {
                String[] r = line.split("\t",-1);
                if (r.length != 8 || r[0].isBlank() || r[1].isBlank() || !seen.add(r[0]))
                    throw new IOException("Invalid or duplicate cell in donor_ids.tsv at row " + (seen.size()+1));
                if (expectedCells != null && (seen.size() > expectedCells.size() || !r[0].equals(expectedCells.get(seen.size()-1))))
                    throw new IOException("Output cell order or membership differs from input");
                probability(r[2]); probability(r[3]);
                if (Integer.parseInt(r[4]) < 0) throw new IOException("Negative covered variant count");
                counts.merge(r[1],1,Integer::sum);
                if (!r[1].equals("unassigned") && !r[1].equals("doublet")) {
                    if (!r[1].equals(r[5])) throw new IOException("Singlet label disagrees with best_singlet");
                    out.write(r[0]+"\t"+r[1]+"\n");
                    selected++;
                }
            }
        }
        if (seen.isEmpty() || expectedCells != null && seen.size()!=expectedCells.size())
            throw new IOException("Missing output cells in donor_ids.tsv");
        return new Counts(counts,seen.size(),selected,counts.getOrDefault("doublet",0),counts.getOrDefault("unassigned",0));
    }

    static double probability(String field) throws IOException {
        double p = Double.parseDouble(field);
        if (!Double.isFinite(p) || p<0 || p>1) throw new IOException("Invalid posterior probability: "+field);
        return p;
    }

    static List<String> probabilities(Path file, List<String> cells) throws IOException {
        try (var in = IbdSegments.reader(file)) {
            String line = in.readLine();
            if (line == null) throw new IOException("Missing posterior header in "+file);
            String[] header = line.split("\t",-1);
            List<String> names = Arrays.asList(header).subList(1,header.length);
            if (!header[0].equals("cell") || names.isEmpty() || names.contains("") || new HashSet<>(names).size()!=names.size())
                throw new IOException("Invalid posterior header in "+file);
            for (String cell : cells) {
                line = in.readLine();
                if (line == null) throw new IOException("Missing posterior for "+cell);
                String[] row = line.split("\t",-1);
                if (row.length!=header.length || !row[0].equals(cell)) throw new IOException("Posterior columns or cells differ in "+file);
                for (int i=1; i<row.length; i++) probability(row[i]);
            }
            if (in.readLine()!=null) throw new IOException("Unexpected extra posterior rows in "+file);
            return names;
        }
    }
}
