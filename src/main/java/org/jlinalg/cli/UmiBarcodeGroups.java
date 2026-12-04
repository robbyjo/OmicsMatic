/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Connected-component UMI grouping by Hamming distance on a single pooled barcode-count table. */
final class UmiBarcodeGroups {
    private UmiBarcodeGroups() { }
    private record Barcode(String sequence, long count) { }

    static void run(Path input, Path output, int distance) throws IOException {
        List<Barcode> barcodes = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        int length = 0;
        try (var reader = Files.newBufferedReader(input)) {
            if (!"barcode\tcount".equals(reader.readLine())) throw new IOException("Require TSV header barcode and count");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] pair = line.split("\t", -1);
                if (pair.length != 2 || !pair[0].matches("[ACGTN]+") || !seen.add(pair[0]))
                    throw new IOException("Each barcode must be a distinct uppercase A/C/G/T/N sequence");
                long count = Long.parseLong(pair[1]);
                if (count <= 0) throw new IOException("Barcode counts must be positive");
                if (length == 0) length = pair[0].length();
                if (length != pair[0].length()) throw new IOException("Hamming grouping requires barcodes of equal length");
                barcodes.add(new Barcode(pair[0], count));
            }
        }
        if (barcodes.isEmpty()) throw new IOException("The barcode table is empty");
        int[] parent = new int[barcodes.size()];
        int[] sizes = new int[parent.length];
        for (int i = 0; i < parent.length; i++) { parent[i] = i; sizes[i] = 1; }
        if (distance >= length) {
            Arrays.fill(parent, 0);
        } else if (distance > 0) {
            // Within d mismatches, at least one of d+1 disjoint sequence blocks must match exactly.
            int blocks = distance + 1;
            List<Map<String,List<Integer>>> index = new ArrayList<>();
            for (int b = 0; b < blocks; b++) index.add(new HashMap<>());
            int[] visited = new int[parent.length];
            for (int i = 0; i < parent.length; i++) {
                NativeToolSupport.check();
                String seq = barcodes.get(i).sequence();
                for (int b = 0; b < blocks; b++) {
                    String part = seq.substring((int)((long)b*length/blocks), (int)((long)(b+1)*length/blocks));
                    List<Integer> candidates = index.get(b).computeIfAbsent(part, k -> new ArrayList<>());
                    for (int j : candidates) {
                        if (visited[j] == i+1) continue;
                        visited[j] = i+1;
                        int a = root(parent,i), other = root(parent,j);
                        if (a == other || !within(seq,barcodes.get(j).sequence(),distance)) continue;
                        if (sizes[a] < sizes[other]) { int tmp = a; a = other; other = tmp; }
                        parent[other] = a;
                        sizes[a] += sizes[other];
                    }
                    candidates.add(i);
                }
            }
        }
        Map<Integer,List<Barcode>> groups = new LinkedHashMap<>();
        for (int i = 0; i < parent.length; i++) groups.computeIfAbsent(root(parent,i), k -> new ArrayList<>()).add(barcodes.get(i));
        try (BufferedWriter writer = Files.newBufferedWriter(output)) {
            writer.write("barcode\tcount\trepresentative\tgroup_count\ttied_maxima\n");
            for (var group : groups.values()) {
                NativeToolSupport.check();
                group.sort(Comparator.comparingLong(Barcode::count).reversed().thenComparing(Barcode::sequence));
                Barcode top = group.get(0);
                long sum = 0;
                int ties = 0;
                for (Barcode u : group) { sum = Math.addExact(sum,u.count()); if (u.count() == top.count()) ties++; }
                for (Barcode u : group) writer.write(u.sequence()+"\t"+u.count()+"\t"+top.sequence()+"\t"+sum+"\t"+ties+"\n");
            }
        }
    }

    private static int root(int[] parent, int index) {
        while (index != parent[index]) { parent[index] = parent[parent[index]]; index = parent[index]; }
        return index;
    }

    private static boolean within(String a, String b, int limit) {
        int mismatch = 0;
        for (int i = 0; i < a.length(); i++) if (a.charAt(i) != b.charAt(i) && ++mismatch > limit) return false;
        return true;
    }
}
