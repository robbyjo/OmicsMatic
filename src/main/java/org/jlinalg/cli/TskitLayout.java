/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/** Sample sets and ordered contrasts shared by every window of a tree-sequence analysis. */
record TskitLayout(List<String> names, int[][] groups, List<Contrast> contrasts) {
    record Contrast(int a, int b, int c, int d) {
        String statistic() { return d < 0 ? "f3" : "f4"; }
    }

    static TskitLayout read(Path groupFile, Path contrastFile, int[] samples) throws IOException {
        var byName = new LinkedHashMap<String, LinkedHashSet<Integer>>();
        try (var reader = FollowupSupport.textReader(groupFile)) {
            if (!"population\tnode".equals(reader.readLine())) throw new IOException("Expected population and node TSV columns");
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || fields[0].isBlank()) throw new IOException("Expected a named population and a sample node ID");
                int node = Integer.parseInt(fields[1]);
                if (Arrays.binarySearch(samples, node) < 0) throw new IOException("Node " + node + " is not a sample in this tree sequence");
                if (!byName.computeIfAbsent(fields[0], k -> new LinkedHashSet<>()).add(node))
                    throw new IOException("Repeated node " + node + " in population " + fields[0]);
            }
        }
        if (byName.isEmpty()) throw new IOException("No populations in the group file");
        List<String> names = List.copyOf(byName.keySet());
        int[][] groups = byName.values().stream().map(ids -> ids.stream().mapToInt(Integer::intValue).toArray()).toArray(int[][]::new);
        return new TskitLayout(names, groups, contrastFile == null ? permutations(names.size()) : selected(contrastFile, names));
    }

    private static List<Contrast> selected(Path file, List<String> names) throws IOException {
        var index = new LinkedHashMap<String,Integer>();
        for (int i=0; i<names.size(); i++) index.put(names.get(i), i);
        var result = new ArrayList<Contrast>();
        var seen = new HashSet<Contrast>();
        try (var reader = FollowupSupport.textReader(file)) {
            if (!"statistic\tgroup_a\tgroup_b\tgroup_c\tgroup_d".equals(reader.readLine()))
                throw new IOException("Expected statistic, group_a, group_b, group_c and group_d TSV columns");
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] row = line.split("\t",-1);
                if (row.length != 5 || !(row[0].equals("f3") || row[0].equals("f4")))
                    throw new IOException("Each contrast needs f3 or f4 and four tab-separated group fields");
                boolean three = row[0].equals("f3");
                if (three && !row[4].isEmpty()) throw new IOException("Leave group_d empty for f3");
                int a = group(index,row[1]), b = group(index,row[2]), c = group(index,row[3]);
                int d = three ? -1 : group(index,row[4]);
                if (a==b || a==c || b==c || d==a || d==b || d==c) throw new IOException("Use distinct population names within each contrast");
                var contrast = new Contrast(a,b,c,d);
                if (!seen.add(contrast)) throw new IOException("Duplicate contrast in " + file);
                result.add(contrast);
            }
        }
        return result;
    }

    private static int group(Map<String,Integer> index, String name) throws IOException {
        Integer value = index.get(name);
        if (value == null) throw new IOException("Unknown contrast population: " + name);
        return value;
    }

    private static List<Contrast> permutations(int n) throws IOException {
        double triples = (double)n * (n-1) * Math.max(0,n-2);
        if (triples * (1 + Math.max(0,n-3)) > Integer.MAX_VALUE - 8)
            throw new IOException("Too many ordered contrasts to index. Select the required rows with --contrasts");
        var result = new ArrayList<Contrast>();
        appendPermutations(n,3,0,new int[4],new boolean[n],result);
        appendPermutations(n,4,0,new int[4],new boolean[n],result);
        return result;
    }

    private static void appendPermutations(int n, int width, int depth, int[] choice, boolean[] used, List<Contrast> result) {
        if (depth == width) {
            result.add(new Contrast(choice[0],choice[1],choice[2],width==3 ? -1 : choice[3]));
            return;
        }
        for (int i=0; i<n; i++) {
            if (used[i]) continue;
            choice[depth]=i;
            used[i]=true;
            appendPermutations(n,width,depth+1,choice,used,result);
            used[i]=false;
        }
    }
}
