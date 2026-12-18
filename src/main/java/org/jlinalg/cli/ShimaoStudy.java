/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Human mitochondrial marker parsimony with post-fit checks of literal lineage labels. */
final class ShimaoStudy {
    private ShimaoStudy() {}

    private record Table(String[] fields, Map<String,String[]> rows) {}

    private static Table table(Path path, boolean markers) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String header = in.readLine();
            if (header == null || !header.startsWith("accession\t"))
                throw new IOException("Expected an accession header followed by tab-separated columns in " + path);
            String[] names = header.substring(10).split("\t", -1);
            if (names.length > (markers ? 16569 : 16))
                throw new IOException("Too many marker or label columns in " + path);
            Set<String> seen = new HashSet<>();
            for (String name : names) {
                if (!seen.add(name)) throw new IOException("Repeated column " + name);
                if (markers) {
                    if (!name.matches("[1-9][0-9]{0,4}") || Integer.parseInt(name) > 16569)
                        throw new IOException("Use distinct human mitochondrial coordinates 1..16569 without leading zeros");
                } else if (name.equals("accession") || !name.matches("[A-Za-z][A-Za-z0-9_.-]{0,63}"))
                    throw new IOException("Use distinct short label set names starting with a letter");
            }
            var rows = new TreeMap<String,String[]>();
            int number = 1;
            for (String s; (s = in.readLine()) != null;) {
                ++number;
                String[] f = s.split("\t", -1);
                if (f.length != names.length + 1 || !f[0].matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,95}"))
                    throw new IOException("Check accession and column count at line " + number + " of " + path);
                if (rows.put(f[0], Arrays.copyOfRange(f, 1, f.length)) != null)
                    throw new IOException("Duplicate accession " + f[0]);
                if (rows.size() > 256) throw new IOException("At most 256 accessions are supported");
                for (int j = 1; j < f.length; j++) {
                    String value = f[j];
                    if (value.equals(".")) continue;
                    if (markers) {
                        if (value.length() != 1 || value.charAt(0) < '0' || value.charAt(0) > '4')
                            throw new IOException("Use 0..4 or . for unknown at " + f[0] + " position " + names[j-1]);
                    } else if (value.isBlank() || !value.equals(value.strip()) || value.length() > 128
                            || value.indexOf('|') >= 0 || value.indexOf('\ufffd') >= 0
                            || value.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Invalid label at " + f[0] + ". Use . for missing and avoid |");
                }
            }
            return new Table(names, rows);
        }
    }

    private static String newick(int[][] graph, String[] ids, int v, int parent) {
        if (v < ids.length) return ids[v];
        List<String> subtrees = new ArrayList<>(3);
        for (int u : graph[v]) if (u != parent) subtrees.add(newick(graph, ids, u, v));
        Collections.sort(subtrees);
        return "(" + String.join(",", subtrees) + ")";
    }

    static Map<String,Long> analyze(Path calls, Path labels, String order, Path out, List<String> warnings)
            throws IOException {
        if (!Set.of("ascending","descending").contains(order))
            throw new IOException("Choose --order ascending or descending");
        Table input = table(calls, true), panels = table(labels, false);
        if (!input.rows.keySet().equals(panels.rows.keySet()))
            throw new IOException("Calls and labels require identical accession sets. Supply . for unavailable labels");
        String[] ids = input.rows.keySet().toArray(String[]::new);
        if (order.equals("descending")) Arrays.sort(ids, Comparator.reverseOrder());
        int n = ids.length, m = input.fields.length;
        if (n < 3) throw new IOException("Supply at least three distinct accessions");
        int[][] x = new int[n][m], frequency = new int[m][5];
        int[] called = new int[n], observed = new int[m], min = new int[m];
        boolean[] useful = new boolean[m];
        long missing = 0, informative = 0;
        for (int i = 0; i < n; i++) {
            String[] values = input.rows.get(ids[i]);
            for (int j = 0; j < m; j++) {
                if (values[j].equals(".")) { x[i][j] = -1; missing++; }
                else {
                    x[i][j] = values[j].charAt(0) - '0';
                    frequency[j][x[i][j]]++;
                    observed[j]++;
                    called[i]++;
                }
            }
            if (called[i] == 0) throw new IOException("No observed markers for " + ids[i]);
        }
        for (int j = 0; j < m; j++) {
            int distinct = 0, repeated = 0;
            for (int f : frequency[j]) {
                if (f > 0) distinct++;
                if (f > 1) repeated++;
            }
            min[j] = Math.max(0, distinct-1);
            useful[j] = repeated > 1;
            if (useful[j]) informative++;
        }
        Map<String,Long> totals = new TreeMap<>();
        totals.put("tips", (long)n);
        totals.put("positions", (long)m);
        totals.put("informative", informative);
        totals.put("missing", missing);
        if (informative == 0) return totals;
        var result = ShimaoParsimony.fit(x);
        int[][] graph = result.neighbors();
        if (Arrays.stream(result.steps()).sum() != result.score() || result.initialScore() < result.score())
            throw new IOException("Parsimony score consistency check failed");
        Files.writeString(out.resolve("tree.nwk"), newick(graph, ids, n, -1) + ";\n", StandardOpenOption.CREATE_NEW);
        long recurrent = 0;
        try (var sites = Files.newBufferedWriter(out.resolve("sites.tsv"), StandardOpenOption.CREATE_NEW)) {
            sites.write("position\tcalled\tinformative\tminimum\tsteps\textra\n");
            for (int j = 0; j < m; j++) {
                int excess = result.steps()[j] - min[j];
                if (excess < 0) throw new IOException("Site score lower than observed state bound");
                if (excess > 0) recurrent++;
                sites.write(input.fields[j]+"\t"+observed[j]+"\t"+useful[j]+"\t"+min[j]+"\t"+result.steps()[j]+"\t"+excess+"\n");
            }
        }
        totals.put("score", (long)result.score());
        totals.put("extra_step_sites", recurrent);
        totals.put("label_sets", (long)panels.fields.length);
        String method = result.exhaustive() ? "exhaustive" : "stepwise_nni";
        Files.writeString(out.resolve("search.tsv"),
                "tips\tmarkers\tinformative\tmissing\torder\tmethod\tinitial_score\taccepted_swaps\tscore\textra_step_sites\n"
                + n+"\t"+m+"\t"+informative+"\t"+missing+"\t"+order+"\t"+method+"\t"+result.initialScore()
                +"\t"+result.improvements()+"\t"+result.score()+"\t"+recurrent+"\n", StandardOpenOption.CREATE_NEW);
        checkLabels(panels, ids, called, graph, out, warnings);
        if (!result.exhaustive()) warnings.add("Local optimum only. Compare --order ascending and descending in separate directories.");
        if (missing > 0) warnings.add(missing+" unknown marker states incur no direct cost. Inspect sample coverage before interpreting splits.");
        warnings.add("P071 used mtPhyl 5.003. This independent parsimony tree can differ in topology and ties. It is unrooted and has no branch lengths. Extra steps do not identify a specific recurrent event.");
        warnings.add("Labels were withheld from tree fitting. Literal membership and masked-tip scores depend on this topology. Singleton labels and absent labels cannot be tested. Do not reassign a haplogroup from these checks alone.");
        return totals;
    }

    private static void checkLabels(Table panels, String[] ids, int[] called, int[][] graph, Path out,
                                    List<String> warnings) throws IOException {
        try (var tips = Files.newBufferedWriter(out.resolve("tips.tsv"), StandardOpenOption.CREATE_NEW);
             var groups = Files.newBufferedWriter(out.resolve("groups.tsv"), StandardOpenOption.CREATE_NEW);
             var summary = Files.newBufferedWriter(out.resolve("labels.tsv"), StandardOpenOption.CREATE_NEW)) {
            tips.write("set\taccession\tcalled\tlabel\tother_copies\toptimal\tpenalty\n");
            groups.write("set\tlabel\tsize\tchanges\tsplit_error\n");
            summary.write("set\tknown\tgroups\tchanges\ttestable\ttied\textra_step\n");
            for (int k = 0; k < panels.fields.length; k++) {
                String set = panels.fields[k];
                String[] labels = new String[ids.length];
                int known = 0, tested = 0, ties = 0, penalties = 0;
                for (int i = 0; i < ids.length; i++) {
                    String value = panels.rows.get(ids[i])[k];
                    if (!value.equals(".")) { labels[i] = value; known++; }
                }
                var review = ShimaoLabels.review(graph, labels);
                for (var tip : review.tips()) {
                    int i = tip.index();
                    if (tip.penalty() >= 0) {
                        tested++;
                        if (tip.optimal().size() > 1) ties++;
                        penalties += tip.penalty();
                    }
                    String best = tip.optimal().isEmpty() ? "." : String.join("|", tip.optimal());
                    tips.write(set+"\t"+ids[i]+"\t"+called[i]+"\t"+Objects.toString(labels[i],".")+"\t"
                            +tip.otherCopies()+"\t"+best+"\t"+(tip.penalty() < 0 ? "NA" : tip.penalty())+"\n");
                }
                for (var group : review.groups()) {
                    groups.write(set+"\t"+group.label()+"\t"+group.size()+"\t"+group.changes()+"\t"+group.splitError()+"\n");
                }
                if (tested == 0 || review.groups().size() < 2)
                    warnings.add("Insufficient repeated or contrasting labels in "+set+". Inspect labels.tsv.");
                summary.write(set+"\t"+known+"\t"+review.groups().size()+"\t"+review.changes()+"\t"
                        +tested+"\t"+ties+"\t"+penalties+"\n");
            }
        }
    }
}
