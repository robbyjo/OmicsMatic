/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/** Query annotation and display-table selection from oncoEnrichR 1.4.2 R/tf_targets.R. */
final class OmniPathTfTargets {
    private OmniPathTfTargets() { }

    private static final String NA = "NA";
    private static final String[] REPORT = {"regulator","regulator_name","target","target_name","confidence_level",
        "mode_of_regulation","literature_support","interaction_sources","queryset_overlap","regulator_cancer_max_rank",
        "target_cancer_max_rank"};
    private static final String[] EDGES = {"from","to","confidence_level","mode_of_regulation","title","arrows",
        "length","dashes","color"};
    private static final String[] NODES = {"id","shadow","size","label","title","group"};

    private record Edge(String regulator, String target, String mode, String sources, String confidence, String support) { }
    private record Gene(String name, String rawRank, Double rank) { }
    private record Hit(Edge edge, Gene regulator, Gene target, int role, String overlap, boolean oneEndpoint) {
        String[] fields() {
            return new String[]{edge.regulator,regulator.name,edge.target,target.name,edge.confidence,edge.mode,
                edge.support,edge.sources,overlap,regulator.rawRank,target.rawRank};
        }
    }
    private record Node(String symbol, String title) { }

    private static final List<Gene> NO_GENE = List.of(new Gene(NA,NA,null));
    private static final Comparator<String> GROUP_TEXT = (a,b) -> {
        // Dplyr uses ascending C-locale order with missing character values last.
        if (NA.equals(a)) return NA.equals(b) ? 0 : 1;
        if (NA.equals(b)) return -1;
        return Arrays.compareUnsigned(a.getBytes(java.nio.charset.StandardCharsets.UTF_8),
                                     b.getBytes(java.nio.charset.StandardCharsets.UTF_8));
    };
    private static final Comparator<Edge> GROUP_ORDER = Comparator.comparing(Edge::regulator,GROUP_TEXT)
        .thenComparing(Edge::target,GROUP_TEXT).thenComparing(Edge::mode,GROUP_TEXT)
        .thenComparing(Edge::sources,GROUP_TEXT).thenComparing(Edge::confidence,GROUP_TEXT)
        .thenComparing(Edge::support,GROUP_TEXT);
    private static final Comparator<Double> DESC_RANK = Comparator.nullsLast(Comparator.reverseOrder());
    private static final Comparator<Hit> REPORT_ORDER = Comparator.comparingInt(Hit::role)
        .thenComparing(h -> h.edge.confidence)
        .thenComparing(h -> h.regulator.rank,DESC_RANK).thenComparing(h -> h.target.rank,DESC_RANK)
        .thenComparing(Hit::edge,GROUP_ORDER);

    static void run(Map<String,String> options, Path stage, Map<String,Object> manifest) throws Exception {
        String collection = FollowupSupport.required(options,"collection");
        if (!Set.of("global","pancancer").contains(collection))
            throw new IllegalArgumentException("--collection must be global or pancancer");
        String cutoff = options.getOrDefault("min-confidence","D");
        if (!Set.of("A","B","C","D").contains(cutoff))
            throw new IllegalArgumentException("--min-confidence must be A, B, C or D");
        Set<String> query = readQuery(Path.of(FollowupSupport.required(options,"genes")));
        Map<String,List<Gene>> genes = readGeneNames(Path.of(FollowupSupport.required(options,"genedb")));
        Map<Edge,Integer> groups = readInteractions(Path.of(FollowupSupport.required(options,"interactions")),
            query,collection,cutoff);
        List<Hit> hits = new ArrayList<>();
        for (var group : groups.entrySet()) {
            Edge edge = group.getKey();
            boolean left = query.contains(edge.regulator);
            boolean right = query.contains(edge.target);
            int role = left && right ? 0 : left ? 1 : 2;
            String label = (left && right ? "TF_TARGET_" : left ? "TF_" : "TARGET_") + edge.confidence;
            // The source groups on six fields after distinct() on the complete input record.
            // Multiple different supporting records in the same group yield an unrecognised factor level.
            if (group.getValue() > 1) { role = 3; label = NA; }
            for (Gene regulator : genes.getOrDefault(edge.regulator,NO_GENE))
                for (Gene target : genes.getOrDefault(edge.target,NO_GENE))
                    hits.add(new Hit(edge,regulator,target,role,label,left != right));
        }
        hits.sort(REPORT_ORDER);
        int oneEndpoint = 0;
        var both = new ArrayList<Hit>();
        try (var report = Files.newBufferedWriter(stage.resolve("tf-targets.tsv"));
             var single = Files.newBufferedWriter(stage.resolve("one-endpoint.tsv"))) {
            FollowupSupport.row(report,REPORT);
            FollowupSupport.row(single,REPORT);
            for (Hit hit : hits) {
                String[] fields = hit.fields();
                FollowupSupport.row(report,fields);
                if (hit.oneEndpoint) { FollowupSupport.row(single,fields); oneEndpoint++; }
                if (hit.role == 0 && both.size() < 200) both.add(hit);
            }
        }
        writeNetwork(both,stage,manifest);
        manifest.put("collection",collection);
        manifest.put("minimum_confidence",cutoff);
        manifest.put("query_genes",query.size());
        manifest.put("tf_target_rows",hits.size());
        manifest.put("one_endpoint_rows",oneEndpoint);
    }

    private static Set<String> readQuery(Path path) throws IOException {
        Set<String> genes = new HashSet<>();
        try (var table = new OmniPathTable(path)) {
            int symbol = table.column("gene");
            for (String[] row; (row = table.next()) != null;) {
                if (row[symbol].isBlank() || row[symbol].equals(NA)) throw new IOException("Missing query gene in " + path);
                genes.add(row[symbol]);
            }
        }
        return genes;
    }

    private static String present(String value) { return value.isEmpty() ? NA : value; }

    private static Map<String,List<Gene>> readGeneNames(Path path) throws IOException {
        var genes = new HashMap<String,List<Gene>>();
        try (var table = new OmniPathTable(path)) {
            int symbol=table.column("symbol"), name=table.column("genename"), rank=table.column("cancer_max_rank");
            for (String[] row; (row=table.next()) != null;) {
                String raw = present(row[rank]);
                Double value = raw.equals(NA) ? null : FollowupSupport.finite(raw,"cancer_max_rank");
                genes.computeIfAbsent(row[symbol],unused -> new ArrayList<>()).add(new Gene(present(row[name]),raw,value));
            }
        }
        return genes;
    }

    private static Map<Edge,Integer> readInteractions(Path path, Set<String> query, String collection,
                                                      String cutoff) throws IOException {
        var seen = new HashSet<List<String>>();
        var groups = new HashMap<Edge,Integer>();
        try (var table = new OmniPathTable(path)) {
            int regulator=table.column("regulator"), target=table.column("target");
            int mode=table.column("mode_of_regulation"), sources=table.column("interaction_sources");
            int confidence=table.column("confidence_level"), literature=table.column("tf_target_literature_support");
            int which=table.header().indexOf("collection");
            for (String[] row; (row=table.next()) != null;) {
                if (which >= 0 && !row[which].equals(collection)) continue;
                if (!query.contains(row[regulator]) && !query.contains(row[target])) continue;
                String level = row[confidence];
                if (level.isEmpty() || level.equals(NA)) continue;
                if (level.length()!=1 || "ABCDE".indexOf(level.charAt(0))<0)
                    throw new IOException("Unknown confidence_level '" + level + "' in " + path);
                if (level.compareTo(cutoff)>0 || !seen.add(Arrays.asList(row))) continue;
                Edge edge = new Edge(present(row[regulator]),present(row[target]),present(row[mode]),present(row[sources]),
                    level,present(row[literature]));
                groups.merge(edge,1,Integer::sum);
            }
        }
        return groups;
    }

    private static void writeNetwork(List<Hit> firstTwoHundred, Path stage, Map<String,Object> manifest)
            throws IOException {
        // The annotation is already sorted by confidence within both-endpoint rows.
        List<Hit> displayed = firstTwoHundred.subList(0,Math.min(150,firstTwoHundred.size()));
        Set<String> regulators = new HashSet<>(), targets = new HashSet<>();
        try (var out = Files.newBufferedWriter(stage.resolve("network-edges.tsv"))) {
            FollowupSupport.row(out,EDGES);
            for (Hit h : displayed) {
                Edge e=h.edge;
                regulators.add(e.regulator); targets.add(e.target);
                String color = switch(e.mode) { case "Stimulation" -> "darkgreen"; case "Repression" -> "darkred"; default -> NA; };
                int length=150+50*(e.confidence.charAt(0)-'A');
                FollowupSupport.row(out,new String[]{e.regulator,e.target,e.confidence,e.mode,
                    e.mode + ": confidence level " + e.confidence,"to",Integer.toString(length),"TRUE",color});
            }
        }
        Set<Node> candidates=new LinkedHashSet<>();
        for (Hit h:firstTwoHundred) candidates.add(new Node(h.edge.regulator,title(h.regulator.name)));
        for (Hit h:firstTwoHundred) candidates.add(new Node(h.edge.target,title(h.target.name)));
        Set<Node> nodes=new LinkedHashSet<>();
        for (Node n:candidates) if (regulators.contains(n.symbol)) nodes.add(n);
        for (Node n:candidates) if (targets.contains(n.symbol)) nodes.add(n);
        try (var out=Files.newBufferedWriter(stage.resolve("network-nodes.tsv"))) {
            FollowupSupport.row(out,NODES);
            for (Node n:nodes) {
                String role = regulators.contains(n.symbol) ? (targets.contains(n.symbol) ? "Regulator/target" : "Regulator") : "Target";
                FollowupSupport.row(out,new String[]{n.symbol,"FALSE","25",n.symbol,n.title,role});
            }
        }
        manifest.put("network_edges",displayed.size());
        manifest.put("network_nodes",nodes.size());
    }

    private static final Pattern HTML_TAG = Pattern.compile("<[^>]+>");
    private static final Pattern ENTITY = Pattern.compile("&[A-Za-z0-9]+;");
    // textclean::replace_html substitutes only its 32 documented symbols, after replacing tags with a space.
    private static final Map<String,String> SYMBOLS = Map.ofEntries(
        Map.entry("copy","(c)"),Map.entry("reg","(r)"),Map.entry("trade","tm"),Map.entry("ldquo","\""),
        Map.entry("rdquo","\""),Map.entry("lsquo","'"),Map.entry("rsquo","'"),Map.entry("bull","-"),
        Map.entry("middot","-"),Map.entry("sdot","[]"),Map.entry("ndash","-"),Map.entry("mdash","-"),
        Map.entry("cent","cents"),Map.entry("pound","pounds"),Map.entry("euro","euro"),Map.entry("ne","!="),
        Map.entry("frac12","half"),Map.entry("frac14","quarter"),Map.entry("frac34","three fourths"),
        Map.entry("deg","degrees"),Map.entry("larr","<-"),Map.entry("rarr","->"),Map.entry("hellip","..."),
        Map.entry("nbsp"," "),Map.entry("lt","<"),Map.entry("gt",">"),Map.entry("amp","&"),Map.entry("quot","\""),
        Map.entry("apos","'"),Map.entry("yen","yen"),Map.entry("laquo","<<"),Map.entry("raquo",">>"));

    private static String title(String value) {
        String plain = HTML_TAG.matcher(value).replaceAll(" ");
        return ENTITY.matcher(plain).replaceAll(m -> {
            String key=m.group();
            return Matcher.quoteReplacement(SYMBOLS.getOrDefault(key.substring(1,key.length()-1),key));
        }).strip();
    }
}
