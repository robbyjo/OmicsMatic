/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

/** Cell Ontology is_a graph and the three published popV 0.2.2 accuracy measures. */
final class PopvOntology {
    static final String HELP = """
            popv evaluate-ontology --ontology FILE.obo[.gz] --labels TSV --out NEW [--unknown error|report]
                Labels are cell_id, predicted, truth. Supply exact Cell Ontology names.
                Writes relationships.tsv and summary.tsv with absolute, local and fine ontology comparisons.
            """;
    private PopvOntology() {}

    static final class Graph {
        private final Map<String, Set<String>> parents = new LinkedHashMap<>();
        private final Map<String, Set<String>> children = new HashMap<>();
        private final Map<String, Map<String,Integer>> upwards = new HashMap<>();

        private void node(String n) {
            parents.computeIfAbsent(n, k -> new LinkedHashSet<>());
            children.computeIfAbsent(n, k -> new LinkedHashSet<>());
        }

        boolean contains(String name) { return parents.containsKey(name); }
        int size() { return parents.size(); }

        Set<String> parents(String name) throws IOException {
            check(name);
            return Collections.unmodifiableSet(parents.get(name));
        }

        private void check(String name) throws IOException {
            if (!contains(name)) throw new IOException("Unknown Cell Ontology name '" + name + "'. Check spelling, case and ontology version.");
        }

        private Map<String,Integer> up(String name) throws IOException {
            check(name);
            Map<String,Integer> cached = upwards.get(name);
            if (cached != null) return cached;
            var result = new LinkedHashMap<String,Integer>();
            var queue = new ArrayDeque<String>();
            queue.add(name);
            while (!queue.isEmpty()) {
                String term = queue.remove();
                int d = result.getOrDefault(term, 0) + 1;
                for (String parent : parents.get(term)) {
                    if (result.putIfAbsent(parent, d) == null) queue.add(parent);
                }
            }
            upwards.put(name,result);
            return result;
        }

        Set<String> ancestors(String term) throws IOException {
            return Collections.unmodifiableSet(up(term).keySet());
        }

        int depth(String term) throws IOException {
            if ("cell".equals(term) && contains(term)) return 0;
            Integer result = up(term).get("cell");
            if (result == null) throw new IOException("No is_a path from '" + term + "' to the Cell Ontology root 'cell'. Check the ontology.");
            return result;
        }

        /** A shortest undirected path can traverse an ancestor or a common descendant. */
        private int undirected(String from, String to) {
            var queue = new ArrayDeque<String>();
            var distances = new HashMap<String,Integer>();
            distances.put(from,0);
            queue.add(from);
            while (!queue.isEmpty()) {
                String term = queue.remove();
                int d = distances.get(term) + 1;
                for (Set<String> axis : List.of(parents.get(term),children.get(term))) {
                    if (axis.contains(to)) return d;
                    for (String next : axis) if (distances.putIfAbsent(next,d)==null) queue.add(next);
                }
            }
            return -1;
        }

        private void validate() throws IOException {
            var remaining = new HashMap<String,Integer>();
            var roots = new ArrayDeque<String>();
            parents.forEach((name,p) -> {remaining.put(name,p.size()); if (p.isEmpty()) roots.add(name);});
            int visited = 0;
            while (!roots.isEmpty()) {
                String n = roots.remove();
                visited++;
                for (String c : children.get(n)) if (remaining.merge(c,-1,Integer::sum)==0) roots.add(c);
            }
            if (visited!=size()) throw new IOException("Cycle in Cell Ontology is_a edges. Supply an acyclic OBO file.");
        }
    }

    // obonet removes an unescaped trailing modifier and comment from OBO values.
    private static final Pattern TAG = Pattern.compile(
            "^(id|name|is_a|is_obsolete): *(.+?) ?((?<!\\\\)\\{.*?(?<!\\\\)\\})? ?((?<!\\\\)!.*?)?$");

    private static final class Term {
        String id, name;
        boolean obsolete;
        final List<String> parents = new ArrayList<>();
    }

    private static void register(Term term, Map<String,Term> terms) throws IOException {
        if (term==null || term.obsolete) return;
        if (term.id == null) throw new IOException("Missing id in OBO Term stanza");
        if (term.id.startsWith("CL:") && (term.name==null || term.name.isBlank()))
            throw new IOException("Missing name for OBO term "+term.id);
        if (terms.putIfAbsent(term.id,term)!=null) throw new IOException("Duplicate OBO term id "+term.id);
    }

    static Graph read(Path file) throws IOException {
        var terms = new LinkedHashMap<String,Term>();
        try (BufferedReader reader = FollowupSupport.textReader(file)) {
            Term term = null;
            String line;
            while ((line=reader.readLine())!=null) {
                line = line.strip();
                if (line.startsWith("[") && line.endsWith("]")) {
                    register(term,terms);
                    term = line.equals("[Term]") ? new Term() : null;
                } else if (term!=null) {
                    var tag = TAG.matcher(line);
                    if (tag.matches()) {
                        String value = tag.group(2);
                        switch (tag.group(1)) {
                            case "id" -> term.id=value;
                            case "name" -> term.name=value;
                            case "is_a" -> term.parents.add(value);
                            case "is_obsolete" -> term.obsolete=value.equals("true");
                            default -> throw new AssertionError(tag.group(1));
                        }
                    }
                }
            }
            register(term,terms);
        }
        // make_ontology_dag first maps names to IDs. The last ID wins a duplicate name.
        var byName = new LinkedHashMap<String,String>();
        terms.values().forEach(t -> {if(t.name!=null) byName.put(t.name,t.id);});
        var g = new Graph();
        var selected = new HashSet<>(byName.values());
        for (Term t : terms.values()) {
            if (!t.id.startsWith("CL:") || !selected.contains(t.id)) continue;
            g.node(t.name);
            for (String id : t.parents) {
                if (!id.startsWith("CL:")) continue;
                Term p = terms.get(id);
                if (p==null) throw new IOException("Missing Cell Ontology parent "+id+" for "+t.id+". Supply the complete OBO.");
                g.node(p.name);
                g.parents.get(t.name).add(p.name);
                g.children.get(p.name).add(t.name);
            }
        }
        if (g.size()==0) throw new IOException("No named nonobsolete CL: terms in ontology");
        g.validate();
        return g;
    }

    private record Pair(String predicted, String truth) {}
    private record Match(int absolute, String coarse, String fine, String status) {}

    private static Match evaluate(Graph g, Pair p, boolean report) throws IOException {
        String pred=p.predicted(), truth=p.truth();
        int absolute=pred.toLowerCase(Locale.ROOT).equals(truth.toLowerCase(Locale.ROOT)) ? 1 : 0;
        if (!pred.isBlank() && pred.equals(truth)) {
            return new Match(1,"exact","0",g.contains(pred) ? "OK" : "EXACT_OUTSIDE_ONTOLOGY");
        }
        if (!g.contains(pred) || !g.contains(truth)) {
            if (!report) g.check(!g.contains(pred) ? pred : truth);
            return new Match(pred.isBlank() || truth.isBlank() ? 0 : absolute, "NA","NA","UNKNOWN");
        }
        String local = !Collections.disjoint(g.parents(pred),g.parents(truth)) ? "sibling"
                : g.parents(truth).contains(pred) ? "parent" : g.parents(pred).contains(truth) ? "child" : "no match";
        Integer d = g.up(truth).get(pred);
        if (d!=null) return new Match(absolute,local,String.valueOf(d-1),"OK");
        d=g.up(pred).get(truth);
        if (d!=null) return new Match(absolute,local,String.valueOf(1-d),"OK");
        int steps=g.undirected(pred,truth);
        if (steps>=0) return new Match(absolute,local,steps+"_sib","OK");
        if (!report) throw new IOException("Disconnected ontology terms '"+pred+"' and '"+truth+"'. Check this OBO or use --unknown report.");
        return new Match(absolute,local,"NA","DISCONNECTED");
    }

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String mode=options.getOrDefault("unknown","error");
        if (!Set.of("error","report").contains(mode)) throw new IOException("--unknown expects error or report");
        Graph g=read(PopvCli.input(options,"ontology",manifest));
        var cells=new HashSet<String>();
        var cache=new HashMap<Pair,Match>();
        var counts=new TreeMap<String,Integer>();
        int uncertain=0, exact=0;
        try (var input=new NumbatTable(PopvCli.input(options,"labels",manifest),"cell_id","predicted","truth");
             var output=VariantScoreAnalysis.output(work,"relationships.tsv","cell_id","predicted","truth","absolute","relationship","fine_distance","status")) {
            CSVRecord row;
            while ((row=input.next())!=null) {
                String id=row.get("cell_id");
                if (id.isBlank() || !cells.add(id)) throw new IOException("Blank or repeated cell_id at row "+row.getRecordNumber());
                Pair pair=new Pair(row.get("predicted"),row.get("truth"));
                Match value=cache.get(pair);
                if (value==null) {
                    value=evaluate(g,pair,mode.equals("report"));
                    cache.put(pair,value);
                }
                exact+=value.absolute();
                if (!value.status().equals("OK")) uncertain++;
                counts.merge(value.coarse(),1,Integer::sum);
                output.printRecord(id,pair.predicted(),pair.truth(),value.absolute(),value.coarse(),value.fine(),value.status());
            }
        }
        if (cells.isEmpty()) throw new IOException("No cell labels in supplied comparison");
        try (var summary=VariantScoreAnalysis.output(work,"summary.tsv","metric","count")) {
            summary.printRecord("cells",cells.size());
            summary.printRecord("absolute_matches",exact);
            for (String name : List.of("exact","sibling","parent","child","no match","NA"))
                summary.printRecord("relationship_"+name.replace(' ','_'),counts.getOrDefault(name,0));
            summary.printRecord("flagged_rows",uncertain);
        }
        if (uncertain>0) warnings.add(uncertain+" label pairs involve unknown or disconnected terms. Exact nonempty identical names follow the source equality check before graph lookup. Inspect status in relationships.tsv.");
        manifest.put("ontology_nodes",g.size());
        manifest.put("distinct_label_pairs",cache.size());
        manifest.put("unknown_policy",mode);
    }
}
