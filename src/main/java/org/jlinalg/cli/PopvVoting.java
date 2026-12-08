/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** Consensus rules in popv 0.2.2 and the P093 notebook submodule. */
final class PopvVoting {
    private PopvVoting() {}
    record Rank(long votes,int depth,int direct) implements Comparable<Rank> {
        public int compareTo(Rank r) {
            int c=Long.compare(votes,r.votes);
            if (c==0) c=Integer.compare(depth,r.depth);
            return c==0?Integer.compare(direct,r.direct):c;
        }
    }
    private static final class Count {
        final int insertion;
        int votes,direct;
        Count(int insertion) {this.insertion=insertion;}
    }
    private record Pick(String label,Rank rank) {}
    private static final class Ancestors {
        final PopvOntology.Graph graph;
        final Map<String,List<String>> ordered=new HashMap<>();
        Ancestors(PopvOntology.Graph graph,Path order) throws IOException {
            this.graph=graph;
            if (order==null) return;
            try (var in=new NumbatTable(order,PopvCli.TSV,"label","ancestor")) {
                CSVRecord row;
                while ((row=in.next())!=null)
                    ordered.computeIfAbsent(row.get("label"),k->new ArrayList<>()).add(row.get("ancestor"));
            }
            for (var e:ordered.entrySet()) {
                Set<String> labels=new HashSet<>(e.getValue());
                if (labels.size()!=e.getValue().size() || !labels.equals(graph.ancestors(e.getKey())))
                    throw new IOException("Ancestor order for "+e.getKey()+" must list each actual is_a ancestor exactly once");
            }
        }
        Collection<String> values(String label) throws IOException {
            return ordered.containsKey(label)?ordered.get(label):graph.ancestors(label);
        }
    }
    static void run(String op,Map<String,String> options,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path input=PopvCli.input(options,"predictions",manifest);
        String cell=options.getOrDefault("cell-column","cell_id");
        List<String> methods=Arrays.asList(FollowupSupport.required(options,"methods").split(",",-1));
        if (methods.stream().anyMatch(String::isBlank) || methods.contains(cell))
            throw new IOException("Supply classifier column names in original order, separate from the cell identifier");
        if (new HashSet<>(methods).size()!=methods.size()) warnings.add("WARNING. Repeated classifier columns receive repeated votes. Verify the intended method list.");
        boolean plain=op.equals("consensus"),parent=op.equals("ontology-parent");
        String onclass=options.getOrDefault("onclass-column","popv_onclass_prediction");
        int errors=Integer.parseInt(options.getOrDefault("allowed-errors","2"));
        Ancestors ontology=null;
        if (!plain) {
            if (!parent && !methods.contains(onclass)) throw new IOException("Include the full OnClass column "+onclass+" in --methods");
            var graph=PopvOntology.read(PopvCli.input(options,"ontology",manifest));
            ontology=new Ancestors(graph,options.containsKey("ancestor-order")?PopvCli.input(options,"ancestor-order",manifest):null);
            if (parent && (errors<0 || errors>=methods.size()))
                warnings.add("WARNING. The allowed error count is outside the usual range for this number of classifiers. The original vote cap is applied literally.");
        }
        String[] header=plain?new String[]{"cell_id","popv_majority_vote_prediction","popv_majority_vote_score"}:
                parent?new String[]{"cell_id","popv_parent"}:
                        new String[]{"cell_id","popv_prediction","popv_prediction_score","popv_prediction_depth","popv_prediction_onclass_relative_depth"};
        Set<String> ids=new HashSet<>();long missing=0;
        try (var in=new NumbatTable(input,PopvCli.TSV,cell);var out=VariantScoreAnalysis.output(work,"predictions.tsv",header)) {
            in.require(methods.toArray(String[]::new));
            CSVRecord row;
            while ((row=in.next())!=null) {
                String id=row.get(cell);
                if (id.isEmpty() || !ids.add(id)) throw new IOException("Empty or repeated cell identifier at data row "+row.getRecordNumber());
                if (plain) {
                    var result=majority(row,methods);
                    out.printRecord(id,result.getKey(),result.getValue());
                } else {
                    for (String method:methods) if (row.get(method).isEmpty()) missing++;
                    Pick best=ontologyPick(row,methods,onclass,ontology,parent,errors);
                    if (parent) out.printRecord(id,best.label());
                    else out.printRecord(id,best.label(),best.rank().votes(),best.rank().depth(),
                            ontology.graph.depth(row.get(onclass))+1-best.rank().depth());
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("No classifier rows supplied");
        if (missing>0) warnings.add("WARNING. Skipped "+missing+" empty classifier predictions during ancestor voting, as in the original package.");
        manifest.put("methods",methods);manifest.put("cells",ids.size());
        if (parent) manifest.put("allowed_errors",errors);
        if (!plain && !parent) manifest.put("onclass_column",onclass);
    }
    private static Map.Entry<String,Integer> majority(CSVRecord row,List<String> methods) throws IOException {
        Map<String,Integer> counts=new HashMap<>();
        for (String method:methods) {
            String value=row.get(method);
            if (value.isEmpty()) throw new IOException("Missing "+method+" label at row "+row.getRecordNumber()+"; NumPy majority requires comparable labels. Restore the output or select a complete method set");
            counts.merge(value,1,Integer::sum);
        }
        return counts.entrySet().stream().min((a,b)->{
            int c=Integer.compare(b.getValue(),a.getValue());
            return c==0?Arrays.compare(a.getKey().codePoints().toArray(),b.getKey().codePoints().toArray()):c;
        }).orElseThrow();
    }
    private static Pick ontologyPick(CSVRecord row,List<String> methods,String onclass,Ancestors ontology,boolean parent,int errors) throws IOException {
        // The original tie expression uses the last prediction's initial for every candidate.
        String last=row.get(methods.get(methods.size()-1));
        if (last.isEmpty() || !"abcdefghijklmnopqrstuvwxyz".contains(last.substring(0,last.offsetByCodePoints(0,1)).toLowerCase(Locale.ROOT)))
            throw new IOException("The original tie expression needs an ASCII initial on the last classifier label at row "+row.getRecordNumber()+". Inspect classifier order and labels");
        if (!parent && row.get(onclass).isEmpty()) throw new IOException("Missing OnClass depth at row "+row.getRecordNumber()+"; restore the full OnClass prediction");
        Map<String,Count> counts=new LinkedHashMap<>();
        counts.put("cell",new Count(0));
        int insertion=1;
        for (String key:methods) {
            String label=row.get(key);
            if (label.isEmpty()) continue;
            if (parent || key.equals(onclass)) {
                boolean knownOrder=ontology.ordered.containsKey(label);
                for (String term:ontology.values(label)) {
                    counts.putIfAbsent(term,new Count(insertion));
                    counts.get(term).votes++;
                    if (knownOrder) insertion++;
                }
                insertion++;
            }
            counts.putIfAbsent(label,new Count(insertion++));
            Count count=counts.get(label);count.votes++;count.direct++;
        }
        Rank top=null;String winner=null;int first=0;boolean ambiguous=false;
        for (var entry:counts.entrySet()) {
            String term=entry.getKey();Count c=entry.getValue();
            Rank rank=new Rank(parent?Math.min((long)methods.size()-errors,c.votes):c.votes,
                    ontology.graph.depth(term)+1,parent?c.direct:0);
            int cmp=top==null?1:rank.compareTo(top);
            if (cmp>0 || (cmp==0 && c.insertion<first)) {
                winner=term;top=rank;first=c.insertion;ambiguous=false;
            } else if (cmp==0 && c.insertion==first) ambiguous=true;
        }
        if (ambiguous) throw new VariantScoreAnalysis.Unavailable("At row "+row.getRecordNumber()+" tied ontology ancestors depend on Python set iteration. Supply --ancestor-order exported from the original graph run with the same environment and hash seed");
        return new Pick(winner,top);
    }
}
