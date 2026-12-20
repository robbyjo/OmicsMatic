/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import org.jlinalg.cli.MaxQuantRollup.Signal;

/** Subset grouping on observed distinct sequences, before consulting any exported assignments. */
final class MaxQuantInference {
    private MaxQuantInference() {}

    private static final Pattern SEQUENCE=Pattern.compile("[A-Z]+");
    private static final Pattern SCORE=Pattern.compile("[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]{1,3})?");

    private record Peptide(String sequence,Set<String> proteins,BigDecimal score,Signal signal) {}
    private record Choice(Group owner,String reason) {}

    private static final class Group {
        final Set<Integer> support;
        final SortedSet<String> leaders=new TreeSet<>(), members=new TreeSet<>(), possible=new TreeSet<>();
        final SortedSet<String> majority=new TreeSet<>(), possibleMajority=new TreeSet<>();
        final Signal uniqueSignal=new Signal(),razorSignal=new Signal();
        BigDecimal sum=BigDecimal.ZERO;
        int missing,unique,razor,unresolved;

        Group(Set<Integer> support) { this.support=support; }
        String key() { return leaders.first(); }

        void addProtein(String id,boolean certain,boolean major) {
            (certain ? members : possible).add(id);
            if (major) (certain ? majority : possibleMajority).add(id);
        }

        void measure(Choice choice,Peptide p) throws IOException {
            if (choice.owner==null) unresolved++;
            if (choice.owner!=this) return;
            razor++;
            if (p.signal!=null) razorSignal.add(p.signal);
            if (choice.reason.equals("UNIQUE")) {
                unique++;
                if (p.signal!=null) uniqueSignal.add(p.signal);
            }
        }
    }

    private final NavigableMap<Integer,Peptide> peptides=new TreeMap<>();
    private final NavigableMap<String,Set<Integer>> support=new TreeMap<>();
    private final NavigableMap<String,Group> maxima=new TreeMap<>();
    private final Map<Integer,List<Group>> candidates=new HashMap<>();

    private void read(Path path,boolean tmt,Map<String,Long> totals) throws IOException {
        Set<String> sequences=new HashSet<>();
        long missing=0;
        try (var t=new MaxQuantTable(path)) {
            t.need("id","Sequence","Proteins","Score");
            if (tmt) t.reporters(MaxQuantRollup.NAMES);
            while (t.next()) {
                int id=t.id("id");
                t.require(!peptides.containsKey(id),"Duplicate peptide id");
                String sequence=t.token("Sequence");
                t.require(SEQUENCE.matcher(sequence).matches() && sequences.add(sequence),
                        "Supply one row per distinct unmodified uppercase peptide sequence");
                String value=t.get("Score");
                BigDecimal score=null;
                if (value.equals("NaN")) missing++;
                else {
                    t.require(value.length()<=80 && SCORE.matcher(value).matches(),"Invalid Score. Use NaN for missing");
                    score=new BigDecimal(value);
                }
                Set<String> proteins=new TreeSet<>();
                String ids=t.get("Proteins");
                if (!ids.isEmpty()) for (String protein:ids.split(";",-1)) {
                    t.require(!protein.isBlank() && protein.equals(protein.strip())
                            && protein.chars().noneMatch(Character::isISOControl) && proteins.add(protein),
                            "Invalid or duplicate accession in Proteins");
                    support.computeIfAbsent(protein,k->new HashSet<>()).add(id);
                }
                peptides.put(id,new Peptide(sequence,proteins,score,tmt ? Signal.read(t) : null));
            }
        }
        totals.put("missing_scores",missing);
        totals.put("peptides",(long)peptides.size());
        totals.put("proteins",(long)support.size());
    }

    private int rarest(Set<Integer> ids) {
        int selected=-1,count=Integer.MAX_VALUE;
        for (int id:ids) {
            int size=peptides.get(id).proteins.size();
            if (size<count) { selected=id; count=size; }
        }
        return selected;
    }

    // All supersets contain even the least shared peptide. The posting list for that
    // peptide suffices for both the maximality test and complete subset assignment.
    private void index(Map<String,Long> totals) {
        Map<Set<Integer>,Group> classes=new HashMap<>();
        for (var e:support.entrySet())
            classes.computeIfAbsent(e.getValue(),Group::new).leaders.add(e.getKey());
        for (var g:classes.values()) {
            boolean subset=false;
            for (var protein:peptides.get(rarest(g.support)).proteins) {
                Set<Integer> other=support.get(protein);
                if (other.size()>g.support.size() && other.containsAll(g.support)) {
                    subset=true;
                    break;
                }
            }
            if (!subset) maxima.put(g.key(),g);
        }
        for (var g:maxima.values()) {
            for (int id:g.support) {
                candidates.computeIfAbsent(id,k->new ArrayList<>()).add(g);
                BigDecimal value=peptides.get(id).score;
                if (value==null) g.missing++;
                else g.sum=g.sum.add(value);
            }
        }
        totals.put("support_sets",(long)classes.size());
        totals.put("groups",(long)maxima.size());
        totals.put("multiple_leaders",maxima.values().stream().filter(g->g.leaders.size()>1).count());
    }

    private void memberships(Path dir,Map<String,Long> totals) throws IOException {
        long ambiguous=0;
        try (var t=output(dir,"proteins.tsv","protein","peptides","groups","majority_groups")) {
            for (var e:support.entrySet()) {
                Set<Integer> observed=e.getValue();
                List<Group> groups=candidates.get(rarest(observed)).stream()
                        .filter(g->g.support.containsAll(observed)).toList();
                if (groups.isEmpty()) throw new IOException("Missing maximal support for "+e.getKey());
                if (groups.size()>1) ambiguous++;
                var all=new StringJoiner(";");
                var major=new StringJoiner(";");
                for (var g:groups) {
                    boolean majority=2L*observed.size()>=g.support.size();
                    g.addProtein(e.getKey(),groups.size()==1,majority);
                    all.add(g.key());
                    if (majority) major.add(g.key());
                }
                t.printRecord(e.getKey(),observed.size(),all,major);
            }
        }
        totals.put("ambiguous_proteins",ambiguous);
    }

    private static Choice choose(List<Group> groups) {
        if (groups.isEmpty()) return new Choice(null,"UNMAPPED");
        if (groups.size()==1) return new Choice(groups.get(0),"UNIQUE");
        int max=0,count=0;
        Group winner=null;
        for (Group g:groups) {
            int size=g.support.size();
            if (size>max) { winner=g; max=size; count=1; }
            else if (size==max) count++;
        }
        if (count==1) return new Choice(winner,"COUNT");
        int ties=0;
        for (Group g:groups) if (g.support.size()==max) {
            if (g.missing>0) return new Choice(null,"MISSING_SCORE");
            int order=g.sum.compareTo(winner.sum);
            if (order>0) { winner=g; ties=1; }
            else if (order==0) ties++;
        }
        return ties==1 ? new Choice(winner,"SCORE") : new Choice(null,"TIE");
    }

    private void assignments(Path dir,Map<String,Long> totals) throws IOException {
        for (String reason:List.of("unique","unmapped","count","score","missing_score","tie"))
            totals.put(reason,0L);
        try (var t=output(dir,"assignments.tsv","id","Sequence","groups","unique","razor","decision")) {
            for (var e:peptides.entrySet()) {
                List<Group> groups=candidates.getOrDefault(e.getKey(),List.of());
                Choice c=choose(groups);
                totals.merge(c.reason.toLowerCase(Locale.ROOT),1L,Long::sum);
                var keys=new StringJoiner(";");
                for (var g:groups) {
                    keys.add(g.key());
                    g.measure(c,e.getValue());
                }
                String unique=groups.isEmpty() ? "NA" : groups.size()==1 ? "yes" : "no";
                t.printRecord(e.getKey(),e.getValue().sequence,keys,unique,c.owner==null?"":c.owner.key(),c.reason);
            }
        }
    }

    private long signals(Path dir,boolean unique) throws IOException {
        long positive=0;
        try (var w=Files.newBufferedWriter(dir.resolve(unique?"unique.tsv":"razor.tsv"))) {
            w.write("group\tselected\t"+String.join("\t",MaxQuantRollup.NAMES)+"\n");
            for (var g:maxima.values()) {
                Signal s=unique?g.uniqueSignal:g.razorSignal;
                if (!s.empty()) positive++;
                w.write(g.key()+"\t"+(unique?g.unique:g.razor));
                s.write(w);
            }
        }
        return positive;
    }

    private void report(Path dir,boolean tmt,Map<String,Long> totals,List<String> warnings) throws IOException {
        try (var t=output(dir,"groups.tsv","group","leaders","members","possible_members","majority",
                "possible_majority","peptides","unique","razor","unresolved","score_sum","missing_scores")) {
            for (var g:maxima.values()) {
                t.printRecord(g.key(),String.join(";",g.leaders),String.join(";",g.members),
                        String.join(";",g.possible),String.join(";",g.majority),String.join(";",g.possibleMajority),
                        g.support.size(),g.unique,g.razor,g.unresolved,g.missing>0?"NA":g.sum.toPlainString(),g.missing);
            }
        }
        if (tmt) {
            totals.put("positive_unique_groups",signals(dir,true));
            totals.put("positive_razor_groups",signals(dir,false));
            if (totals.get("positive_unique_groups")==0 && !maxima.isEmpty())
                warnings.add("No unique reporter signal. Review observed membership and channel data.");
        }
        long missing=totals.get("unmapped"), disputed=totals.get("ambiguous_proteins");
        long unresolved=totals.get("tie")+totals.get("missing_score");
        if (missing>0) warnings.add(missing+" unmapped peptides excluded. Check empty Proteins fields, including decoys.");
        if (disputed>0) warnings.add(disputed+" proteins fit multiple groups. Inspect proteins.tsv. "
                +"Possible members are not counted as certain members.");
        if (totals.get("missing_scores")>0) warnings.add(totals.get("missing_scores")
                +" missing scores preserved. A size tie requires complete scores for every top group.");
        if (unresolved>0) warnings.add(unresolved+" shared peptides have no razor owner. "
                +"Review MISSING_SCORE and TIE in assignments.tsv. No arbitrary assignment was made.");
        warnings.add("Group keys are stable accession labels. Check all co-leaders. Score ties use the sum of "
                +"peptide scores as a reconstruction. Keep control and site flags from the source for review. "
                +"For published P144 selection use aggregate with the original group and uniqueness fields.");
    }

    static void run(Path input,String reporters,Path dir,Map<String,Long> totals,List<String> warnings,
                    Map<String,Object> manifest) throws IOException {
        if (!Set.of("none","tmt10").contains(reporters)) throw new IOException("Use --reporters tmt10 or none");
        boolean tmt=reporters.equals("tmt10");
        manifest.put("reporters",reporters);
        manifest.put("membership","maximal observed sequence sets with all compatible subset memberships");
        manifest.put("razor","largest sequence count then sum of complete scores, withhold unresolved");
        var graph=new MaxQuantInference();
        graph.read(input,tmt,totals);
        graph.index(totals);
        graph.memberships(dir,totals);
        graph.assignments(dir,totals);
        graph.report(dir,tmt,totals,warnings);
    }
}
