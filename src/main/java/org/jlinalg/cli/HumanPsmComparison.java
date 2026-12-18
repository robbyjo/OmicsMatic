/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;

/** P032 spectral counts, with one replicate permutation per state, assay and assignment. */
final class HumanPsmComparison {
    private HumanPsmComparison() {}
    private static final String HEADER="Bait\tPrey\tSpec\tSpecSum\tctrlCounts";
    private static final List<String> ASSIGNMENTS=List.of("primary","unique","inclusive");
    private static final List<String> ORDERS=List.of("123","132","213","231","312","321");
    private record Pair(String bait,String prey) {}
    private record Group(String bait,String assay,String assignment) {}

    private static final class Totals {
        long rows;
        final long[] exact=new long[ORDERS.size()];
        final long[] absoluteError=new long[ORDERS.size()];

        void add(long[] published,long[] observed) {
            rows++;
            for (int p=0;p<ORDERS.size();p++) {
                String order=ORDERS.get(p);
                boolean match=true;
                for (int i=0;i<3;i++) {
                    // Nonnegative counts guarantee a representable signed difference.
                    long delta=observed[order.charAt(i)-'1']-published[i];
                    match&=delta==0;
                    absoluteError[p]=Math.addExact(absoluteError[p],Math.abs(delta));
                }
                if (match) exact[p]++;
            }
        }
    }

    private static IOException invalid(long n,String problem) {
        return new IOException("Published data row "+n+". "+problem);
    }

    private static long count(String text,long n,String column) throws IOException {
        if (!text.isEmpty() && text.chars().allMatch(c->c>='0' && c<='9')) {
            try {
                return Long.parseLong(text);
            } catch (NumberFormatException ex) {
                throw invalid(n,column+" count exceeds integer range");
            }
        }
        throw invalid(n,"Expected a nonnegative integer in "+column);
    }

    private static long[] triplet(String text,long n,String column) throws IOException {
        String[] parts=text.split("\\|",-1);
        if (parts.length!=3) throw invalid(n,"Expected three pipe-separated counts in "+column);
        long[] values=new long[3];
        for (int i=0;i<3;i++) values[i]=count(parts[i],n,column);
        return values;
    }

    private static long sum(long[] v) {
        return Math.addExact(Math.addExact(v[0],v[1]),v[2]);
    }

    private static boolean unorderedEqual(long[] a,long[] b) {
        long[] x=a.clone(), y=b.clone();
        Arrays.sort(x);
        Arrays.sort(y);
        return Arrays.equals(x,y);
    }

    private static long[] observations(List<String> runs,Map<String,Map<String,long[]>> byRun,
                                       String prey,int assignment) throws IOException {
        long[] observed=new long[3];
        for (int i=0;i<3;i++) {
            var run=byRun.get(runs.get(i));
            if (run==null) throw new IOException("Missing spectral counts for a design run");
            var counts=run.get(prey);
            if (counts==null) continue;
            if (counts.length!=ASSIGNMENTS.size() || counts[assignment]<0)
                throw new IOException("Invalid accession count vector in design run");
            observed[i]=counts[assignment];
        }
        return observed;
    }

    static Map<String,Long> compare(Path published,Path folder,Map<String,Map<String,long[]>> byRun,
                                    Map<String,List<String>> layout,List<String> warnings) throws IOException {
        var pairs=new HashSet<Pair>();
        var accessions=new HashSet<String>();
        var totals=new LinkedHashMap<Group,Totals>();
        long n=0, vectors=0, orderedMatches=0, unorderedMatches=0, sumMatches=0;
        try (var reader=FollowupSupport.textReader(published);
             var out=Files.newBufferedWriter(folder.resolve("comparison.tsv"),StandardOpenOption.CREATE_NEW)) {
            if (!HEADER.equals(reader.readLine()))
                throw new IOException("Expected tab-separated columns Bait, Prey, Spec, SpecSum and ctrlCounts in order");
            out.write("bait\tprey\tassay\tassignment\tpublished\tobserved\tordered\tunordered_equal\tsum_equal\tobserved_minus_published\n");
            String line;
            while ((line=reader.readLine())!=null) {
                n++;
                String[] f=line.split("\t",-1);
                if (f.length!=5) throw invalid(n,"Expected five tab-separated fields");
                String bait=f[0], prey=f[1];
                String state=switch (bait) {
                    case "R_MED12" -> "resting";
                    case "S_MED12" -> "stimulated";
                    default -> throw invalid(n,"Bait must be R_MED12 or S_MED12");
                };
                if (!prey.matches("[A-Z0-9]+(?:-[1-9][0-9]*)?"))
                    throw invalid(n,"Use one unmodified accession in Prey");
                if (!pairs.add(new Pair(bait,prey))) throw invalid(n,"Repeated Bait and Prey pair");
                accessions.add(prey);
                long[] spec=triplet(f[2],n,"Spec"), control=triplet(f[4],n,"ctrlCounts");
                if (sum(spec)!=count(f[3],n,"SpecSum"))
                    throw invalid(n,"SpecSum differs from the sum of the three Spec counts");
                for (String assay:List.of("MED12","IgG")) {
                    String key=state+"/"+assay+" IP";
                    var runs=layout.get(key);
                    if (runs==null || runs.size()!=3 || new HashSet<>(runs).size()!=3)
                        throw new IOException("Expected three distinct design replicates for "+key);
                    boolean ip=assay.equals("MED12");
                    long[] expected=ip?spec:control;
                    long expectedSum=sum(expected);
                    for (int a=0;a<ASSIGNMENTS.size();a++) {
                        String assignment=ASSIGNMENTS.get(a);
                        long[] observed=observations(runs,byRun,prey,a);
                        long difference=sum(observed)-expectedSum;
                        boolean ordered=Arrays.equals(expected,observed);
                        boolean unordered=ordered || unorderedEqual(expected,observed);
                        totals.computeIfAbsent(new Group(bait,assay,assignment),k->new Totals()).add(expected,observed);
                        vectors++;
                        if (ordered) orderedMatches++;
                        if (unordered) unorderedMatches++;
                        if (difference==0) sumMatches++;
                        out.write(bait+"\t"+prey+"\t"+assay+"\t"+assignment+"\t"+(ip?f[2]:f[4])+"\t"
                                +observed[0]+"|"+observed[1]+"|"+observed[2]+"\t"+ordered+"\t"+unordered+"\t"
                                +(difference==0)+"\t"+difference+"\n");
                    }
                }
            }
        } catch (ArithmeticException ex) {
            throw invalid(n,"Count total or accumulated absolute error exceeds integer range");
        }

        try (var out=Files.newBufferedWriter(folder.resolve("permutations.tsv"),StandardOpenOption.CREATE_NEW)) {
            out.write("bait\tassay\tassignment\torder\trows\texact\tabsolute_error\n");
            for (var entry:totals.entrySet()) {
                Group g=entry.getKey();
                Totals t=entry.getValue();
                for (int i=0;i<ORDERS.size();i++)
                    out.write(g.bait+"\t"+g.assay+"\t"+g.assignment+"\t"+ORDERS.get(i)+"\t"
                            +t.rows+"\t"+t.exact[i]+"\t"+t.absoluteError[i]+"\n");
            }
        }
        if (n==0) throw new IOException("No published count rows. Supply triplets or omit --published");
        long absent=2L*accessions.size()-n;
        warnings.add("WARNING. Published replicate order is unknown. Ordered matches assume SDRF replicate order. "
                +"Review all six global orders per state, assay and assignment in permutations.tsv. No order was selected.");
        warnings.add("WARNING. Coverage is limited to published pairs. "+absent
                +" missing state and accession combinations remain unobserved. A zero observed count means "
                +"no retained spectra were assigned under that rule.");
        if (vectors>sumMatches)
            warnings.add("WARNING. Some spectral totals differ. Review comparison.tsv and the search and assignment settings.");
        return Map.of("published_rows",n,"compared_vectors",vectors,"ordered_matches",orderedMatches,
                "unordered_matches",unorderedMatches,"sum_matches",sumMatches,"missing_published_pairs",absent,
                "permutations",(long)totals.size()*ORDERS.size());
    }
}
