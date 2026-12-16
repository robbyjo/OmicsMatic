/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import jdistlib.HyperGeometric;

/** R016 overrepresentation tests on explicit gene and pathway sets. */
final class BoneEnrichmentCli {
    private BoneEnrichmentCli() {}
    private static final String HELP = """
            bone-enrichment ritan --queries QUERY.tsv --terms SETS.tsv --universe GENES.tsv
              [--family dysplasia|mgi] --out NEW
            bone-enrichment reactome --queries QUERY.tsv --terms SETS.tsv --universe GENES.tsv --out NEW
              Supply group,gene pairs, term,gene pairs and a background gene column.
              Use human Ensembl IDs for ritan or mouse Entrez IDs for reactome.
              SKIP3. Restore missing files. FAIL2. Check duplicates, IDs and background.
              Retry in a new directory. See docs/literature/bone-enrichment.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            boolean react = args[0].equals("reactome");
            if (!react && !args[0].equals("ritan")) throw new IllegalArgumentException("Choose reactome or ritan");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),react
                    ? Set.of("queries","terms","universe","out") : Set.of("queries","terms","universe","out","family"));
            return VariantScoreAnalysis.execute("bone-enrichment",args[0],opts,out,err,(dir,m,w) -> {
                String family = react ? "reactome" : opts.getOrDefault("family","dysplasia");
                if (!react && !Set.of("dysplasia","mgi").contains(family))
                    throw new IOException("Choose dysplasia or mgi");
                Pin q = input(opts,"queries"), t = input(opts,"terms"), u = input(opts,"universe");
                m.put("queries_sha256",q.sha256());
                m.put("terms_sha256",t.sha256());
                m.put("universe_sha256",u.sha256());
                m.put("family",family);
                var groups = sets(q.path(),"group");
                var terms = sets(t.path(),"term");
                var universe = new HashSet<String>();
                try (var raw = open(u.path(),"gene")) {
                    for (var r : raw) {
                        String gene = field(r,"gene");
                        if (!universe.add(gene)) throw new IOException("Repeated universe ID " + gene);
                    }
                }
                m.put("groups",groups.size());
                m.put("terms",terms.size());
                m.put("supplied_universe",universe.size());
                analyze(groups,terms,universe,family,dir,m,w);
                q.check();
                t.check();
                u.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bone-enrichment --help.");
            return 2;
        }
    }

    private static Map<String,Set<String>> sets(Path file,String key) throws IOException {
        Map<String,Set<String>> map = new LinkedHashMap<>();
        try (var table = open(file,key,"gene")) {
            for (var row : table) {
                String name = field(row,key), id = field(row,"gene");
                boolean added = map.computeIfAbsent(name,k -> new LinkedHashSet<>()).add(id);
                if (key.equals("group") && !added) throw new IOException("Duplicate query pair " + name + " / " + id);
            }
        }
        if (map.isEmpty()) throw new IOException("Supply at least one " + key);
        return map;
    }

    private record Test(String term,int size,int hits,String genes,double p) {}

    private static void analyze(Map<String,Set<String>> queries, Map<String,Set<String>> terms, Set<String> universe,
                                String family, Path dir, Map<String,Object> meta, List<String> warnings) throws Exception {
        boolean react = family.equals("reactome");
        var annotated = new HashSet<String>();
        terms.values().forEach(annotated::addAll);
        if (react) universe.retainAll(annotated);
        int N = universe.size();
        if (N<2) throw new IOException("Supply at least two usable background genes");
        meta.put("effective_universe",N);
        Map<String,Integer> sizes = new HashMap<>();
        for (var pair : terms.entrySet()) {
            int count=0;
            for (String gene : pair.getValue()) if (universe.contains(gene)) count++;
            sizes.put(pair.getKey(),count);
        }
        long tests=0, missed=0;
        try (var result=output(dir,"results.tsv","group","term","hits","draws","term_size","population","genes",
                     "p","p_bonferroni","p_final","qvalue","fold_enrichment","significant");
             var unmatched=output(dir,"unmatched.tsv","group","gene","reason");
             var audit=output(dir,"groups.tsv","group","input","draws","tested","pi0")) {
            for (var group : queries.entrySet()) {
                var genes = new LinkedHashSet<String>();
                for (String id : group.getValue()) {
                    if (react ? annotated.contains(id) : universe.contains(id)) genes.add(id);
                    if (!universe.contains(id)) {
                        missed++;
                        unmatched.printRecord(group.getKey(),id,react
                                ? (annotated.contains(id) ? "outside_background_counted_as_draw" : "unannotated")
                                : "outside_background");
                    }
                }
                int draws = genes.size();
                if (draws>N) throw new IOException("More annotated draws than background genes in " + group.getKey());
                var testsHere = new ArrayList<Test>();
                for (var term : terms.entrySet()) {
                    int size = sizes.get(term.getKey());
                    if (react && (size<10 || size>500 || Collections.disjoint(term.getValue(),genes))) continue;
                    var overlap = new ArrayList<String>();
                    for (String id : genes) if (universe.contains(id) && term.getValue().contains(id)) overlap.add(id);
                    int hits = overlap.size();
                    double p = hits==0 || (!react && hits==1) ? 1 :
                            HyperGeometric.cumulative(hits-1.0,size,N-size,draws,false,false);
                    if (!Double.isFinite(p) || p<0 || p>1) throw new IOException("Invalid probability. Check background and membership counts.");
                    testsHere.add(new Test(term.getKey(),size,hits,String.join(react ? "/" : ";",overlap),p));
                }
                if (react) testsHere.sort(Comparator.comparing(Test::term));
                testsHere.sort(Comparator.comparingDouble(Test::p));
                int n = testsHere.size();
                if (n==0) warnings.add("No mapped pathways of size 10 to 500 for " + group.getKey() + ". Check annotations.");
                if (draws==0) warnings.add("No mapped query genes for " + group.getKey() + ". Check the identifier system.");
                long high = testsHere.stream().filter(t -> t.p()>=0.05).count();
                // DOSE catches qvalue errors including single-observation density fits.
                double pi0 = react && n>1 && high>0 ? Math.min(1,(high/(double)n)/.95) : Double.NaN;
                if (react && n>0 && Double.isNaN(pi0))
                    warnings.add("Undefined q-values for " + group.getKey() + ". Check the P distribution. Only P filters applied.");
                audit.printRecord(group.getKey(),group.getValue().size(),draws,n,finite(pi0));
                double[] q = new double[n];
                double running=1;
                for (int j=n-1;j>=0;j--) {
                    running=Math.min(running,testsHere.get(j).p()*n/(j+1));
                    q[j]=pi0*running;
                }
                for (int i=0; i<n; i++) {
                    Test t=testsHere.get(i);
                    double adjusted = Math.min(1,t.p()*n);
                    double corrected = family.equals("dysplasia") ? Math.min(1,adjusted*queries.size()) : adjusted;
                    double fold = t.size()==0 || draws==0 ? Double.NaN : ((double)t.hits()/t.size())*N/draws;
                    boolean significant = corrected<=.05 && (Double.isNaN(q[i]) || q[i]<=.05);
                    result.printRecord(group.getKey(),t.term(),t.hits(),draws,t.size(),N,t.genes(),t.p(),
                            adjusted,corrected,finite(q[i]),finite(fold),significant);
                    tests++;
                }
            }
        }
        if (missed>0) warnings.add("Check " + missed + " query IDs in unmatched.tsv before interpreting enrichment.");
        meta.put("tests",tests);
        meta.put("outside_effective_background",missed);
    }

    private static String finite(double value) {
        return Double.isNaN(value) ? "NA" : Double.toString(value);
    }
}
