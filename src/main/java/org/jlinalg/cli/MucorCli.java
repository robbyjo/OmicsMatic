/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.Function;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R006. MuCor 1.51 reporting from previously reviewed, feature-mapped human calls. */
final class MucorCli {
    private MucorCli() {}
    private static final String REV="b0afaf108a358995907fe48a7c548113606df16a";
    private static final String[] INPUT={"chr","pos","ref","alt","vf","dp","feature","sample","source"};
    private static final List<String> MATRIX=List.of("feature","chr","pos","ref","alt");
    private static final String HELP="""
            mucor aggregate --input calls.tsv --samples roster.tsv --out NEW [--profile prepared|r006]
            Provide reviewed human mutation calls with chr,pos,ref,alt,vf,dp,feature,sample,source
            and optional effect,fc. Use tab-separated headers. The roster requires one sample column.
            Default prepared retains every row. r006 additionally requires vf >= 0.02 and dp >= 15.
            Supply an eligible cohort and pre-reviewed calls. No calling or clinical classification.
            Recurrence uses the entire roster. Matrix zeros indicate no retained call, not a negative test.
            SKIP3 restore missing files. FAIL2 correct data or options. See docs/literature/mucor.md.""";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.println(HELP); return 0; }
        try {
            if (!args[0].equals("aggregate")) throw new IOException("Select aggregate");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","samples","out","profile"));
            return VariantScoreAnalysis.execute("mucor","aggregate",opts,out,err,
                    (dir,m,w)->aggregate(opts,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See mucor --help.");
            return 2;
        }
    }

    // The source uses different keys for sample recurrence, detail rows and unique positions.
    private record Site(String chr,int pos,String alt) {}
    private record Variant(String feature,Site site,String ref) {}
    private record Call(Variant variant,String sample,String source,double vf,int dp,String effect,String fc) {
        static Call read(CSVRecord row,Set<String> roster) throws IOException {
            String sample=field(row,"sample");
            if (!roster.contains(sample))
                throw new IOException("Sample outside roster at row "+row.getRecordNumber());
            String ref=field(row,"ref"), alt=field(row,"alt");
            if (ref.equals(alt) || ref.equals(".") || alt.equals(".") || ref.contains(",") || alt.contains(","))
                throw new IOException("Use distinct, single reference and alternate alleles at row "+row.getRecordNumber());
            double vf=number(field(row,"vf"),"vf");
            if (vf<0 || vf>1) throw new IOException("Use vf as a fraction from 0 through 1");
            int dp=positive(field(row,"dp"),"dp");
            Site site=new Site(field(row,"chr"),positive(field(row,"pos"),"pos"),alt);
            String feature=row.get("feature").isEmpty()?"NO_FEATURE":field(row,"feature");
            return new Call(new Variant(feature,site,ref),sample,field(row,"source"),vf,dp,
                    annotation(row,"effect"),annotation(row,"fc"));
        }
        private static String annotation(CSVRecord row,String key) {
            return row.isMapped(key) && !row.get(key).isEmpty()?row.get(key):"?";
        }
    }

    private static final class Gene {
        final Set<Integer> positions=new HashSet<>();
        final Map<String,Integer> samples=new HashMap<>();
        int hits;
        double weight;
        void add(Call c) {
            hits++;
            weight+=c.vf;
            positions.add(c.variant.site.pos);
            samples.merge(c.sample,1,Integer::sum);
        }
    }

    private static final class Evidence {
        int hits;
        long depth;
        double weighted;
        void add(Call c) {
            hits++;
            depth+=c.dp;
            weighted+=c.vf*c.dp;
        }
    }

    private static CSVPrinter writer(Path dir,String file) throws IOException {
        return CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve(file+".tsv")));
    }

    private static void aggregate(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warnings)
            throws Exception {
        Pin calls=input(opts,"input"),samples=input(opts,"samples");
        String profile=opts.getOrDefault("profile","prepared");
        if (!Set.of("prepared","r006").contains(profile)) throw new IOException("Use --profile prepared or r006");
        var roster=new HashSet<String>();
        try (var csv=open(samples.path(),"sample")) {
            for (var row:csv) {
                String name=field(row,"sample");
                if (MATRIX.contains(name)) throw new IOException("Sample ID conflicts with a matrix header");
                if (!roster.add(name)) throw new IOException("Duplicate roster sample at row "+row.getRecordNumber());
            }
        }
        if (roster.isEmpty()) throw new IOException("Provide a nonempty roster including samples without calls");
        var genes=new TreeMap<String,Gene>();
        var observed=new TreeSet<String>();
        var recurrence=new HashMap<Site,Set<String>>();
        var references=new HashMap<Site,String>();
        var groups=new LinkedHashMap<Variant,List<Call>>();
        boolean mixed=false;
        int retained=0,rejected=0;
        try (var csv=open(calls.path(),INPUT);
             var excluded=writer(dir,"excluded")) {
            excluded.printRecord("record","below_vf","below_dp");
            for (var row:csv) {
                Call c=Call.read(row,roster);
                if (profile.equals("r006") && (c.vf<.02 || c.dp<15)) {
                    excluded.printRecord(row.getRecordNumber(),c.vf<.02,c.dp<15);
                    rejected++;
                    continue;
                }
                retained++;
                Variant v=c.variant;
                observed.add(c.sample);
                genes.computeIfAbsent(v.feature,k->new Gene()).add(c);
                recurrence.computeIfAbsent(v.site,k->new HashSet<>()).add(c.sample);
                String previous=references.putIfAbsent(v.site,v.ref);
                if (previous!=null && !previous.equals(v.ref)) mixed=true;
                groups.computeIfAbsent(v,k->new ArrayList<>()).add(c);
            }
        }
        samples.check();
        calls.check();
        if (retained==0) throw new IOException("No retained calls. Check the supplied table and profile");
        int repeated=writeTables(dir,genes,groups,observed,recurrence,roster.size());
        warnings.add("Roster fractions include every listed sample. Matrix zeros indicate no retained call. Check assay coverage separately.");
        if (mixed) warnings.add("Multiple reference alleles share chr,pos,alt. MuCor pools their recurrence. Check allele normalization.");
        if (repeated>0) warnings.add(repeated+" repeated sample/variant groups. MuCor counts every row and depth-weights their fractions.");
        if (roster.size()>observed.size()) warnings.add((roster.size()-observed.size())+
                " roster samples have no retained calls and appear only in the denominator.");
        if (profile.equals("r006")) warnings.add("R006 numeric filters excluded "+rejected+
                " rows. Confirm all remaining study review steps independently, including gene evaluability.");
        m.put("profile",profile);
        m.put("mucor_source",REV);
        m.put("input_sha256",calls.sha256());
        m.put("roster_sha256",samples.sha256());
        m.put("roster_samples",roster.size());
        m.put("observed_samples",observed.size());
        m.put("retained_rows",retained);
        m.put("excluded_rows",rejected);
        m.put("feature_count",genes.size());
        m.put("variant_feature_groups",groups.size());
        m.put("recurrence_groups",recurrence.size());
    }

    private static int writeTables(Path dir,SortedMap<String,Gene> genes,Map<Variant,List<Call>> groups,
                                   SortedSet<String> samples,Map<Site,Set<String>> recurrence,int total)
            throws IOException {
        int repeated=0;
        try (var counts=writer(dir,"counts");
             var byFeature=writer(dir,"feature_by_sample");
             var byMutation=writer(dir,"feature_and_mutation_by_sample");
             var byVaf=writer(dir,"feature_and_mutation_by_sample_vaf");
             var details=writer(dir,"variant_details");
             var all=writer(dir,"long_variant_details")) {
            counts.printRecord("FeatureName","Hits","WeightedHits","AverageWeight","UniqueHits","NumSamples");
            byFeature.print("feature");
            byFeature.printRecord(samples);
            for (String name:genes.keySet()) {
                Gene gene=genes.get(name);
                counts.printRecord(name,gene.hits,gene.weight,gene.weight/gene.hits,gene.positions.size(),gene.samples.size());
                byFeature.print(name);
                for (String sample:samples) byFeature.print(gene.samples.getOrDefault(sample,0));
                byFeature.println();
            }
            for (var file:List.of(byMutation,byVaf)) {
                for (String key:MATRIX) file.print(key);
                file.printRecord(samples);
            }
            for (var file:List.of(details,all))
                file.printRecord("chr","pos","ref","alt","vf","dp","feature","effect","fc","count","freq","sample","source");
            var variants=new ArrayList<>(groups.keySet());
            variants.sort(Comparator.comparing(Variant::feature).thenComparingInt(v->v.site.pos)
                    .thenComparing(v->v.site.chr).thenComparing(Variant::ref).thenComparing(v->v.site.alt));
            for (Variant v:variants) {
                Site s=v.site;
                List<Call> calls=groups.get(v);
                int count=recurrence.get(s).size();
                double freq=(double)count/total;
                var evidence=new HashMap<String,Evidence>();
                for (Call c:calls) {
                    all.printRecord(s.chr,s.pos,v.ref,s.alt,c.vf,c.dp,v.feature,c.effect,c.fc,count,freq,c.sample,c.source);
                    evidence.computeIfAbsent(c.sample,k->new Evidence()).add(c);
                }
                details.printRecord(s.chr,s.pos,v.ref,s.alt,join(calls,c->Double.toString(c.vf)),
                        join(calls,c->Integer.toString(c.dp)),v.feature,distinct(calls,Call::effect),
                        distinct(calls,Call::fc),count,freq,join(calls,Call::sample),join(calls,Call::source));
                for (var file:List.of(byMutation,byVaf)) {
                    file.print(v.feature);
                    file.print(s.chr);
                    file.print(s.pos);
                    file.print(v.ref);
                    file.print(s.alt);
                }
                for (String sample:samples) {
                    var e=evidence.get(sample);
                    if (e!=null && e.hits>1) repeated++;
                    byMutation.print(e==null?0:e.hits);
                    byVaf.print(e==null?0.0:e.weighted/e.depth);
                }
                byMutation.println();
                byVaf.println();
            }
        }
        return repeated;
    }

    private static String join(List<Call> calls,Function<Call,String> field) {
        var values=new StringJoiner(", ");
        for (Call c:calls) values.add(field.apply(c));
        return values.toString();
    }

    private static String distinct(List<Call> calls,Function<Call,String> field) {
        var values=new LinkedHashSet<String>();
        for (Call c:calls) values.add(field.apply(c));
        if (values.size()>1) values.remove("?");
        return String.join("/",values);
    }
}
