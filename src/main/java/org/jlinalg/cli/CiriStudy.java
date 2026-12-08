/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Robust expressions and exclusive intersections as reported in P183 Figure S3. */
final class CiriStudy {
    private CiriStudy() {}
    static final String HELP = """
        ciri cohort-overlap (--samples TSV --detections TSV | --intersections TSV) --out NEW
          Sample manifest: sample,cohort (one assayed library per sample, including negatives).
          Positive detections: sample,circ_id (locus identifiers are used exactly as supplied).
          --prevalence 0.2 --prevalence-rule ge|gt chooses inclusive or strict prevalence.
          Published intersections: one 0/1 column per cohort plus count, one row per exclusive
          pattern. Optional --cohorts A,B reports the union and recurrence in a named subset.
          Outputs intersections.tsv, cohort-totals.tsv, recurrence.tsv and summary.tsv.
        """;
    private static final Set<String> KEYS=Set.of("samples","detections","intersections","prevalence","prevalence-rule","cohorts","out");
    static int run(String op,String[] rest,PrintStream out,PrintStream err) {
        if (rest.length==1 && rest[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            if (!op.equals("cohort-overlap")) throw new IllegalArgumentException("Unknown CIRI study operation " + op);
            var options=FollowupSupport.options(rest,KEYS);
            return VariantScoreAnalysis.execute("CIRI",op,options,out,err,(dir,manifest,warnings)->analyze(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()); return 2;
        }
    }
    /** Retain explicit header order and reject missing fields before counting. */
    private static final class Table implements AutoCloseable {
        final BufferedReader in;
        final List<String> header;
        final Path path;
        int line=1;
        Table(Path p) throws IOException {
            path=p; in=FollowupSupport.textReader(p);
            try {
                String h=in.readLine();
                if (h==null) throw new IOException("Empty input: "+p);
                header=List.of(h.split("\t",-1));
                if (header.contains("") || new HashSet<>(header).size()!=header.size()) throw new IOException("Invalid or duplicate column in "+p);
            } catch (IOException ex) { in.close(); throw ex; }
        }
        int col(String name) throws IOException {
            int i=header.indexOf(name); if (i<0) throw new IOException("Missing column "+name+" in "+path); return i;
        }
        String[] next() throws IOException {
            String s;
            while ((s=in.readLine())!=null) {
                line++; if (s.isBlank()) continue;
                String[] r=s.split("\t",-1);
                if (r.length!=header.size()) throw new IOException("Unexpected field count in "+path+" at line "+line);
                return r;
            }
            return null;
        }
        public void close() throws IOException { in.close(); }
    }
    private record Totals(List<String> cohorts,Map<String,Integer> samples,Map<Set<String>,Long> patterns) {}
    private static void add(Map<Set<String>,Long> m,Set<String> key,long n) { m.merge(Set.copyOf(key),n,Math::addExact); }
    private static String id(String s) throws IOException {
        if (s.isBlank() || s.equals(".") || s.equals("NA")) throw new IOException("Missing sample, cohort or circRNA identifier.");
        return s;
    }
    private static Totals fromSamples(Path samples,Path detections,BigDecimal pct,boolean strict) throws IOException {
        var sampleCohort=new HashMap<String,String>();
        var sizes=new LinkedHashMap<String,Integer>();
        try (var t=new Table(samples)) {
            int si=t.col("sample"), ci=t.col("cohort"); String[] r;
            while ((r=t.next())!=null) {
                String s=id(r[si]), c=id(r[ci]);
                if (sampleCohort.putIfAbsent(s,c)!=null) throw new IOException("Duplicate sample in assay manifest: "+s);
                if (c.equals("count")) throw new IOException("Cohort name count is reserved for the intersection input column.");
                sizes.merge(c,1,Math::addExact);
            }
        }
        if (sizes.isEmpty()) throw new IOException("The assay manifest has no sample rows.");
        var observations=new LinkedHashMap<String,Set<String>>();
        try (var t=new Table(detections)) {
            int si=t.col("sample"), li=t.col("circ_id"); String[] r;
            while ((r=t.next())!=null) {
                String s=id(r[si]);
                if (!sampleCohort.containsKey(s)) throw new IOException("Detection is outside the sample manifest: "+s);
                observations.computeIfAbsent(id(r[li]),k->new HashSet<>()).add(s);
            }
        }
        var patterns=new LinkedHashMap<Set<String>,Long>();
        for (var observed: observations.values()) {
            var counts=new HashMap<String,Integer>();
            for (var s:observed) counts.merge(sampleCohort.get(s),1,Math::addExact);
            var members=new HashSet<String>();
            for (var c:counts.entrySet()) {
                int cmp=BigDecimal.valueOf(c.getValue()).compareTo(pct.multiply(BigDecimal.valueOf(sizes.get(c.getKey()))));
                if (strict ? cmp>0 : cmp>=0) members.add(c.getKey());
            }
            if (!members.isEmpty()) add(patterns,members,1);
        }
        return new Totals(List.copyOf(sizes.keySet()),sizes,patterns);
    }
    private static Totals fromIntersections(Path p) throws IOException {
        try (var t=new Table(p)) {
            int ni=t.col("count"); var cohorts=new ArrayList<>(t.header); cohorts.remove(ni);
            if (cohorts.isEmpty()) throw new IOException("At least one cohort column is required.");
            for (String c:cohorts) id(c);
            var patterns=new LinkedHashMap<Set<String>,Long>();
            String[] row;
            while ((row=t.next())!=null) {
                long n=Long.parseLong(row[ni]);
                if(n<0) throw new IOException("Negative exclusive intersection count at line "+t.line);
                var members=new HashSet<String>();
                for (int j=0;j<row.length;j++) if (j!=ni) {
                    if (row[j].equals("1")) members.add(t.header.get(j));
                    else if (!row[j].equals("0")) throw new IOException("Cohort membership must be 0 or 1 at line "+t.line);
                }
                if (members.isEmpty()) throw new IOException("All-zero rows lie outside the expressed union.");
                if (patterns.putIfAbsent(Set.copyOf(members),n)!=null) throw new IOException("Repeated exclusive intersection at line "+t.line);
            }
            return new Totals(cohorts,Map.of(),patterns);
        }
    }

    private static void analyze(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Totals t;
        if (opts.containsKey("intersections")) {
            for (String key:List.of("samples","detections","prevalence","prevalence-rule"))
                if (opts.containsKey(key)) throw new IOException("Cannot use --"+key+" with already counted intersections.");
            t=fromIntersections(ExpansionHunterCli.input(opts,"intersections",manifest));
            warnings.add("Published exclusive counts are supplied. Sample prevalence and raw read evidence cannot be retested from these counts.");
        } else {
            BigDecimal p=new BigDecimal(opts.getOrDefault("prevalence","0.2"));
            if (p.signum()<=0 || p.compareTo(BigDecimal.ONE)>0) throw new IOException("Prevalence must be in (0,1].");
            String rule=opts.getOrDefault("prevalence-rule","ge");
            if (!Set.of("ge","gt").contains(rule)) throw new IOException("--prevalence-rule expects ge or gt.");
            t=fromSamples(ExpansionHunterCli.input(opts,"samples",manifest),ExpansionHunterCli.input(opts,"detections",manifest),p,rule.equals("gt"));
            manifest.put("prevalence",p.toPlainString()); manifest.put("prevalence_rule",rule);
            warnings.add("Supply positive loci passing your assay-specific detection criteria and all assayed libraries. Duplicate locus/sample rows count once.");
        }
        List<String> selected=opts.containsKey("cohorts")?List.of(opts.get("cohorts").split(",",-1)):t.cohorts;
        if (!t.cohorts.containsAll(selected) || new HashSet<>(selected).size()!=selected.size())
            throw new IOException("Unknown or repeated cohort in --cohorts.");
        var marginal=new HashMap<String,Long>(); long[] all=new long[t.cohorts.size()+1], subset=new long[selected.size()+1];
        try (var writer=Files.newBufferedWriter(dir.resolve("intersections.tsv"))) {
            writer.write(String.join("\t",t.cohorts)+"\tcount\n");
            for (var entry:t.patterns.entrySet()) {
                Set<String> group=entry.getKey();long n=entry.getValue();
                int k=0;
                for(String c:selected) if(group.contains(c)) k++;
                all[group.size()]=Math.addExact(all[group.size()],n);
                subset[k]=Math.addExact(subset[k],n);
                for (String c:t.cohorts) {
                    boolean inside=group.contains(c);
                    writer.write(inside?"1\t":"0\t");
                    if (inside) marginal.merge(c,n,Math::addExact);
                }
                writer.write(n+"\n");
            }
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("cohort-totals.tsv"))) {
            writer.write("cohort\tassayed_samples\tloci\n");
            for (String c:t.cohorts) writer.write(c+"\t"+(t.samples.containsKey(c)?t.samples.get(c):"NA")+"\t"+marginal.getOrDefault(c,0L)+"\n");
        }
        try (var recurrence=Files.newBufferedWriter(dir.resolve("recurrence.tsv"));
             var summary=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            recurrence.write("scope\tcohort_count\tloci\n");
            summary.write("scope\tcohorts\tunion_loci\tat_least_two_loci\n");
            report("all",t.cohorts,all,recurrence,summary);
            report("selected",selected,subset,recurrence,summary);
        }
    }
    private static void report(String scope,List<String> cohorts,long[] counts,BufferedWriter recurrence,BufferedWriter summary) throws IOException {
        long union=0;
        for (int i=1;i<counts.length;i++) {
            union=Math.addExact(union,counts[i]);
            recurrence.write(scope+"\t"+i+"\t"+counts[i]+"\n");
        }
        summary.write(scope+"\t"+String.join(",",cohorts)+"\t"+union+"\t"+(union-counts[1])+"\n");
    }
}
