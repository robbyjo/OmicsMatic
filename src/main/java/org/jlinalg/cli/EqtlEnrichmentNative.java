/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Normal;

/** Public statistical benchmark for prepared human eQTL and annotation tables. */
final class EqtlEnrichmentNative {
    private EqtlEnrichmentNative() { }

    static final String HELP = """
        eqtl-enrichment prepare --eqtls FILE --background BED4 --partition BED4 --tss BED6
            --predictions-manifest TSV --out NEW [--pip 0.5] [--distances 10,100,250,1000]
        eqtl-enrichment benchmark --variants BED8 --background BED4 --predictions BED6
            --map TSV --method NAME --out NEW [--threshold 0] [--thresholds FILE]
            [--steps 20] [--binary false] [--distances 10,100,250,1000] [--alpha 0.05]
        eqtl-enrichment metrics --counts TSV --out NEW [--alpha 0.05]
        Counts columns: id, x1, n1, x2, n2, q_overlap, q_link, q_total, family_size.
        Map columns: tissue, biosample. Prediction manifest: biosample, path, score_column, invert.
        Tab-delimit input fields. Files ending in .gz are read as gzip.
        """;
    static final List<String> METRICS = List.of("enrichment","CI_enr_low","CI_enr_high","SE_log_enr",
            "p_enr","p_adjust_enr","recall.total","recall.linking","correctGene.ifOverlap");
    static final List<String> COUNTS = List.of("id","x1","n1","x2","n2","q_overlap","q_link","q_total","family_size");

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            Set<String> allowed = switch(args[0]) {
                case "metrics" -> Set.of("counts","out","alpha");
                case "prepare" -> Set.of("eqtls","background","partition","tss","predictions-manifest","out","pip","distances","chrom-sizes");
                case "benchmark" -> Set.of("variants","background","predictions","map","method","out","threshold",
                        "thresholds","steps","binary","distances","alpha");
                default -> throw new IllegalArgumentException("Unknown operation");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            FollowupSupport.transaction(options,"eqtl-enrichment "+args[0],(dir,manifest)->{
                var hashes = new TreeMap<String,String>();
                for (String key : List.of("variants","eqtls","background","partition","tss","predictions-manifest",
                        "predictions","map","thresholds","counts","chrom-sizes")) {
                    if (options.containsKey(key)) hashes.put(key, FollowupSupport.hash(input(options,key)));
                }
                manifest.put("input_sha256",hashes);
                manifest.put("source_commit","b04a2a1aaf4c5a2a811347289981e217579d239b");
                switch (args[0]) {
                    case "metrics" -> metrics(options,dir);
                    case "prepare" -> EqtlEnrichmentPrepare.run(options,dir,manifest);
                    default -> new EqtlEnrichmentBenchmark(options).run(dir,manifest);
                }
            });
            out.println("Completed "+args[0]+" in "+options.get("out")); return 0;
        } catch (NoSuchFileException e) {
            err.println("WARNING: Analysis skipped. Required input is unavailable: "+e.getFile()
                    +". Restore the specified file and rerun with a new output directory."); return 3;
        } catch (Exception e) {
            err.println("ERROR: "+e.getMessage()+". Check the input table, options and output path, then rerun."); return 2;
        }
    }

    static Path input(Map<String,String> opts,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,key));
        if (!Files.exists(p)) throw new NoSuchFileException(p.toString());
        if (!Files.isRegularFile(p)) throw new IOException("Expected a file for --"+key+": "+p);
        return p;
    }

    static List<Integer> bins(Map<String,String> options) {
        List<Integer> bins=new ArrayList<>();
        int previous=0;
        for (String s:options.getOrDefault("distances","10,100,250,1000").split(",",-1)) {
            int b=Integer.parseInt(s);
            if(b<=previous || b>=30000) throw new IllegalArgumentException("Distance bounds must increase from 0 to below 30000 kb");
            previous=b; bins.add(b);
        }
        bins.add(30000);
        return bins;
    }

    static double z(Map<String,String> options) {
        double alpha=FollowupSupport.number(options,"alpha",0.05);
        if(alpha<=0 || alpha>=1) throw new IllegalArgumentException("--alpha must be between 0 and 1");
        return Normal.quantile(alpha/2,0,1,false,false);
    }

    static String[] fields(String line) {return line.split("\t",-1);}
    static Map<String,Integer> header(String line,String... required) {
        if(line==null) throw new IllegalArgumentException("Missing TSV header");
        Map<String,Integer> index=new HashMap<>();
        String[] cols=fields(line.replaceFirst("^#+",""));
        for(int i=0;i<cols.length;i++) if(index.put(cols[i],i)!=null) throw new IllegalArgumentException("Duplicate column "+cols[i]);
        for(String name:required) if(!index.containsKey(name)) throw new IllegalArgumentException("Missing column "+name);
        return index;
    }
    static String col(String[] row,Map<String,Integer> h,String name) {
        int i=h.get(name);
        if(i>=row.length || row[i].isEmpty()) throw new IllegalArgumentException("Missing value for "+name);
        return row[i];
    }

    private static double count(String s,String label) {
        if(s.equals("NA") || s.isEmpty()) return Double.NaN;
        long n=Long.parseLong(s);
        if(n<0 || n>9_007_199_254_740_991L) throw new IllegalArgumentException("Invalid "+label+" count: "+s);
        return n;
    }

    private static void metrics(Map<String,String> opts,Path dest) throws IOException {
        double z=z(opts);
        try (var in=FollowupSupport.textReader(input(opts,"counts")); var out=Files.newBufferedWriter(dest.resolve("metrics.tsv"))) {
            var h=header(in.readLine(),COUNTS.toArray(String[]::new));
            List<String> names=new ArrayList<>(COUNTS); names.addAll(METRICS);
            out.write(String.join("\t",names)+"\n");
            String line; Set<String> ids=new HashSet<>();
            while((line=in.readLine())!=null) {
                var row=fields(line); String id=col(row,h,"id");
                if(!ids.add(id)) throw new IllegalArgumentException("Duplicate counts id "+id);
                List<String> result=new ArrayList<>();
                result.add(id);
                double[] n=new double[8];
                for(int k=1;k<COUNTS.size();k++) {
                    String key=COUNTS.get(k);
                    if(h.get(key)>=row.length) throw new IllegalArgumentException("Missing field "+key+" for "+id);
                    String s=row[h.get(key)]; n[k-1]=count(s,key); result.add(s);
                }
                if(!(n[7]>=1) || n[2]>n[3] || n[5]>n[4] || n[4]>n[6])
                    throw new IllegalArgumentException("Inconsistent counts or family_size for "+id);
                var m=GwasE2gMetrics.enrichment(n[0],n[1],n[2],n[3],z);
                result.addAll(List.of(num(m.ratio()),num(m.low()),num(m.high()),num(m.se()),num(m.p()),
                        num(Math.min(1,m.p()*n[7])),num(n[4]/n[6]),num(n[5]/n[6]),num(n[5]/n[4])));
                out.write(String.join("\t",result)+"\n");
            }
            if(ids.isEmpty()) throw new IllegalArgumentException("No counts rows");
        }
    }
    private static final MathContext R_DIGITS = new MathContext(15,RoundingMode.HALF_EVEN);

    static BigDecimal serializedScore(double value) {
        // R formats the represented binary value; a shortest decimal string can land exactly on a false tie.
        return new BigDecimal(value,R_DIGITS);
    }

    static String num(double value) {return GwasE2gMetrics.number(value);}
}
