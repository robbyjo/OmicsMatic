/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import org.jlinalg.cli.StarJunctionRuns.Row;

/** Prepare a cohort junction database for a separate, explicit STAR second pass. */
final class StarJunctions {
    private StarJunctions() {}
    static final Set<String> OPTIONS=Set.of("samples","dictionary","profile","support","scope","min-reads",
            "min-samples","annotation","motif","min-overhang","target-contigs","max-records-in-ram");

    static int run(Map<String,String> o,PrintStream out,PrintStream err) {
        return VariantScoreAnalysis.execute("star-tools","junctions",o,out,err,
                (dir,manifest,warnings)->collect(o,dir,manifest,warnings));
    }

    private static String choice(String key,String value,String... values) {
        if (!Arrays.asList(values).contains(value))
            throw new IllegalArgumentException("Choose --"+key+" "+String.join("|",values));
        return value;
    }

    private record Policy(String profile,String support,String scope,int reads,int samples,
                          String annotation,String motif,int overhang) {
        static Policy parse(Map<String,String> o) {
            String profile=choice("profile",required(o,"profile"),"interval","mhc-hammer","custom");
            for (String key:o.keySet()) {
                boolean ok=switch (key) {
                    case "method","out","samples","dictionary","profile","max-records-in-ram" -> true;
                    case "target-contigs" -> profile.equals("mhc-hammer");
                    default -> OPTIONS.contains(key) && profile.equals("custom");
                };
                if (!ok) throw new IllegalArgumentException("--"+key+" does not apply to junctions --profile "+profile);
            }
            if (!profile.equals("custom"))
                return new Policy(profile,"unique","per-sample",profile.equals("interval")?3:2,1,"novel","canonical",0);
            required(o,"min-reads");
            return new Policy(profile,choice("support",required(o,"support"),"unique","total"),
                    choice("scope",required(o,"scope"),"per-sample","pooled"),
                    integer(o,"min-reads",1,1,Integer.MAX_VALUE),integer(o,"min-samples",1,1,Integer.MAX_VALUE),
                    choice("annotation",o.getOrDefault("annotation","any"),"any","novel","annotated"),
                    choice("motif",o.getOrDefault("motif","any"),"any","canonical","noncanonical"),
                    integer(o,"min-overhang",0,0,Integer.MAX_VALUE));
        }

        void measure(Row r) {
            long count=support.equals("unique")?r.unique:Math.addExact(r.unique,r.multi);
            if (count>0 && r.overhang>=overhang) {
                r.eligible=count;
                r.supporting=1;
                if (count>=reads) r.qualifying=1;
            }
        }

        String reason(Row r) {
            if (!annotation.equals("any") && (r.annotated==1)!=annotation.equals("annotated")) return "annotation";
            if (!motif.equals("any") && (r.motif>0)!=motif.equals("canonical")) return "motif";
            if (r.overhang<overhang) return "overhang";
            if (scope.equals("pooled")) {
                if (r.eligible<reads) return "pooled_support";
                if (r.supporting<samples) return "sample_count";
            } else {
                if (r.qualifying==0) return "per_sample_support";
                if (r.qualifying<samples) return "sample_count";
            }
            return "pass";
        }
    }

    private static Path local(Path path) throws IOException {
        Path actual=path.toRealPath();
        if (!Files.isRegularFile(actual) || !Files.isReadable(actual))
            throw new IOException("Expected readable local file "+path);
        return actual;
    }

    private static BufferedReader reader(Path path) throws IOException {
        InputStream raw=Files.newInputStream(path);
        try {
            String name=path.getFileName().toString().toLowerCase(Locale.ROOT);
            InputStream in=name.endsWith(".gz")||name.endsWith(".bgz")||name.endsWith(".bgzf")
                    ?new GZIPInputStream(raw,65536):raw;
            return new BufferedReader(new InputStreamReader(in,StandardCharsets.UTF_8.newDecoder()));
        } catch (IOException e) { raw.close(); throw e; }
    }

    private static long value(String s,long min,long max,String field) throws IOException {
        if (s.isEmpty() || s.length()>1 && s.charAt(0)=='0')
            throw new IOException("Expected plain decimal "+field+", got '"+s+"'");
        long result=0;
        for (int i=0;i<s.length();i++) {
            int d=s.charAt(i)-'0';
            if (d<0 || d>9 || result>max/10 || result==max/10 && d>max%10)
                throw new IOException("Invalid "+field+" '"+s+"', expected "+min+".."+max);
            result=result*10+d;
        }
        if (result<min) throw new IOException("Invalid "+field+" '"+s+"', minimum "+min);
        return result;
    }

    private record Contig(int rank,int length) {}
    private static boolean token(String name) {
        return !name.isBlank() && name.codePoints().noneMatch(c->Character.isWhitespace(c)||Character.isISOControl(c));
    }

    private static Map<String,Contig> dictionary(Path path) throws IOException {
        var map=new LinkedHashMap<String,Contig>();
        try (var in=reader(path)) {
            String line;
            while ((line=in.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=2 || !token(f[0]) || f[0].startsWith("#") || map.containsKey(f[0]))
                    throw new IOException("Use distinct contig names and lengths from chrNameLength.txt at row "+(map.size()+1));
                map.put(f[0],new Contig(map.size(),(int)value(f[1],1,Integer.MAX_VALUE,"contig length")));
            }
        }
        if (map.isEmpty()) throw new IOException("Empty reference dictionary "+path);
        return map;
    }

    private static Set<String> target(Path file) throws IOException {
        var names=new HashSet<String>();
        try (var in=reader(file)) {
            String name;
            while ((name=in.readLine())!=null)
                if (!token(name) || !names.add(name))
                    throw new IOException("Expected distinct names, one per line in "+file);
        }
        if (names.isEmpty()) throw new IOException("Empty target contig list "+file);
        return names;
    }

    private static Row parse(String line,int sample,Map<String,Contig> dict) throws IOException {
        String[] f=line.split("\t",-1);
        if (f.length!=9) throw new IOException("Expected nine tab-separated STAR SJ.out.tab fields");
        Contig c=dict.get(f[0]);
        if (c==null) throw new IOException("Contig "+f[0]+" is absent from the reference dictionary");
        int start=(int)value(f[1],1,c.length,"intron start");
        int end=(int)value(f[2],start,c.length,"intron end");
        return new Row(c.rank,start,end,(int)value(f[3],0,2,"strand"),(int)value(f[4],0,6,"motif"),
                (int)value(f[5],0,1,"annotation"),sample,value(f[6],0,0xffffffffL,"unique count"),
                value(f[7],0,0xffffffffL,"multimapping count"),(int)value(f[8],0,Integer.MAX_VALUE,"overhang"));
    }

    private record Library(String id,Path path) {}
    private static List<Library> libraries(Path list) throws IOException {
        var libraries=new ArrayList<Library>();
        var ids=new HashSet<String>();
        var files=new HashSet<Object>();
        try (var in=reader(list)) {
            if (!"sample_id\tpath".equals(in.readLine()))
                throw new IOException("Supply a TSV with header sample_id and path");
            String line;
            while ((line=in.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=2 || !token(f[0]) || !ids.add(f[0]) || f[1].isBlank())
                    throw new IOException("Invalid or repeated sample at list line "+(libraries.size()+2));
                Path file=local(list.resolveSibling(f[1]));
                Object identity=Files.readAttributes(file,BasicFileAttributes.class).fileKey();
                if (!files.add(identity==null?file:identity))
                    throw new IOException("Repeated input file "+file+". Supply one distinct table per sample");
                libraries.add(new Library(f[0],file));
            }
        }
        if (libraries.isEmpty()) throw new IOException("List at least one first-pass junction table");
        return libraries;
    }

    private static final class Metrics {
        long observations, junctions, accepted, selected, empty;
    }

    private static void collect(Map<String,String> o,Path dir,Map<String,Object> info,
                                List<String> warnings) throws Exception {
        Policy policy=Policy.parse(o);
        int limit=integer(o,"max-records-in-ram",250000,1,5000000);
        Path list=local(Path.of(required(o,"samples")));
        Path dictionary=local(Path.of(required(o,"dictionary")));
        Path subset=o.containsKey("target-contigs")?local(Path.of(required(o,"target-contigs"))):null;
        var hashes=new LinkedHashMap<Path,String>();
        for (Path path:List.of(list,dictionary)) hashes.put(path,hash(path));
        if (subset!=null) hashes.put(subset,hash(subset));
        var dict=dictionary(dictionary);
        var names=List.copyOf(dict.keySet());
        Set<String> target=subset==null?dict.keySet():target(subset);
        if (Collections.disjoint(target,dict.keySet()))
            throw new IOException("No target contigs match the dictionary. Check contig naming and assembly");
        var libraries=libraries(list);
        if (policy.samples>libraries.size()) throw new IOException("--min-samples exceeds the number of samples");
        var numeric=new StarJunctionRuns(dir,limit,names,false);
        var lexical=new StarJunctionRuns(dir,limit,names,true);
        var metrics=new Metrics();
        info.put("engine","native-java");
        info.put("input_sha256",Map.of("samples",hashes.get(list),"dictionary",hashes.get(dictionary)));
        if (subset!=null) info.put("target_contigs_sha256",hashes.get(subset));
        info.put("selection",Map.of("support",policy.support,"scope",policy.scope,"min_reads",policy.reads,
                "min_samples",policy.samples,"motif",policy.motif,"annotation",policy.annotation,
                "min_overhang",policy.overhang));
        try (var log=output(dir,"inputs.tsv","input","sample_id","path","sha256","observations",
                "unique_reads","multimapping_reads","rows_meeting_read_and_overhang_thresholds")) {
            int index=0;
            for (Library input:libraries) {
                index++;
                long n=0,unique=0,multi=0,qualified=0;
                String sha=hash(input.path);
                hashes.put(input.path,sha);
                try (var in=reader(input.path)) {
                    String line;
                    while ((line=in.readLine())!=null) {
                        if (Thread.currentThread().isInterrupted()) throw new InterruptedException();
                        n++;
                        Row r=parse(line,index,dict);
                        policy.measure(r);
                        unique=Math.addExact(unique,r.unique);
                        multi=Math.addExact(multi,r.multi);
                        qualified+=r.qualifying;
                        numeric.add(r);
                    }
                } catch (IOException e) {
                    throw new IOException("Sample "+input.id+", row "+n+": "+e.getMessage(),e);
                }
                if (n==0) metrics.empty++;
                metrics.observations=Math.addExact(metrics.observations,n);
                log.printRecord(index,input.id,input.path,sha,n,unique,multi,qualified);
            }
        }
        try (var audit=output(dir,"results.tsv","contig","start","end","strand","motif","annotated",
                     "unique_reads","multimapping_reads","max_overhang","observed_samples","eligible_reads",
                     "supporting_samples","qualifying_samples","cohort_pass","selected","reason");
             var four=Files.newBufferedWriter(dir.resolve("junctions.tab"))) {
            numeric.finish(r->{
                String name=names.get(r.contig);
                metrics.junctions++;
                String reason=policy.reason(r);
                boolean accepted=reason.equals("pass");
                if (accepted) {
                    metrics.accepted++;
                    if (!policy.profile.equals("custom")) lexical.add(r);
                }
                boolean selected=accepted && target.contains(name);
                if (selected) {
                    metrics.selected++;
                    four.write(r.four(names));
                    four.write('\n');
                }
                audit.printRecord(name,r.start,r.end,r.strand,r.motif,r.annotated,r.unique,r.multi,
                        r.overhang,r.observed,r.eligible,r.supporting,r.qualifying,accepted,selected,
                        accepted&&!selected?"target_contig":reason);
            });
        }
        if (!policy.profile.equals("custom")) {
            String file=policy.profile.equals("interval")?"SJ.filtered.tab":"all_splice_sites.tab";
            try (var full=Files.newBufferedWriter(dir.resolve(file));
                 var filtered=subset==null?null:Files.newBufferedWriter(dir.resolve("target.splice.tab"))) {
                lexical.finish(r->{
                    String s=r.six(names)+"\n";
                    full.write(s);
                    if (filtered!=null && target.contains(names.get(r.contig))) filtered.write(s);
                });
            }
        }
        for (var item:hashes.entrySet())
            if (!item.getValue().equals(hash(item.getKey())))
                throw new IOException("Input changed while selecting junctions: "+item.getKey());
        if (policy.profile.equals("mhc-hammer") && subset==null)
            warnings.add("Cohort only. Supply --target-contigs for the patient's reference before patient-specific alignment.");
        if (metrics.empty>0) warnings.add(metrics.empty+" empty first-pass tables. Check inputs.tsv and STAR mapping logs.");
        if (metrics.selected==0)
            warnings.add("No junctions selected. Skip insertion. Check the reference, sample coverage and selection thresholds.");
        if (metrics.selected>20000000)
            warnings.add("Over 20 million junctions. Do not use this list with the current align adapter. Review cohort and filtering.");
        info.put("sample_count",libraries.size());
        info.put("input_rows",metrics.observations);
        info.put("distinct_junctions",metrics.junctions);
        info.put("cohort_junctions",metrics.accepted);
        info.put("selected_junctions",metrics.selected);
        info.put("sort_runs",numeric.spills()+lexical.spills());
    }
}
