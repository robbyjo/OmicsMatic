/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Table and assembly operations using the command-line defaults of dRep 2.6.2. */
final class DrepNativeCli {
    private record Assembly(long length, long n50) {}
    private record Choice(String genome, double score) {}

    private static final List<String> PRODUCTS = List.of("Sdb.csv","Wdb.csv","genomeInformation.csv","Cdb.csv");
    private static Set<String> options(String op) {
        var result = new HashSet<>(Set.of("out"));
        result.addAll(switch (op) {
            case "genome-info" -> List.of("genomes");
            case "filter" -> List.of("genome-info","genomes","ignore-genome-quality","min-length","completeness","contamination");
            case "choose" -> List.of("clusters","genome-info","genomes","ignore-genome-quality","completeness-weight",
                "contamination-weight","strain-weight","n50-weight","size-weight");
            case "primary-clusters" -> List.of("pairs","primary-ani","linkage");
            case "secondary-clusters" -> List.of("pairs","secondary-ani","minimum-coverage","linkage","algorithm");
            default -> throw new IllegalArgumentException("Unknown dRep native operation " + op);
        });
        return result;
    }

    static void csv(Writer out, String... fields) throws IOException {
        for (int i=0; i<fields.length; i++) {
            if (i>0) out.write(',');
            String field=fields[i];
            if (field.contains("\"") || field.contains(",") || field.contains("\n") || field.contains("\r")) {
                out.write('"');
                out.write(field.replace("\"","\"\""));
                out.write('"');
            } else out.write(field);
        }
        out.write('\n');
    }

    private static String identifier(String text, String field) {
        if (text.isBlank()) throw new IllegalArgumentException("Blank dRep " + field);
        return text;
    }

    static double numeric(String text) {
        return switch (text.toLowerCase(Locale.ROOT)) {
            case "", "na", "nan", "n/a" -> Double.NaN;
            case "inf", "+inf" -> Double.POSITIVE_INFINITY;
            case "-inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(text);
        };
    }

    private static String numberField(double v) {
        if (Double.isNaN(v)) return "";
        if (v==Double.POSITIVE_INFINITY) return "inf";
        if (v==Double.NEGATIVE_INFINITY) return "-inf";
        return Double.toString(v);
    }

    private static Assembly assembly(Path path) throws IOException {
        var lengths = new ArrayList<Long>();
        long contig=0, total=0;
        boolean seen=false;
        try (BufferedReader reader=FollowupSupport.textReader(path)) {
            for (String line; (line=reader.readLine())!=null;) {
                if (line.startsWith(">")) {
                    if (seen) lengths.add(contig);
                    contig=0;
                    seen=true;
                } else if (seen) {
                    for (int i=0;i<line.length();i++)
                        if (!Character.isWhitespace(line.charAt(i))) contig=Math.addExact(contig,1L);
                } else if (!line.isBlank()) throw new IOException("Expected a FASTA header in " + path);
            }
        }
        if (seen) lengths.add(contig);
        for (long length:lengths) total=Math.addExact(total,length);
        if (total==0) return new Assembly(0,0);
        lengths.sort(Collections.reverseOrder());
        long cumulative=0;
        for (long length:lengths) {
            cumulative+=length;
            if (cumulative>total/2) return new Assembly(total,length);
        }
        throw new IOException("Cannot locate assembly N50 in " + path);
    }

    private static Map<String,Assembly> assemblies(Path list, Path output, Map<Path,String> inputs) throws IOException {
        var result=new LinkedHashMap<String,Assembly>();
        try (var writer=output==null ? Writer.nullWriter() : Files.newBufferedWriter(output)) {
            csv(writer,"location","length","N50","genome");
            for (String item:Files.readAllLines(list)) {
                if (item.isBlank()) continue;
                Path file=list.getParent().resolve(item.strip()).normalize();
                String name=file.getFileName().toString();
                if (result.containsKey(name)) throw new IOException("Genome basenames must be unique: " + name);
                inputs.put(file,FollowupSupport.hash(file));
                Assembly stats=assembly(file);
                result.put(name,stats);
                csv(writer,file.toString(),Long.toString(stats.length),stats.n50==0?"":Long.toString(stats.n50),name);
            }
        }
        if (result.isEmpty()) throw new IOException("The genome list is empty");
        return result;
    }

    private static double metric(DelimitedData table,String[] row,String column,Assembly fallback) {
        if (table.header().contains(column)) return numeric(row[table.column(column)]);
        if (fallback==null) throw new IllegalArgumentException("Missing column " + column + ". Supply --genomes to calculate assembly lengths and N50");
        if (column.equals("length")) return fallback.length;
        return fallback.n50==0 ? Double.NaN : fallback.n50;
    }

    private static Map<String,Object> choose(Map<String,String> opts, Path stage, DelimitedData info,
                                               DelimitedData clusters, Map<String,Assembly> stats) throws IOException {
        int name=info.column("genome"), clusterGenome=clusters.column("genome"), group=clusters.column("secondary_cluster");
        boolean ignore=FollowupSupport.bool(opts,"ignore-genome-quality",false);
        double compW=FollowupSupport.number(opts,"completeness-weight",1), conW=FollowupSupport.number(opts,"contamination-weight",5);
        double strainW=FollowupSupport.number(opts,"strain-weight",1), n50W=FollowupSupport.number(opts,"n50-weight",0.5);
        double sizeW=FollowupSupport.number(opts,"size-weight",0);
        var byName=new LinkedHashMap<String,String[]>();
        for (String[] row:info.rows()) byName.putIfAbsent(identifier(row[name],"genome"),row);
        var winners=new LinkedHashMap<String,Choice>();
        var memberships=new LinkedHashMap<String,String>();
        for (String[] row:clusters.rows()) {
            String genome=identifier(row[clusterGenome],"genome"), cluster=identifier(row[group],"secondary_cluster");
            String prev=memberships.putIfAbsent(genome,cluster);
            if (prev!=null && !prev.equals(cluster)) throw new IOException("Genome belongs to multiple secondary clusters: " + genome);
        }
        int missingScores=0;
        try (var out=Files.newBufferedWriter(stage.resolve("Sdb.csv"))) {
            csv(out,"genome","score");
            for (var entry:memberships.entrySet()) {
                String genome=entry.getKey(), cluster=entry.getValue();
                String[] row=byName.get(genome);
                if (row==null) throw new IOException("No genome information for " + genome);
                double score=0;
                if (!ignore) {
                    double completeness=numeric(row[info.column("completeness")]), contamination=numeric(row[info.column("contamination")]);
                    double strain=info.header().contains("strain_heterogeneity")?numeric(row[info.column("strain_heterogeneity")]):0;
                    score=completeness*compW-contamination*conW + strainW*(contamination*(strain/100));
                }
                score+=Math.log10(metric(info,row,"N50",stats.get(genome)))*n50W;
                score+=Math.log10(metric(info,row,"length",stats.get(genome)))*sizeW;
                csv(out,genome,numberField(score));
                Choice previous=winners.get(cluster);
                if (!winners.containsKey(cluster)) winners.put(cluster,null);
                if (Double.isNaN(score)) missingScores++;
                else if (previous==null || score>previous.score) winners.put(cluster,new Choice(genome,score));
            }
        }
        try (var out=Files.newBufferedWriter(stage.resolve("Wdb.csv"))) {
            csv(out,"genome","cluster","score");
            for (var entry:winners.entrySet()) {
                Choice choice=entry.getValue();
                if (choice==null) throw new IOException("All scores are missing for cluster " + entry.getKey());
                csv(out,choice.genome,entry.getKey(),numberField(choice.score));
            }
        }
        return Map.of("genomes",memberships.size(),"clusters",winners.size(),"missing_scores",missingScores);
    }

    private static Map<String,Object> filter(Map<String,String> opts,Path stage,DelimitedData info,
                                               Map<String,Assembly> stats) throws IOException {
        boolean ignore=FollowupSupport.bool(opts,"ignore-genome-quality",false);
        double minComp=FollowupSupport.number(opts,"completeness",75), maxCon=FollowupSupport.number(opts,"contamination",25);
        long minLength=Long.parseLong(opts.getOrDefault("min-length","50000"));
        int name=info.column("genome");
        int comp=ignore?-1:info.column("completeness"), con=ignore?-1:info.column("contamination");
        int kept=0, tested=0;
        var seen=new HashSet<String>();
        boolean addLength=!stats.isEmpty() && !info.header().contains("length");
        boolean addN50=!stats.isEmpty() && !info.header().contains("N50");
        List<String> header=new ArrayList<>(info.header());
        if (addLength) header.add("length");
        if (addN50) header.add("N50");
        try (var out=Files.newBufferedWriter(stage.resolve("genomeInformation.csv"))) {
            csv(out,header.toArray(String[]::new));
            for (String[] row:info.rows()) {
                String genome=identifier(row[name],"genome");
                if (!seen.add(genome)) throw new IOException("Duplicate genome in quality filter: "+genome);
                if (!stats.isEmpty() && !stats.containsKey(genome)) continue;
                tested++;
                if (minLength>1) {
                    double length=stats.containsKey(genome)?stats.get(genome).length:metric(info,row,"length",null);
                    if (!(length>=minLength)) continue;
                }
                if (!ignore && ((minComp!=0 && !(numeric(row[comp])>=minComp)) || (maxCon!=0 && !(numeric(row[con])<=maxCon)))) continue;
                if (addLength || addN50) {
                    List<String> fields=new ArrayList<>(Arrays.asList(row));
                    Assembly a=stats.get(genome);
                    if (addLength) fields.add(Long.toString(a.length));
                    if (addN50) fields.add(a.n50==0?"":Long.toString(a.n50));
                    csv(out,fields.toArray(String[]::new));
                } else csv(out,row);
                kept++;
            }
        }
        if (!stats.isEmpty() && !seen.containsAll(stats.keySet())) throw new IOException("The quality table omits a listed genome");
        return Map.of("tested",tested,"passed",kept);
    }

    private static Path input(Map<String,String> opts,String key,Map<Path,String> hashes) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        hashes.put(path,FollowupSupport.hash(path));
        return path;
    }

    private static Map<String,Object> analyze(String op, Map<String,String> opts, Path stage, Map<Path,String> hashes) throws IOException {
        if (op.equals("primary-clusters") || op.equals("secondary-clusters"))
            return DrepClustering.cluster(input(opts,"pairs",hashes),opts,stage,op.equals("primary-clusters"));
        Map<String,Assembly> stats=Map.of();
        if (op.equals("genome-info") || opts.containsKey("genomes")) {
            Path list=input(opts,"genomes",hashes);
            stats=assemblies(list,op.equals("genome-info")?stage.resolve("genomeInformation.csv"):null,hashes);
        }
        if (op.equals("genome-info")) return Map.of("genomes",stats.size());
        DelimitedData info=DelimitedData.read(input(opts,"genome-info",hashes));
        if (op.equals("filter")) return filter(opts,stage,info,stats);
        return choose(opts,stage,info,DelimitedData.read(input(opts,"clusters",hashes)),stats);
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        String op=args[0];
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] code={0};
            FollowupSupport.transaction(opts,"drep-"+op,(stage,manifest)->{
                var hashes=new LinkedHashMap<Path,String>();
                String warning=null;
                try {
                    var summary=analyze(op,opts,stage,hashes);
                    for (var entry:hashes.entrySet())
                        if (!entry.getValue().equals(FollowupSupport.hash(entry.getKey()))) throw new IOException("Input changed during calculation: " + entry.getKey());
                    manifest.put("native_summary",summary);
                    if (summary.get("missing_scores") instanceof Integer count && count>0)
                        warning="Some genome scores were missing. Check the quality and assembly statistics in those rows before interpreting the representatives.";
                    if (op.equals("filter") && summary.get("passed").equals(0))
                        warning="No genomes passed these thresholds. Check the length and percentage units, recorded values and selected cutoffs.";
                } catch (NoSuchFileException missing) {
                    code[0]=3;
                    warning="SKIP3. Missing input " + missing.getMessage()+". Restore the named input and rerun in a new output directory.";
                } catch (IllegalArgumentException | IOException | ArithmeticException invalid) {
                    code[0]=2;
                    warning="FAIL2. "+invalid.getMessage()+". Check the supplied dRep tables, genome paths and options, then rerun in a new output directory.";
                }
                if (code[0]!=0) for (String name:PRODUCTS) Files.deleteIfExists(stage.resolve(name));
                String status=code[0]==0?(warning==null?"completed":"completed-with-warnings"):(code[0]==3?"skipped":"failed");
                if (warning!=null) {
                    Files.writeString(stage.resolve("WARNINGS.md"),"# dRep analysis warnings\n\n"+warning+"\n");
                    err.println(warning);
                }
                manifest.put("input_sha256",hashes);
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
            });
            if (code[0]==0) out.println("Wrote dRep "+op+" results to "+opts.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See drep --help.");
            return 2;
        }
    }

    private DrepNativeCli() {}
}
