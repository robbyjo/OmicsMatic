/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Pair-level comparison of KIN reports, including author-provided subsets. */
final class KinComparison {
    private KinComparison() { }
    private static final List<String> COLUMNS=List.of("Relatedness","Second Guess","Log Likelihood Ratio","Within Degree Second Guess",
            "Within Degree Log Likelihood Ratio","k0","k1","k2","IBD Length","IBD Number");
    private static final Set<String> NUMERIC=Set.of("Log Likelihood Ratio","Within Degree Log Likelihood Ratio","k0","k1","k2","IBD Length","IBD Number");
    private static final Set<String> MISSING=Set.of("","na","n/a","nan","–","—","-");
    private static final CSVFormat TSV=CSVFormat.DEFAULT.builder().setDelimiter('\t').setRecordSeparator("\n").get();
    private record Pair(String first,String second) { }
    private record Entry(String original,Map<String,String> values) { }
    private record Table(LinkedHashMap<Pair,Entry> rows,Set<String> fields) { }
    private record ClassPair(String left,String right) { }
    private static boolean missing(String value) { return MISSING.contains(value.strip().toLowerCase(Locale.ROOT)); }
    private static String header(String s) {
        return s.replace("\uFEFF","").strip().toLowerCase(Locale.ROOT).replaceAll("[ _-]+","");
    }
    private static String name(String h) {
        String canon=header(h);
        return switch(canon) {
            case "pair","pairid" -> "Pair";
            case "id1","sample1" -> "ID1";
            case "id2","sample2" -> "ID2";
            case "loglikratio" -> "Log Likelihood Ratio";
            case "withindegreeloglikratio","withindegll" -> "Within Degree Log Likelihood Ratio";
            case "withindegsecondguess" -> "Within Degree Second Guess";
            default -> COLUMNS.stream().filter(s -> header(s).equals(canon)).findFirst().orElse(null);
        };
    }

    private static Pair ordered(String left,String right) throws IOException {
        if (left.isBlank() || right.isBlank() || left.equals(right)) throw new IOException("Invalid sample pair "+left+" / "+right);
        return left.compareTo(right)<=0 ? new Pair(left,right) : new Pair(right,left);
    }

    private static Table load(Path file) throws IOException {
        try (var reader=FollowupSupport.textReader(file)) {
            String first=reader.readLine();
            if (first==null) throw new IOException("Empty report: "+file);
            CSVFormat format=first.indexOf('\t')>=0 ? TSV : CSVFormat.DEFAULT;
            List<String> names;
            try (var header=format.parse(new StringReader(first))) { names=header.iterator().next().toList(); }
            var indices=new LinkedHashMap<String,Integer>();
            for (int i=0;i<names.size();i++) {
                String recognized=name(names.get(i));
                if (recognized!=null && indices.putIfAbsent(recognized,i)!=null)
                    throw new IOException("Duplicate "+recognized+" column in "+file);
            }
            boolean explicit=indices.containsKey("ID1") && indices.containsKey("ID2");
            if (indices.containsKey("ID1")!=indices.containsKey("ID2") || (!explicit && !indices.containsKey("Pair"))
                    || !indices.containsKey("Relatedness")) throw new IOException("Require Pair (or ID1 and ID2) and Relatedness in "+file);
            var rows=new LinkedHashMap<Pair,Entry>();
            try (var csv=format.parse(reader)) {
                for (CSVRecord r:csv) {
                    if (r.size()!=names.size()) throw new IOException("Wrong number of columns in "+file+" row "+(r.getRecordNumber()+1));
                    String pair=indices.containsKey("Pair") ? r.get(indices.get("Pair")).strip() : "";
                    Pair key=null;
                    if (explicit) {
                        String left=r.get(indices.get("ID1")).strip(),right=r.get(indices.get("ID2")).strip();
                        key=ordered(left,right);
                        if (pair.isEmpty()) pair=left+"_._"+right;
                    }
                    int sep=pair.indexOf("_._");
                    if (sep>=0) {
                        if (pair.indexOf("_._",sep+3)>=0) throw new IOException("Ambiguous KIN pair "+pair);
                        var encoded=ordered(pair.substring(0,sep),pair.substring(sep+3));
                        if (key!=null && !key.equals(encoded)) throw new IOException("Pair and ID1/ID2 disagree for "+pair);
                        key=encoded;
                    }
                    if (pair.isBlank()) throw new IOException("Missing pair in "+file);
                    if (key==null) key=new Pair(pair,"");
                    Map<String,String> values=new HashMap<>();
                    for (String field:COLUMNS) {
                        if (!indices.containsKey(field)) continue;
                        String value=r.get(indices.get(field));
                        if (NUMERIC.contains(field) && !missing(value)) number(value,field,pair);
                        values.put(field,value);
                    }
                    if (rows.putIfAbsent(key,new Entry(pair,values))!=null) throw new IOException("Duplicate or reversed duplicate pair in "+file+": "+pair);
                }
            }
            return new Table(rows,indices.keySet());
        } catch (UncheckedIOException e) { throw e.getCause(); }
    }

    private static void write(Writer writer,Object... fields) throws IOException {
        KinSummary.record(writer,'\t',Arrays.stream(fields).map(String::valueOf).toList());
    }

    private static double number(String s,String field,String pair) throws IOException {
        String text=s.strip();
        return switch(text.toLowerCase(Locale.ROOT)) {
            case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf","-infinity" -> Double.NEGATIVE_INFINITY;
            default -> {
                try { yield Double.parseDouble(text); }
                catch(NumberFormatException bad) { throw new IOException("Invalid "+field+" for "+pair+": "+s,bad); }
            }
        };
    }

    private static String degree(String raw) {
        return switch(header(raw)) {
            case "id","identical" -> "identical";
            case "pc","parentchild","sib","siblings","firstdegree","1stdegree" -> "first";
            case "gr","hsib","avu","seconddegree","2nddegree" -> "second";
            case "deg3","thirddegree","3rddegree" -> "third";
            case "un","unrelated","deg4","deg5" -> "unrelated-or-beyond-third";
            default -> "";
        };
    }

    static void run(Path expected,Path observed,Path output,Map<String,Object> manifest) throws IOException {
        String expectedHash=FollowupSupport.hash(expected),observedHash=FollowupSupport.hash(observed);
        Table a=load(expected),b=load(observed);
        var pairs=new LinkedHashSet<>(a.rows.keySet()); pairs.addAll(b.rows.keySet());
        var common=COLUMNS.stream().filter(f -> a.fields.contains(f) && b.fields.contains(f)).toList();
        var confusion=new LinkedHashMap<ClassPair,Long>();
        long matched=0,onlyA=0,onlyB=0,available=0,same=0,knownDegrees=0,sameDegree=0;
        try (var pair=Files.newBufferedWriter(output.resolve("pairs.tsv"));
             var fields=Files.newBufferedWriter(output.resolve("field-differences.tsv"))) {
            write(pair,"expected_pair","observed_pair","presence","expected_relationship","observed_relationship","same_relationship",
                    "expected_degree","observed_degree","same_degree");
            write(fields,"expected_pair","observed_pair","field","expected_value","observed_value","observed_minus_expected");
            for (Pair key:pairs) {
                Entry left=a.rows.get(key),right=b.rows.get(key);
                String first=left==null ? "" : left.values.get("Relatedness"),second=right==null ? "" : right.values.get("Relatedness");
                boolean both=left!=null && right!=null;
                if (both) matched++; else if (left==null) onlyB++; else onlyA++;
                boolean comparable=both && !missing(first) && !missing(second);
                String d1=degree(first),d2=degree(second);
                if (comparable) {
                    available++;
                    if (first.strip().equals(second.strip())) same++;
                    confusion.merge(new ClassPair(first,second),1L,Long::sum);
                }
                boolean degreeOK=comparable && !d1.isEmpty() && !d2.isEmpty();
                if (degreeOK) { knownDegrees++; if (d1.equals(d2)) sameDegree++; }
                write(pair,left==null ? "" : left.original,right==null ? "" : right.original,
                        both ? "both" : left==null ? "observed-only" : "expected-only",first,second,
                        comparable ? Boolean.toString(first.strip().equals(second.strip())) : "",d1,d2,
                        degreeOK ? Boolean.toString(d1.equals(d2)) : "");
                if (!both) continue;
                for (String f:common) {
                    String x=left.values.get(f),y=right.values.get(f);
                    if (x.equals(y)) continue;
                    String delta="";
                    if (NUMERIC.contains(f) && !missing(x) && !missing(y)) {
                        double xd=number(x,f,left.original),yd=number(y,f,right.original);
                        if (xd==yd) continue;
                        if (Double.isFinite(xd) && Double.isFinite(yd)) delta=Double.toString(yd-xd);
                    }
                    write(fields,left.original,right.original,f,x,y,delta);
                }
            }
        }
        try (var writer=Files.newBufferedWriter(output.resolve("relationship-counts.tsv"))) {
            write(writer,"expected_relationship","observed_relationship","pairs");
            for(var e:confusion.entrySet()) write(writer,e.getKey().left,e.getKey().right,e.getValue());
        }
        if (!expectedHash.equals(FollowupSupport.hash(expected)) || !observedHash.equals(FollowupSupport.hash(observed)))
            throw new IOException("A report changed during comparison");
        manifest.put("expected_sha256",expectedHash); manifest.put("observed_sha256",observedHash);
        manifest.put("comparable_columns",common);
        manifest.put("matched_pairs",matched); manifest.put("expected_only",onlyA); manifest.put("observed_only",onlyB);
        manifest.put("both_relationships_available",available); manifest.put("exact_relationship_matches",same);
        manifest.put("both_degrees_recognized",knownDegrees); manifest.put("matching_degree_bins",sameDegree);
        if (matched==0 || available<matched || onlyA+onlyB>0 || knownDegrees<available)
            Files.writeString(output.resolve("WARNINGS.md"),
                    "WARNING. Matched pairs: "+matched+"; expected only: "+onlyA+"; observed only: "+onlyB
                    +". Both relationships available: "+available+"; both degree labels recognized: "+knownDegrees+".\n"
                    +"Review pairs.tsv for sample sets, missing calls, label meanings and eligibility before interpreting concordance. "
                    +"A blank comparison has no evaluable result. KIN groups fourth and fifth degree with unrelated in its final report.\n");
    }
}
