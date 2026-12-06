package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Original CRUK-CI targeted sequencing table operations. Coordinates and library IDs remain strings. */
final class AmpliconSeqNative {
    private AmpliconSeqNative() {}

    static final String HELP = """
            ampliconseq pileup-fractions --variants TSV --pileup-counts TSV --out NEW
            ampliconseq apply-noise --variants TSV --position-thresholds TSV --library-thresholds TSV --out NEW
            ampliconseq replicate-confidence --variants TSV [--minimum-depth 100] [--minimum-alt-depth 5] --out NEW""";

    static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setRecordSeparator('\n').get();
    private static final CSVFormat INPUT = TSV.builder().setHeader().setSkipHeaderRecord(true).setTrim(true).get();
    static final List<String> POSITION = List.of("Amplicon","Chromosome","Position","Ref","Alt");
    static final List<String> LIBRARY = List.of("ID","Ref","Alt");
    private static final List<String> GROUP = List.of("Sample","Amplicon","Chromosome","Position","Ref","Alt");
    static final String VAF = "Allele fraction (pileup)";

    static Set<String> inputs(String op) {
        return switch (op) {
            case "pileup-fractions" -> Set.of("variants","pileup-counts");
            case "apply-noise" -> Set.of("variants","position-thresholds","library-thresholds");
            case "replicate-confidence" -> Set.of("variants");
            default -> Set.of();
        };
    }

    static Set<String> options(String op) {
        return "replicate-confidence".equals(op) ? Set.of("variants","minimum-depth","minimum-alt-depth") : inputs(op);
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path out) throws IOException {
        Diagnostics diagnostic = new Diagnostics();
        Table variants = read(path(opts,"variants"));
        Map<String,Object> result = new LinkedHashMap<>();
        result.put("variant_input_rows",variants.rows.size());
        switch (op) {
            case "pileup-fractions" -> AmpliconSeqNativeFractions.run(variants,path(opts,"pileup-counts"),out,diagnostic,result);
            case "apply-noise" -> apply(variants,opts,out,diagnostic,result);
            case "replicate-confidence" -> confidence(variants,opts,out,diagnostic,result);
            default -> throw new IOException("Unknown ampliconseq native operation "+op);
        }
        if (diagnostic.invalid>0) diagnostic.warnings.add(diagnostic.invalid+" numeric field(s) could not be parsed and were treated as missing, as in readr.");
        result.put("warnings",diagnostic.warnings);
        return result;
    }

    static final class Diagnostics {
        int invalid;
        final List<String> warnings = new ArrayList<>();
    }

    static Path path(Map<String,String> opts, String name) {
        return Path.of(FollowupSupport.required(opts,name));
    }

    record Table(List<String> header, List<List<String>> rows) {}
    interface Visitor { void accept(List<String> fields) throws IOException; }
    interface Plan { Visitor start(List<String> header) throws IOException; }

    static void stream(Path file, Plan plan) throws IOException {
        try (BufferedReader reader=FollowupSupport.textReader(file); var csv=INPUT.parse(reader)) {
            List<String> header = csv.getHeaderNames();
            if (header.isEmpty() || new HashSet<>(header).size()!=header.size() || header.contains(""))
                throw new IOException("Expected unique nonempty column names in "+file);
            Visitor visitor=plan.start(header);
            for (CSVRecord record : csv) {
                if (record.size()!=header.size()) throw new IOException("Inconsistent TSV width at record "+record.getRecordNumber()+" in "+file);
                List<String> row=new ArrayList<>(header.size());
                for (String value : record) row.add(value.equals("NA") ? "" : value);
                visitor.accept(row);
            }
        }
    }

    private static Table read(Path file) throws IOException {
        List<String> header=new ArrayList<>();
        List<List<String>> rows=new ArrayList<>();
        stream(file,names->{header.addAll(names); return rows::add;});
        return new Table(header,rows);
    }

    static int column(List<String> header, String name) throws IOException {
        int index=header.indexOf(name);
        if (index<0) throw new IOException("Missing column '"+name+"'. Supply a table from the corresponding CRUK-CI pipeline stage.");
        return index;
    }

    static int[] columns(List<String> header, List<String> wanted) throws IOException {
        int[] result=new int[wanted.size()];
        for (int i=0;i<result.length;i++) result[i]=column(header,wanted.get(i));
        return result;
    }

    static List<String> key(List<String> row,int[] indexes) {
        List<String> result=new ArrayList<>(indexes.length);
        for (int index : indexes) result.add(row.get(index));
        return result;
    }

    static void record(BufferedWriter writer,List<String> fields) throws IOException {
        writer.write(TSV.format(fields.toArray()));
        writer.write('\n');
    }

    static String formatted(double d) {
        if (Double.isNaN(d)) return "";
        if (d==Double.POSITIVE_INFINITY) return "Inf";
        if (d==Double.NEGATIVE_INFINITY) return "-Inf";
        if (d==0) return "0";
        String s=Double.toString(d).replace("E","e");
        return s.replace(".0e","e").replaceFirst("\\.0$","");
    }

    private static double numeric(String s, Diagnostics diag) {
        if (s.isEmpty() || s.equals("NaN")) return Double.NaN;
        if (s.equals("Inf") || s.equals("+Inf")) return Double.POSITIVE_INFINITY;
        if (s.equals("-Inf")) return Double.NEGATIVE_INFINITY;
        try {return Double.parseDouble(s);}
        catch (NumberFormatException ex) {diag.invalid++; return Double.NaN;}
    }

    private static Table thresholds(Table vars,Path file,List<String> join,String label,Diagnostics diag) throws IOException {
        Table rhs=read(file);
        List<String> names=new ArrayList<>(rhs.header);
        int thr=column(names,"Allele fraction threshold");
        names.set(thr,label);
        for (List<String> r : rhs.rows) r.set(thr,formatted(numeric(r.get(thr),diag)));
        int[] lk=columns(vars.header,join), rk=columns(names,join);
        List<Integer> extra=new ArrayList<>();
        List<String> header=new ArrayList<>(vars.header);
        for (int j=0;j<names.size();j++) if (!join.contains(names.get(j))) {
            String name=names.get(j);
            int conflict=vars.header.indexOf(name);
            if (conflict>=0) {
                header.set(conflict,name+".x");
                name+=".y";
            }
            extra.add(j);
            header.add(name);
        }
        if (new HashSet<>(header).size()!=header.size()) throw new IOException("Ambiguous threshold-table columns after joining "+file);
        Map<List<String>,List<List<String>>> lookup=new HashMap<>();
        for (List<String> r : rhs.rows) lookup.computeIfAbsent(key(r,rk),k->new ArrayList<>()).add(r);
        List<List<String>> result=new ArrayList<>();
        for (List<String> left : vars.rows) {
            List<List<String>> matches=lookup.get(key(left,lk));
            if (matches==null) {
                List<String> row=new ArrayList<>(left);
                for (int ignored : extra) row.add("");
                result.add(row);
            } else for (List<String> right : matches) {
                List<String> row=new ArrayList<>(left);
                for (int j : extra) row.add(right.get(j));
                result.add(row);
            }
        }
        return new Table(header,result);
    }

    private static void appendNoise(Table joined,String column,String flag,Diagnostics diag) throws IOException {
        int f=column(joined.header,"Filters"), af=column(joined.header,VAF), t=column(joined.header,column);
        for (List<String> row : joined.rows) {
            String filters=row.get(f);
            if (!filters.isEmpty() && numeric(row.get(af),diag)<numeric(row.get(t),diag)) row.set(f,filters+","+flag);
        }
    }

    private static void apply(Table variants,Map<String,String> opts,Path out,Diagnostics diag, Map<String,Object> result) throws IOException {
        int af=column(variants.header,VAF);
        for (List<String> row : variants.rows) row.set(af,formatted(numeric(row.get(af),diag)));
        Table first=thresholds(variants,path(opts,"position-thresholds"),POSITION,"Position noise threshold",diag);
        appendNoise(first,"Position noise threshold","position_noise",diag);
        Table second=thresholds(first,path(opts,"library-thresholds"),LIBRARY,"Library noise threshold",diag);
        appendNoise(second,"Library noise threshold","library_noise",diag);
        int f=column(second.header,"Filters");
        try (var writer=Files.newBufferedWriter(out.resolve("variants.tsv"))) {
            record(writer,second.header);
            for (List<String> row : second.rows) {
                String text=row.get(f);
                if (text.startsWith("PASS,")) row.set(f,text.substring(5));
                record(writer,row);
            }
        }
        if (second.rows.size()>variants.rows.size()) diag.warnings.add("Repeated matching threshold keys expanded rows in the original pair of left joins.");
        result.put("output_rows",second.rows.size());
    }

    private static final class Counts {
        int positive, total;
        boolean missing;
    }

    private static int compareKeys(List<String> a,List<String> b) {
        for (int i=0;i<a.size();i++) {
            String x=a.get(i),y=b.get(i);
            if (x.equals(y)) continue;
            if (x.isEmpty()) return 1;
            if (y.isEmpty()) return -1;
            return x.compareTo(y);
        }
        return 0;
    }

    private static void confidence(Table t,Map<String,String> opts,Path out,Diagnostics diag,Map<String,Object> result) throws IOException {
        String depth=Integer.toString(FollowupSupport.integer(opts,"minimum-depth",100,1,Integer.MAX_VALUE));
        String alt=Integer.toString(FollowupSupport.integer(opts,"minimum-alt-depth",5,1,Integer.MAX_VALUE));
        int f=column(t.header,"Filters"), d=column(t.header,"Depth"), a=column(t.header,"Alt depth");
        int[] keys=columns(t.header,GROUP);
        Map<List<String>,Counts> groups=new TreeMap<>(AmpliconSeqNative::compareKeys);
        for (List<String> row : t.rows) {
            Counts n=groups.computeIfAbsent(key(row,keys),k->new Counts());
            n.total++;
            String filter=row.get(f), dp=row.get(d), ad=row.get(a);
            // The original read_tsv sets .default="c" and R compares these depth strings lexically.
            if ((!filter.isEmpty() && !filter.equals("PASS")) || (!dp.isEmpty() && dp.compareTo(depth)<0) ||
                    (!ad.isEmpty() && ad.compareTo(alt)<0)) continue;
            if (filter.isEmpty() || dp.isEmpty() || ad.isEmpty()) n.missing=true;
            else n.positive++;
        }
        try (var w=Files.newBufferedWriter(out.resolve("confidence.tsv"))) {
            List<String> header=new ArrayList<>(GROUP);
            header.addAll(List.of("ConfidentCount","ReplicateCount","Confidence"));
            record(w,header);
            for (var group : groups.entrySet()) {
                Counts n=group.getValue();
                String level=n.positive==0 ? "low" : n.positive==n.total ? "high" : "medium";
                List<String> row=new ArrayList<>(group.getKey());
                row.add(n.missing ? "" : Integer.toString(n.positive));
                row.add(Integer.toString(n.total));
                row.add(n.missing ? "" : level);
                record(w,row);
            }
        }
        diag.warnings.add("The release reads caller Depth and Alt depth as text. Its confidence tests use lexicographic depth comparisons and count supplied observations in each sample/amplicon/allele group.");
        result.put("groups",groups.size());
    }
}
