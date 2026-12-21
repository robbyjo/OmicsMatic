/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Literal, header-indexed Catalog TSV reader. Publication titles can contain unescaped quotes. */
final class GwasCatalogTables {
    static final BigDecimal GWS=new BigDecimal("5e-8"), CNV=new BigDecimal("1e-6"),
            SUGGESTIVE=new BigDecimal("1e-5"), LD=new BigDecimal("0.1");
    static final Pattern SNP=Pattern.compile("rs[0-9]+");
    private static final Pattern CHROM=Pattern.compile("([1-9]|1[0-9]|2[0-2]|X|Y|MT)");
    private final List<AnalysisFileSupport.Pin> pins=new ArrayList<>();
    private final Map<String,String> options;
    private final Map<String,Object> manifest;

    GwasCatalogTables(Map<String,String> options,Map<String,Object> manifest) {
        this.options=options; this.manifest=manifest;
    }

    Table open(String name,String... columns) throws IOException {
        var pin=AnalysisFileSupport.input(options,name);
        pins.add(pin);
        manifest.put(name+"_sha256",pin.sha256());
        return new Table(pin.path(),columns);
    }

    void check() throws IOException {
        for (var pin:pins) pin.check();
    }

    static final class Table implements AutoCloseable {
        private final BufferedReader in;
        private final Map<String,Integer> names=new HashMap<>();
        private String[] row;
        final Path file;
        int line=1;
        Table(Path file,String... required) throws IOException {
            this.file=file;
            in=FollowupSupport.textReader(file);
            try {
                String header=in.readLine();
                if (header==null) throw invalid("Missing header");
                String[] namesIn=header.replaceFirst("^\uFEFF","").split("\t",-1);
                for (int i=0;i<namesIn.length;i++)
                    if (namesIn[i].isBlank() || names.put(namesIn[i],i)!=null)
                        throw invalid("Blank or duplicate column "+namesIn[i]);
                for (String requiredName:required)
                    if (!names.containsKey(requiredName)) throw invalid("Missing column "+requiredName);
            } catch (IOException e) {
                in.close(); throw e;
            }
        }
        boolean next() throws IOException {
            String s=in.readLine();
            if (s==null) return false;
            line++;
            row=s.split("\t",-1);
            if (row.length!=names.size()) throw invalid("Expected "+names.size()+" literal tab-separated fields");
            return true;
        }
        String field(String key) { return row[names.get(key)]; }
        String id(String key) throws IOException {
            String s=field(key);
            if (s.isBlank() || s.equals("NA") || !s.equals(s.strip()))
                throw invalid("Missing or padded "+key);
            return s;
        }
        IOException invalid(String message) { return new IOException(file.getFileName()+" line "+line+". "+message); }
        @Override public void close() throws IOException { in.close(); }
    }

    static String chrom(String value) {
        String c=value.startsWith("chr") ? value.substring(3) : value;
        return CHROM.matcher(c).matches() ? c : null;
    }
    static int pos(String s) {
        if (s.isEmpty() || s.length()>10) return -1;
        long v=0;
        for (int i=0;i<s.length();i++) {
            char c=s.charAt(i);
            if (c<'0' || c>'9') return -1;
            v=10*v+(c-'0');
        }
        return v>0 && v<=Integer.MAX_VALUE ? (int)v : -1;
    }
    static BigDecimal fraction(String s) {
        try {
            BigDecimal x=new BigDecimal(s);
            return x.signum()>=0 && x.compareTo(BigDecimal.ONE)<=0 ? x : null;
        } catch (NumberFormatException e) { return null; }
    }

    Map<String,Set<String>> mapping() throws IOException {
        var result=new HashMap<String,Set<String>>();
        try (Table t=open("mapping","trait","term")) {
            while (t.next()) {
                if (!result.computeIfAbsent(t.id("trait"),k->new LinkedHashSet<>()).add(t.id("term")))
                    throw t.invalid("Duplicate trait and mapped term");
            }
            if (result.isEmpty()) throw t.invalid("Supply a reviewed phenotype mapping");
        }
        return result;
    }

    /** Study eligibility uses initial samples only. Replication is never substituted for discovery. */
    Set<String> eligible(Path directory,boolean any) throws IOException {
        var states=new TreeMap<String,Integer>();
        try (Table t=open("ancestry","STUDY ACCESSION","STAGE","BROAD ANCESTRAL CATEGORY")) {
            while (t.next()) {
                String study=t.id("STUDY ACCESSION");
                String stage=t.field("STAGE");
                if (stage.equals("replication")) { states.putIfAbsent(study,0); continue; }
                if (!stage.equals("initial")) throw t.invalid("Unknown ancestry stage "+stage);
                int mask=0;
                for (String category:t.field("BROAD ANCESTRAL CATEGORY").split(",",-1))
                    mask|=category.strip().equals("European") ? 1 : 2;
                states.merge(study,mask,(a,b)->a|b);
            }
        }
        var result=new HashSet<String>();
        try (var studies=output(directory,"ancestry.tsv","study","initial","eligible")) {
            for (var entry:states.entrySet()) {
                int m=entry.getValue();
                boolean ok=m==1 || (any && m==3);
                if (ok) result.add(entry.getKey());
                studies.printRecord(entry.getKey(),switch(m) {
                    case 0 -> "NO_INITIAL";
                    case 1 -> "EUROPEAN";
                    case 2 -> "OTHER_OR_UNKNOWN";
                    default -> "MIXED";
                },ok);
            }
        }
        if (result.isEmpty()) throw new IOException("No eligible European discovery studies. Check ancestry release and stage");
        return result;
    }

    Map<String,Map<String,BigDecimal>> ld(Set<String> ids) throws IOException {
        var result=new HashMap<String,Map<String,BigDecimal>>();
        if (!options.containsKey("ld")) return result;
        try (Table t=open("ld","id","snp","r2")) {
            while (t.next()) {
                String key=t.id("id"),snp=t.id("snp");
                if (!ids.contains(key)) throw t.invalid("Unknown input id "+key);
                BigDecimal r2=fraction(t.field("r2"));
                if (r2==null) throw t.invalid("Expected a finite r2 between zero and one");
                if (result.computeIfAbsent(key,k->new HashMap<>()).putIfAbsent(snp,r2)!=null)
                    throw t.invalid("Duplicate LD pair "+key+" "+snp);
            }
        }
        return result;
    }
}
