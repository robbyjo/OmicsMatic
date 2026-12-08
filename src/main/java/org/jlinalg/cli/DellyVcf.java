/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class DellyVcf {
    private DellyVcf() {}
    static final String DOT = ".";
    record Decision(String status, String reason, String data, String rdRatio) {}
    interface Rule {
        String columns();
        Decision evaluate(Row row) throws IOException;
    }
    static String fields(Object... values) {
        StringJoiner joined = new StringJoiner("\t");
        for (Object v : values) joined.add(v == null ? DOT : v.toString());
        return joined.toString();
    }
    static final class Row {
        final String[] f, format;
        final Map<String,String> info = new LinkedHashMap<>();
        final int pos;
        Row(String line, int width) throws IOException {
            f = line.split("\t",-1);
            if (f.length != width)
                throw new IOException("VCF record has " + f.length + " columns; #CHROM has " + width
                    + ". Verify sample order in the original source and supply a consistent header.");
            pos = Integer.parseInt(f[1]);
            if (pos < 1 || f[0].isBlank()) throw new IOException("Invalid VCF locus: " + f[0] + " " + f[1]);
            if (!f[7].equals(DOT)) for (String item : f[7].split(";",-1)) {
                int eq = item.indexOf('=');
                String key = eq < 0 ? item : item.substring(0,eq);
                String value = eq < 0 ? "" : item.substring(eq+1);
                if (key.isEmpty() || info.putIfAbsent(key,value) != null)
                    throw new IOException("Empty or repeated INFO key at " + locus());
            }
            format = f[8].split(":",-1);
            if (new HashSet<>(Arrays.asList(format)).size() != format.length)
                throw new IOException("Repeated FORMAT key at " + locus());
        }
        String locus() { return f[0]+":"+f[1]+" ("+f[2]+")"; }
        String type() { return info.getOrDefault("SVTYPE",DOT); }
        boolean precise() { return info.containsKey("PRECISE"); }
        String[] sample(int column) throws IOException {
            String[] vals = f[column].split(":",-1);
            if (vals.length > format.length) throw new IOException("Sample has more values than FORMAT at " + locus());
            return vals;
        }
        String get(String[] values,String key) {
            for (int i=0;i<format.length;i++) if (format[i].equals(key)) return i<values.length ? values[i] : DOT;
            return DOT;
        }
        Integer count(String[] sample,String key) { return count(get(sample,key),key); }
        Integer count(String value,String key) {
            if (value==null || value.equals(DOT)) return null;
            try {
                int n=Integer.parseInt(value);
                if(n>=0)return n;
            } catch (NumberFormatException ignored) { }
            throw new IllegalArgumentException("Expected a nonnegative scalar " + key + " at " + locus() + ", found " + value);
        }
        void setSomatic(String ratio) {
            info.remove("RDRATIO"); info.remove("SOMATIC");
            info.put("RDRATIO",ratio); info.put("SOMATIC","");
            StringJoiner items=new StringJoiner(";");
            info.forEach((k,v)->items.add(v.isEmpty()? k : k+"="+v));
            f[7]=items.toString();
        }
    }

    static int sampleColumn(List<String> names,String name) {
        int i=names.indexOf(name);
        if(i<0) throw new IllegalArgumentException("Sample missing from #CHROM: " + name);
        return i+9;
    }
    static Path input(Map<String,String> opt,String key,Map<String,Object> manifest) throws IOException {
        Path source=Path.of(FollowupSupport.required(opt,key));
        manifest.put(key.replace('-','_')+"_sha256",FollowupSupport.hash(source));
        return source;
    }
    static void filter(String op,Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path path=input(opt,"vcf",manifest);
        Path text=path;
        boolean binary=path.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".bcf");
        if(binary) {
            text=work.resolve("decoded-input.vcf");
            var limits=EagleVcf.Limits.defaults();
            Path absolute = path.toAbsolutePath().normalize();
            if (!path.toRealPath().equals(absolute))
                throw new IOException("BCF input must resolve to the supplied path without symbolic links: " + path);
            var report=EagleBcf.convert(absolute,text,limits,1L<<30,limits.text().decodedCharacters(),()->{});
            manifest.put("bcf_source_sha256",report.sourceSha256());
            manifest.put("bcf_decoded_variants",report.variants());
            warnings.addAll(report.warnings());
        }
        try (var in=FollowupSupport.textReader(text);
             var calls=Files.newBufferedWriter(work.resolve("calls.vcf"));
             var audit=Files.newBufferedWriter(work.resolve("evidence.tsv"))) {
            boolean somatic=op.equals("somatic-filter");
            String header;
            while ((header=in.readLine())!=null && header.startsWith("##")) {
                if (somatic && (header.startsWith("##INFO=<ID=RDRATIO,") || header.startsWith("##INFO=<ID=SOMATIC,"))) continue;
                calls.write(header); calls.newLine();
            }
            if(header==null || !header.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                throw new IOException("Expected a VCF #CHROM header with genotype columns. Use VCF text, gzip VCF or a .bcf input.");
            String[] h=header.split("\t",-1);
            List<String> samples=Arrays.asList(h).subList(9,h.length);
            if(samples.stream().anyMatch(String::isBlank) || new HashSet<>(samples).size()!=samples.size())
                throw new IOException("Empty or repeated VCF sample identifier");
            Rule rule=somatic ? new DellySomatic(opt,samples,manifest,warnings) : new DellyPaperFilter(opt,samples,manifest,warnings);
            if(somatic) {
                calls.write("##INFO=<ID=RDRATIO,Number=1,Type=Float,Description=\"Tumor to control read-depth ratio\">\n");
                calls.write("##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic structural variant\">\n");
            }
            calls.write(header); calls.newLine();
            audit.write("chrom\tpos\tid\tsvtype\tdecision\treason\t"+rule.columns()+"\n");
            long tested=0,kept=0,missing=0;
            String line;
            while ((line=in.readLine())!=null) {
                Row row=new Row(line,h.length);
                Decision d=rule.evaluate(row);
                tested++;
                audit.write(fields(row.f[0],row.pos,row.f[2],row.type(),d.status,d.reason,d.data)); audit.newLine();
                if (d.status.equals("PASS")) {
                    kept++;
                    if(somatic) row.setSomatic(d.rdRatio);
                    calls.write(somatic ? String.join("\t",row.f) : line); calls.newLine();
                } else if(d.status.equals("UNTESTABLE")) missing++;
            }
            Files.writeString(work.resolve("summary.tsv"),"input_records\tpassed\trejected\tuntestable\n"+
                    fields(tested,kept,tested-kept-missing,missing)+"\n");
            manifest.put("input_records",tested); manifest.put("passed",kept); manifest.put("untestable",missing);
            if(missing>0) warnings.add("WARNING. "+missing+" records lack usable evidence. Inspect evidence.tsv and restore the indicated fields before interpreting them.");
            if(kept==0) warnings.add("WARNING. No records passed. Check sample roles, variant type and measured evidence in evidence.tsv.");
        } finally {
            if(binary) Files.deleteIfExists(text);
        }
    }
}
