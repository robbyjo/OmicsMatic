/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class MantaReview {
    private MantaReview() {}
    private static final List<String> VCF_COLUMNS=List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO");
    static String choice(Map<String,String> opt,String key,String first,String second) {
        String value=opt.getOrDefault(key,first);
        if (!value.equals(first) && !value.equals(second)) throw new IllegalArgumentException("--"+key+" expects "+first+" or "+second);
        return value;
    }
    static void write(BufferedWriter out,Object... values) throws IOException {
        StringJoiner line=new StringJoiner("\t");
        for (Object v:values) line.add(v.toString());
        out.write(line.toString()); out.write('\n');
    }
    private static String[] header(BufferedReader in,BufferedWriter copy) throws IOException {
        String line;
        while ((line=in.readLine())!=null && line.startsWith("##")) {
            if (copy!=null) { copy.write(line); copy.write('\n'); }
        }
        if (line==null) throw new IOException("Missing #CHROM header. Provide plain or gzip-compressed VCF");
        List<String> fields=Arrays.asList(line.split("\t",-1));
        if (fields.size()<8 || !fields.subList(0,8).equals(VCF_COLUMNS) || fields.size()==9
                || (fields.size()>8 && !fields.get(8).equals("FORMAT")))
            throw new IOException("Expected the standard eight VCF columns followed by optional FORMAT and named samples");
        if (fields.size()>8) {
            List<String> names=fields.subList(9,fields.size());
            if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
                throw new IOException("Missing or duplicate sample in #CHROM");
        }
        if (copy!=null) {copy.write(line);copy.write('\n');}
        return fields.toArray(String[]::new);
    }
    private static String[] fields(String line,int width) throws IOException {
        String[] row=line.split("\t",-1);
        if (row.length!=width) throw new IOException("VCF record has "+row.length+" columns but #CHROM has "+width+
            ". Verify sample identities or supply an explicitly prepared eight-column sites-only VCF");
        return row;
    }
    static void run(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path vcf=MantaCli.input(opt,"vcf",manifest);
        MantaTargets targets=new MantaTargets(MantaCli.input(opt,"targets",manifest));
        boolean pass=choice(opt,"filter","pass","all").equals("pass");
        boolean span=choice(opt,"match","breakpoints","span").equals("span");
        boolean confidence=choice(opt,"coordinates","point","confidence").equals("confidence");
        Map<String,MantaVariant> variants=new LinkedHashMap<>();
        Set<String> contigs=new HashSet<>();
        String[] names;
        try (var in=FollowupSupport.textReader(vcf)) {
            names=header(in,null);
            for (String line; (line=in.readLine())!=null;) {
                MantaVariant v=new MantaVariant(fields(line,names.length));
                if (variants.putIfAbsent(v.id,v)!=null) throw new IOException("Repeated variant ID "+v.id);
                contigs.add(v.first.chrom());
                contigs.add(v.second.chrom());
            }
        }
        if (!variants.isEmpty() && Collections.disjoint(contigs,targets.contigs))
            warnings.add("WARNING. No observed variant contig matches a target contig. Check assembly and contig naming.");
        Set<String> visited=new HashSet<>(),selected=new HashSet<>();
        Map<String,Integer> counts=new LinkedHashMap<>();
        for (String key:List.of("SELECTED","OUTSIDE","FILTERED","UNRESOLVED")) counts.put(key,0);
        try (var audit=Files.newBufferedWriter(work.resolve("evidence.tsv"));
             var matches=Files.newBufferedWriter(work.resolve("matches.tsv"))) {
            write(audit,"id1","id2","svtype","chrom1","pos1","side1","chrom2","pos2","side2","filter1","filter2",
                  "pair_status","decision","target_count","ci1_low","ci1_high","ci2_low","ci2_high","event1","event2","declared_mate");
            write(matches,"id1","id2","target","chrom","start0","end0","hit");
            for (MantaVariant v:variants.values()) {
                if (!visited.add(v.id)) continue;
                MantaVariant b=v.type.equals("BND")?variants.get(v.mate):null;
                String pair=v.pairing(b);
                if (b!=null && b!=v && b.type.equals("BND") && b.mate.equals(v.id)) visited.add(b.id);
                else b=null;
                String id2=b==null?".":b.id;
                MantaVariant.End a=v.first, end=b==null?v.second:b.first;
                boolean knownEnd=b!=null || v.knownSecond;
                boolean resolved=pair.equals("single_record") || pair.startsWith("reciprocal_");
                Map<MantaTargets.Target,String> hits=resolved?targets.matches(a,end,v.type,span,confidence):Map.of();
                String decision;
                if (!resolved) decision="UNRESOLVED";
                else if (pass && (!v.filter.equals("PASS") || (b!=null && !b.filter.equals("PASS")))) decision="FILTERED";
                else if (hits.isEmpty()) decision="OUTSIDE";
                else decision="SELECTED";
                counts.merge(decision,1,Integer::sum);
                write(audit,v.id,id2,v.type,a.chrom(),a.pos(),a.side(),knownEnd?end.chrom():".",knownEnd?end.pos():".",knownEnd?end.side():".",v.filter,b==null?".":b.filter,
                    pair,decision,hits.size(),a.low(),a.high(),knownEnd?end.low():".",knownEnd?end.high():".",v.event,b==null?".":b.event,v.mate);
                if (decision.equals("SELECTED")) {
                    selected.add(v.id);
                    if (b!=null) selected.add(b.id);
                    for (var hit:hits.entrySet()) {
                        var t=hit.getKey();
                        write(matches,v.id,id2,t.name(),t.chrom(),t.start(),t.end(),hit.getValue());
                    }
                }
            }
        }
        try (var in=FollowupSupport.textReader(vcf);
             var out=Files.newBufferedWriter(work.resolve("candidates.vcf"));
             var support=Files.newBufferedWriter(work.resolve("support.tsv"))) {
            if (!Arrays.equals(names,header(in,out))) throw new IOException("VCF header changed during review");
            write(support,"id","sample","pr_ref","pr_alt","sr_ref","sr_alt","sample_filter");
            for (String line; (line=in.readLine())!=null;) {
                String[] r=fields(line,names.length);
                if (!selected.contains(r[2])) continue;
                out.write(line); out.write('\n');
                if (names.length==8) continue;
                List<String> format=Arrays.asList(r[8].split(":",-1));
                if (new HashSet<>(format).size()!=format.size()) throw new IOException("Repeated FORMAT field in "+r[2]);
                for (int j=9;j<r.length;j++) {
                    String[] sample=r[j].split(":",-1);
                    if (sample.length>format.size()) throw new IOException("Too many sample fields in "+r[2]);
                    String[] pr=counts(value(format,sample,"PR"),r[2]),sr=counts(value(format,sample,"SR"),r[2]);
                    write(support,r[2],names[j],pr[0],pr[1],sr[0],sr[1],value(format,sample,"FT"));
                }
            }
        }
        if (!FollowupSupport.hash(vcf).equals(manifest.get("vcf_sha256"))) throw new IOException("Input changed during review");
        if (counts.get("UNRESOLVED")>0) warnings.add("WARNING. "+counts.get("UNRESOLVED")+" unresolved junctions. Inspect pair_status and declared_mate in evidence.tsv before interpretation.");
        if (selected.isEmpty()) warnings.add("WARNING. No variants met the filter and target criteria. Check evidence.tsv, the reference assembly, and the target interval boundaries.");
        warnings.add("Review candidates and supporting alignments in IGV. Junction selection is computational; manual curation remains separate.");
        int adjacencies=counts.values().stream().mapToInt(Integer::intValue).sum();
        try (var out=Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            write(out,"input_records","adjacencies","selected","outside","filtered","unresolved","selected_records","target_intervals");
            write(out,variants.size(),adjacencies,counts.get("SELECTED"),counts.get("OUTSIDE"),counts.get("FILTERED"),counts.get("UNRESOLVED"),selected.size(),targets.count);
        }
        manifest.put("adjacencies",adjacencies);
        manifest.put("decisions",counts);
    }
    private static String value(List<String> format,String[] sample,String key) {
        int i=format.indexOf(key);
        return i<0 || i>=sample.length?".":sample[i];
    }
    private static String[] counts(String value,String id) throws IOException {
        if (value.equals(".")) return new String[]{".","."};
        String[] f=value.split(",",-1);
        if (f.length!=2) throw new IOException("Expected REF,ALT support pair in "+id);
        for (String s:f) if (!s.equals(".") && (!s.matches("[0-9]+") || Long.parseLong(s)<0))
            throw new IOException("Invalid read support in "+id);
        return f;
    }
}
