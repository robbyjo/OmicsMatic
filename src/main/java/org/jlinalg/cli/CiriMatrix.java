/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Combines CIRIquant v1.1.3 GTF quantifications into sample matrices. */
final class CiriMatrix {
    private CiriMatrix() {}
    static final String HELP = """
        ciri matrix --samples FILE --out NEW
            Headerless sample list: sample GTF group [subject]. Supply a subject for every sample in paired designs.
            Write library.csv, circ.csv, bsj.csv and ratio.csv. Missing circles have zero support and zero ratio.
        """;
    private record Value(String bsj, String ratio) {}
    private record Annotation(String strand, String type, String gene, String name, String biotype) {}
    private record Sample(Map<String,String> header, Map<String,Value> values, String group, String subject) {}
    private static final Pattern TOKENS=Pattern.compile("[\\s=]+");
    private static final MathContext PRECISION=new MathContext(12,RoundingMode.HALF_EVEN);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) {out.print(HELP); return 0;}
        try {
            var options=FollowupSupport.options(args,Set.of("samples","out"));
            return VariantScoreAnalysis.execute("CIRI","matrix",options,out,err,(dir,manifest,warnings)-> {
                Path list=SpageCli.input(options,"samples",manifest);
                matrix(list.toAbsolutePath(),dir,manifest,warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See ciri matrix --help."); return 2;
        }
    }

    // Python 2 str(float) uses twelve significant digits and reserves a trailing ".0".
    private static String sourceFloat(String text) {
        double x=Double.parseDouble(text);
        if (!Double.isFinite(x)) throw new IllegalArgumentException("Expected a finite number: "+text);
        if (x==0) return Double.doubleToRawLongBits(x)<0 ? "-0.0" : "0.0";
        BigDecimal d=new BigDecimal(x).round(PRECISION).stripTrailingZeros();
        int power=d.precision()-d.scale()-1;
        if (power < -4 || power >= 12 || (power==11 && d.scale()<=0)) {
            String exp=Integer.toString(Math.abs(power));
            return d.movePointLeft(power).stripTrailingZeros().toPlainString()+"e"+(power<0?"-":"+")+(exp.length()<2?"0":"")+exp;
        }
        return d.toPlainString()+(d.scale()<=0?".0":"");
    }

    private static String required(Map<String,String> fields,String name) {
        String value=fields.get(name);
        if (value==null || value.isBlank()) throw new IllegalArgumentException("Missing "+name);
        return value;
    }

    private static Map<String,String> attributes(String text) {
        Map<String,String> a=new HashMap<>();
        for (String part:text.split(";")) {
            String s=part.strip();
            if (s.isEmpty()) continue;
            String[] tokens=TOKENS.split(s,2);
            if (tokens.length!=2) throw new IllegalArgumentException("Malformed attribute "+s);
            String value=TOKENS.matcher(tokens[1]).replaceAll(" ").replaceAll("^\"+|\"+$","");
            a.put(tokens[0],value);
        }
        return a;
    }

    private static Sample load(Path gtf,String group,String subject,Map<String,Annotation> circles,List<String> warnings) throws IOException {
        Map<String,String> header=new HashMap<>();
        Map<String,Value> values=new HashMap<>();
        int duplicates=0, changed=0, number=0;
        try (var input=GwasE2gTsv.open(gtf)) {
            String line;
            while ((line=input.readLine())!=null) {
                number++;
                if (line.startsWith("##")) {
                    int colon=line.indexOf(':');
                    if (colon>2) header.put(line.substring(2,colon).strip(),line.substring(colon+1).strip());
                    continue;
                }
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] c=line.split("\t",-1);
                if (c.length!=9) throw new IOException(gtf+":"+number+": expected nine GTF columns");
                try {
                    Integer.parseInt(c[3]);Integer.parseInt(c[4]);
                    Map<String,String> a=attributes(c[8]);
                    String id=required(a,"circ_id");
                    sourceFloat(required(a,"fsj"));
                    for (String key:List.of("rnaser_bsj","rnaser_fsj")) if (a.containsKey(key)) sourceFloat(a.get(key));
                    Value v=new Value(sourceFloat(required(a,"bsj")),sourceFloat(required(a,"junc_ratio")));
                    if (values.put(id,v)!=null) duplicates++;
                    Annotation next=new Annotation(c[6],required(a,"circ_type"),a.getOrDefault("gene_id","NA"),
                            a.getOrDefault("gene_name","NA"),a.getOrDefault("gene_type","NA"));
                    Annotation previous=circles.put(id,next);
                    if (previous!=null && !previous.equals(next)) changed++;
                } catch (IllegalArgumentException ex) {throw new IOException(gtf+":"+number+": "+ex.getMessage(),ex);}
            }
        }
        for (String key:List.of("Total_Reads","Mapped_Reads","Circular_Reads"))
            if (!header.containsKey(key)) throw new IOException(gtf+": missing ## "+key+" header");
        if (duplicates!=0) warnings.add(gtf.getFileName()+": used the last record for "+duplicates+" repeated circle IDs, as in v1.1.3.");
        if (changed!=0) warnings.add(gtf.getFileName()+": "+changed+" circle annotations replaced earlier annotations in sample-list order.");
        return new Sample(header,values,group,subject);
    }

    private static Path samplePath(Path list,String text) throws IOException {
        Path p=Path.of(text);
        if (p.isAbsolute()) return p;
        Path cwd=p.toAbsolutePath().normalize(),relative=list.resolveSibling(p).normalize();
        if (Files.exists(cwd) && Files.exists(relative) && !Files.isSameFile(cwd,relative))
            throw new IOException("Ambiguous relative GTF path "+p+". Use an absolute path.");
        return Files.exists(cwd)?cwd:relative;
    }

    static void matrix(Path list,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Map<String,Sample> samples=new TreeMap<>();
        Map<String,Annotation> circles=new TreeMap<>();
        List<Map<String,String>> inputs=new ArrayList<>();
        boolean paired=false;
        try (var in=GwasE2gTsv.open(list)) {
            String line;
            while ((line=in.readLine())!=null) {
                if (line.isBlank()) continue;
                String[] t=line.strip().split("\\s+");
                if (t.length<3 || t.length>4) throw new IOException("Expected sample GTF group [subject] in "+list);
                Path path=samplePath(list,t[1]);
                inputs.add(Map.of("sample",t[0],"gtf_sha256",FollowupSupport.hash(path)));
                if (t.length==4) paired=true;
                Sample sample=load(path,t[2],t.length==4?t[3]:null,circles,warnings);
                if (samples.put(t[0],sample)!=null) warnings.add("Repeated sample "+t[0]+": the later GTF replaces that sample's expression values.");
            }
        }
        if (samples.isEmpty()) throw new IOException("Empty sample manifest: "+list);
        if (paired && samples.values().stream().anyMatch(s->s.subject()==null))
            throw new IOException("Mixed paired and unpaired sample rows. Supply a subject for every sample or omit all subjects.");
        try (var lib=Files.newBufferedWriter(dir.resolve("library.csv"));var info=Files.newBufferedWriter(dir.resolve("circ.csv"));
             var bsj=Files.newBufferedWriter(dir.resolve("bsj.csv"));var ratio=Files.newBufferedWriter(dir.resolve("ratio.csv"))) {
            lib.write("Sample,Total,Mapped,Circular,Group"+(paired?",Subject":"")+"\n");
            for (var entry:samples.entrySet()) {
                Sample sample=entry.getValue();var h=sample.header();
                lib.write(String.join(",",entry.getKey(),h.get("Total_Reads"),h.get("Mapped_Reads"),h.get("Circular_Reads"),sample.group()));
                if (paired) lib.write(","+sample.subject());
                lib.write("\n");
            }
            info.write("circ_id,strand,circ_type,gene_id,gene_name,gene_type\n");
            String header="circ_id,"+String.join(",",samples.keySet())+"\n";
            bsj.write(header);ratio.write(header);
            for (var entry:circles.entrySet()) {
                String id=entry.getKey();Annotation a=entry.getValue();
                info.write("\""+String.join("\",\"",id,a.strand(),a.type(),a.gene(),a.name(),a.biotype())+"\"\n");
                bsj.write(id);ratio.write(id);
                for (Sample sample:samples.values()) {
                    Value v=sample.values().get(id);
                    bsj.write(v==null?",0":","+v.bsj());ratio.write(v==null?",0":","+v.ratio());
                }
                bsj.write("\n");ratio.write("\n");
            }
        }
        manifest.put("upstream","CIRIquant 1.1.3 prep_CIRIquant");manifest.put("gtf_inputs",inputs);
        manifest.put("samples",samples.size());manifest.put("circles",circles.size());manifest.put("paired",paired);
    }
}
