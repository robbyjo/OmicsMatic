/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Configuration of the original multi-stage driver and validation of the resulting public data files. */
final class NanoSeqPipeline {
    private NanoSeqPipeline() {}
    private static final Map<String,Set<String>> INTEGER = Map.of(
            "cov",Set.of("--larger","--win","-w","-Q"),"part",Set.of("--excludeCov"),"dsa",Set.of("-d","-q"),
            "var",Set.of("-a","-b","-d","-m","-n","-p","-q","-r","-x","-z"),
            "indel",Set.of("--rb","--t3","--t5","-a","-z"));
    private static final Map<String,Set<String>> DECIMAL = Map.of("var",Set.of("-c","-f","-i","-v"),"indel",Set.of("-c","-v"));
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static Map<String,List<String>> settings(Path file,Set<String> stages) throws IOException {
        var result=new HashMap<String,List<String>>();
        var used=new HashSet<String>();
        if (file==null) return result;
        int row=0;
        for (String line : Files.readAllLines(file)) {
            row++;
            if (line.isBlank() || line.startsWith("#")) continue;
            String[] f=line.split("\t",-1);
            if (f.length!=3 || !stages.contains(f[0])) throw new IOException("Unknown or disabled stage at --parameters line "+row);
            String key=f[1].equals("-w") ? "--win" : f[1];
            if (!used.add(f[0]+" "+key)) throw new IOException("Duplicate whole-library setting "+f[0]+" "+key);
            if (INTEGER.getOrDefault(f[0],Set.of()).contains(key)) Integer.parseInt(f[2]);
            else if (!DECIMAL.getOrDefault(f[0],Set.of()).contains(key) || !NUMBER.matcher(f[2]).matches() || !Double.isFinite(Double.parseDouble(f[2])))
                throw new IOException("Invalid numeric switch or value at --parameters line "+row);
            if (key.equals("--win") && Integer.parseInt(f[2])<1) throw new IOException("Coverage window must be positive");
            result.computeIfAbsent(f[0],ignored->new ArrayList<>()).addAll(List.of(key,f[2]));
        }
        return result;
    }

    static void checkpoint(Path directory,int count,String suffix) throws IOException {
        for (int n=1;n<=count;n++) {
            if (!Files.isRegularFile(directory.resolve(n+".done")) || !Files.isRegularFile(directory.resolve(n+suffix)))
                throw new IOException("Missing NanoSeq "+directory.getFileName()+" partition "+n+" completion or product");
        }
    }

    static int parts(Path directory) throws IOException {
        Path p=directory.resolve("nfiles");
        if (!Files.isRegularFile(p)) throw new IOException("Missing partition count for "+directory.getFileName());
        int n=Integer.parseInt(Files.readString(p).strip());
        if (n<1) throw new IOException("No selected "+directory.getFileName()+" partitions. Check contig names and coverage.");
        return n;
    }

    private static void nonempty(Path p) throws IOException {
        if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Original driver omitted "+p.getFileName());
    }

    private record Counts(long records,long passed,long distinct,long distinctPassed) {}

    private static Counts vcf(Path file) throws IOException {
        nonempty(file);
        nonempty(Path.of(file+".tbi"));
        long count=0,pass=0,distinct=0,distinctPassed=0;
        String position=null;
        var alleles=new HashSet<String>();
        var passAlleles=new HashSet<String>();
        boolean header=false;
        try (var reader=FollowupSupport.textReader(file)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.startsWith("#CHROM\tPOS\t")) header=true;
                if (line.startsWith("#")) continue;
                String[] f=line.split("\t",8);
                if (!header || f.length<8) throw new IOException("Invalid original VCF "+file.getFileName());
                count++;
                String current=f[0]+"\t"+f[1];
                if (!current.equals(position)) {
                    position=current; alleles.clear(); passAlleles.clear();
                }
                String allele=f[3]+"\t"+f[4];
                if (alleles.add(allele)) distinct++;
                if (f[6].equals("PASS")) {
                    pass++;
                    if (passAlleles.add(allele)) distinctPassed++;
                }
            }
        }
        if (!header) throw new IOException("Missing VCF column header in "+file.getFileName());
        return new Counts(count,pass,distinct,distinctPassed);
    }

    static void collect(Path tree,Path products,Collection<String> stages,Map<String,Object> result,List<String> warnings) throws IOException {
        Path post=tree.resolve("post");
        if (!Files.isRegularFile(post.resolve("1.done"))) throw new IOException("Missing original postprocessing completion marker");
        if (stages.contains("var")) {
            Counts calls=vcf(post.resolve("results.muts.vcf.gz"));
            for (String s : List.of("coverage","callvsqpos","pyrvsmask","readbundles","burdens","variants","mismatches"))
                nonempty(post.resolve(s+".csv"));
            try (var rows=Files.lines(post.resolve("variants.csv"))) {
                if (rows.skip(1).count()!=calls.records()) throw new IOException("Original final VCF and caller CSV disagree on the substitution record count");
            }
            for (String name : List.of("results.cov.bed.gz","results.cov.bed.gz.tbi","results.mut_burden.tsv","summary.txt"))
                nonempty(post.resolve(name));
            result.put("substitution_vcf_records",calls.records()); result.put("pass_substitution_observations",calls.passed());
            result.put("distinct_substitution_alleles",calls.distinct());
            result.put("distinct_pass_substitution_alleles",calls.distinctPassed());
            if (calls.records()>calls.distinct())
                warnings.add(calls.records()+" substitution observations represent "+calls.distinct()+" distinct chromosome, position, REF and ALT combinations. The original summary can count repeated read-bundle observations as unique variants. Use the VCF for distinct events and the detailed burden table for observation rates.");
            if (calls.passed()==0) warnings.add("No PASS substitutions. In a zero-call original control summary.txt mislabelled the coverage as a variant count. Use the final VCF, burdens.csv and results.mut_burden.tsv to interpret this run.");
        }
        if (stages.contains("indel")) {
            Counts calls=vcf(post.resolve("results.indel.vcf.gz"));
            result.put("indel_vcf_records",calls.records()); result.put("pass_indel_observations",calls.passed());
            result.put("distinct_indel_alleles",calls.distinct());
            result.put("distinct_pass_indel_alleles",calls.distinctPassed());
            if (calls.passed()>calls.distinctPassed())
                warnings.add(calls.passed()+" PASS indel observations represent "+calls.distinctPassed()+" distinct chromosome, position, REF and ALT combinations.");
            if (calls.passed()==0) warnings.add("No PASS indel observations. Check coverage and matched-normal filtering.");
        }
        Path settings=Files.createDirectory(products.resolve("stage-settings"));
        for (String phase : stages) {
            Path args=tree.resolve(phase).resolve("args.json"); nonempty(args);
            Files.copy(args,settings.resolve(phase+".json"));
        }
        try (var files=Files.list(post)) {
            for (Path p : files.toList()) {
                String name=p.getFileName().toString();
                if (!Set.of("1.done","args.json").contains(name)) {
                    if (!Files.isRegularFile(p)) throw new IOException("Unexpected non-file in original post output: "+name);
                    Files.move(p,products.resolve(name));
                }
            }
        }
    }
}
