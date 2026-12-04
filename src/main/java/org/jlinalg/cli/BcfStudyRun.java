/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class BcfStudyRun {
    private final Map<String,String> o;
    private final Path dir,work;
    private final String binary;
    private final int timeout;
    private final Map<String,Object> provenance;
    final Map<Path,String> hashes=new LinkedHashMap<>();
    final List<String> warnings=new ArrayList<>();
    private int stages;
    BcfStudyRun(Map<String,String> opts,Path dir,String binary,Map<String,Object> manifest) throws IOException {
        this.o=opts;this.dir=dir;this.binary=binary;this.provenance=manifest;
        timeout=integer(opts,"timeout",21600,1,Integer.MAX_VALUE);
        this.work=Files.createDirectory(dir.resolve("work"));
    }
    Path input(String option) throws IOException { return track(Path.of(required(o,option))); }
    Path track(Path path) throws IOException {
        path=path.toRealPath();
        if (!Files.isRegularFile(path)) throw new IOException("Expected an input file: "+path);
        if (!hashes.containsKey(path)) hashes.put(path, hash(path));
        return path;
    }
    void call(String label,Path stdout,String... args) throws Exception {
        var cmd=new ArrayList<>(List.of(binary));cmd.addAll(Arrays.asList(args));
        HtsToolsCli.checked(cmd,dir,String.format(Locale.ROOT,"%02d-%s",++stages,label),stdout,timeout,provenance);
    }
    private void call(String label,List<String> args) throws Exception {call(label,null,args.toArray(String[]::new));}
    private boolean bool(String k) {
        String v=o.getOrDefault(k,"false");
        if (!Set.of("true","false").contains(v)) throw new IllegalArgumentException("Expected true or false for --"+k);
        return v.equals("true");
    }
    private Path indexed(Path vcf) throws Exception {
        for (String ext:List.of(".csi",".tbi")) {
            Path index=Path.of(vcf+ext);
            if (Files.isRegularFile(index)) {track(index);return vcf;}
        }
        Path copy=work.resolve("indexed-"+stages+".bcf");
        call("prepare-index",null,"view","-Ob","-o",copy.toString(),vcf.toString());
        call("index",null,"index",copy.toString());
        return copy;
    }
    private List<String> samples(Path vcf,String label) throws Exception {
        Path names=work.resolve(label+".samples");
        call(label,names,"query","-l",vcf.toString());
        return Files.readAllLines(names);
    }
    void merge() throws Exception {
        String mode=o.getOrDefault("sites","union");
        if (!Set.of("union","exact-shared").contains(mode)) throw new IOException("Choose union or exact-shared for --sites");
        Path list=input("inputs");
        List<Path> files=new ArrayList<>(); List<String> expected=new ArrayList<>();
        Set<String> seen=new HashSet<>();Set<Path> sources=new HashSet<>();
        for (String line:Files.readAllLines(list)) {
            if (line.isBlank()) throw new IOException("Empty VCF path in input list");
            Path source=track(list.getParent().resolve(line));
            if (!sources.add(source)) throw new IOException("Duplicate input VCF");
            Path indexed=indexed(source);files.add(indexed);
            var names=samples(indexed,"cohort-"+files.size());
            if (names.isEmpty()) throw new IOException("Cohort has no samples: "+source);
            for (String name:names) if (!seen.add(name)) throw new IOException("Duplicate merge sample: "+name);
            expected.addAll(names);
        }
        if (files.size()<2) throw new IOException("Provide at least two cohorts");
        if (mode.equals("exact-shared")) {
            List<Path> shared=new ArrayList<>();
            for (int i=0;i<files.size();i++) {
                Path target=work.resolve("shared-"+i+".vcf.gz");
                var args=new ArrayList<>(List.of("isec","-c","none","-n="+files.size(),"-w"+(i+1),"-Oz","-o",target.toString()));
                for (var f:files) args.add(f.toString());
                call("intersect",args);call("index",null,"index",target.toString());shared.add(target);
            }
            files=shared;
        }
        Path out=dir.resolve("variants.vcf.gz");
        var cmd=new ArrayList<>(List.of("merge","-Oz","-o",out.toString()));
        if (mode.equals("exact-shared")) cmd.addAll(List.of("-m","none"));
        for (Path f:files) cmd.add(f.toString());
        call("merge",cmd);
        if (!expected.equals(samples(out,"merged"))) throw new IOException("Merged sample order or membership changed");
        finishVcf(out);
    }
    void filter() throws Exception {
        Path source=input("input");
        Path out=dir.resolve("variants.vcf.gz");
        boolean rename=o.containsKey("id-format");
        Path selected=rename?work.resolve("selected.bcf"):out;
        var cmd=new ArrayList<>(List.of("view",rename?"-Ob":"-Oz","-o",selected.toString()));
        if (bool("biallelic")) cmd.addAll(List.of("-m","2","-M","2"));
        var clauses=new ArrayList<String>();
        if (bool("snps-only")) clauses.add("TYPE=\"snp\"");
        if(o.containsKey("min-r2")!=o.containsKey("r2-tag")) throw new IOException("Supply --min-r2 and --r2-tag together");
        if(o.containsKey("min-r2")) {
            String tag=required(o,"r2-tag");
            if (!tag.matches("[A-Za-z_][A-Za-z0-9_.]*")) throw new IOException("Invalid INFO tag");
            double min=number(o,"min-r2",0);
            if(min<0 || min>1) throw new IOException("R2 threshold must be in [0,1]");
            clauses.add("INFO/"+tag+"!=\".\" && INFO/"+tag+">"+min);
        }
        if (!clauses.isEmpty())cmd.addAll(List.of("-i",String.join(" && ",clauses)));
        if(o.containsKey("regions")) {cmd.addAll(List.of("-R",input("regions").toString()));source=indexed(source);}
        cmd.add(source.toString());call("filter",cmd);
        if(rename)call("set-ids",null,"annotate","--set-id",required(o,"id-format"),"-Oz","-o",out.toString(),selected.toString());
        finishVcf(out);
    }
    void norm() throws Exception {
        Path source=input("input"),ref=input("reference");track(Path.of(ref+".fai"));
        Path normalized=work.resolve("normalized.bcf"),out=dir.resolve("variants.vcf.gz");
        call("normalize",null,"norm","-m","-any","-f",ref.toString(),"-Ob","-o",normalized.toString(),source.toString());
        call("sort",null,"sort","-T",work.resolve("sort").toString(),"-Oz","-o",out.toString(),normalized.toString());
        finishVcf(out);
    }
    private void finishVcf(Path out) throws Exception {
        call("index-output",null,"index",out.toString());
        Path census=dir.resolve("variant-count.txt");
        call("count",census,"index","-n",out.toString());
        if (Long.parseLong(Files.readString(census).strip())==0) warnings.add("No output variants. Check the regions, thresholds or matching alleles.");
    }
    private Path regionReference(Path ref,String region) throws IOException {
        var match=java.util.regex.Pattern.compile("(.+):([0-9]+)-([0-9]+)").matcher(region);
        if (!match.matches()) throw new IOException("Expected one region CHROM:START-END");
        long start=Long.parseLong(match.group(2)),end=Long.parseLong(match.group(3));
        if (start<1 || end<start) throw new IOException("Invalid closed reference interval");
        try (var r=Files.newBufferedReader(ref)) {
            String first=r.readLine();
            if (first!=null && first.split("\\s+",2)[0].equals(">"+region)) {
                long bp=0;
                for(String line;(line=r.readLine())!=null;) {
                    if(line.startsWith(">"))throw new IOException("The regional FASTA contains additional records");
                    bp=Math.addExact(bp,line.strip().length());
                }
                if (bp!=end-start+1)throw new IOException("Regional FASTA length disagrees with its coordinates");
                return ref;
            }
        }
        track(Path.of(ref+".fai"));
        Path seq=work.resolve("region.fa");
        try(var fasta=htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(ref);
            var out=Files.newBufferedWriter(seq)) {
            out.write(">"+region);out.newLine();
            for(long pos=start;pos<=end;) {
                long stop=pos+Math.min(end-pos,65535);
                out.write(fasta.getSubsequenceAt(match.group(1),pos,stop).getBaseString());out.newLine();
                if(stop==end)break;
                pos=stop+1;
            }
        }
        return seq;
    }
    void consensus() throws Exception {
        Path src=indexed(input("input")), ref=input("reference");
        String sample=required(o,"sample"),hap=required(o,"haplotype");
        if (!Set.of("1","2").contains(hap) || !samples(src,"samples").contains(sample)) throw new IOException("Choose an existing sample and haplotype 1 or 2");
        Path subset=work.resolve("sample.bcf");
        var cmd=new ArrayList<>(List.of("view","-s",sample,"-Ob","-o",subset.toString()));
        if (bool("snps-only")) cmd.addAll(List.of("-i","TYPE=\"snp\""));
        if(o.containsKey("region")) {
            String region=required(o,"region");ref=regionReference(ref,region);cmd.addAll(List.of("-r",region));
        }
        cmd.add(src.toString());call("select-haplotype-input",cmd);call("index",null,"index",subset.toString());
        Path gts=work.resolve("phase.tsv");call("check-phase",gts,"query","-f","[%GT\\n]",subset.toString());
        long missing=0;
        try(var r=Files.newBufferedReader(gts)) {
            for(String gt;(gt=r.readLine())!=null;) {
                if(gt.contains("."))missing++;
                if (gt.contains("/") && Arrays.stream(gt.split("/",-1)).distinct().count()>1)
                    throw new IOException("Unphased heterozygous or partially missing genotype for "+sample+". Supply a phase-resolved call set.");
            }
        }
        if (missing>0) warnings.add("Selected records with missing genotype alleles: "+missing+". Review upstream consensus handling and the reference sequence.");
        String strand=o.getOrDefault("strand","+");
        if (!Set.of("+","-").contains(strand) || (strand.equals("-") && !o.containsKey("region")))
            throw new IOException("Use --strand + or specify a single --region with --strand -");
        Path out=dir.resolve("haplotype.fa");
        Path forward=strand.equals("-")?work.resolve("forward.fa"):out;
        call("consensus",forward,"consensus","-s",sample,"-H",hap,"-f",ref.toString(),subset.toString());
        if (strand.equals("-")) BcfStudyTables.reverseRegion(forward,out);
        long bases=0,records=0;
        try(var r=Files.newBufferedReader(out)) {
            for(String line;(line=r.readLine())!=null;) {if(line.startsWith(">"))records++;else bases+=line.length();}
        }
        if (bases==0 || records==0)throw new IOException("Empty consensus sequence");
        provenance.put("fasta_records",records);provenance.put("consensus_bases",bases);
        try(var r=Files.newBufferedReader(dir.resolve(String.format(Locale.ROOT,"%02d-consensus.log",stages)))) {
            for(String line;(line=r.readLine())!=null;) if(line.toLowerCase(Locale.ROOT).contains("skipp")) {
                warnings.add("BCFtools skipped one or more consensus variants. Inspect the consensus stage log for overlapping or unusable calls.");break;
            }
        }
    }
    void roh() throws Exception {
        Path src=input("input"),raw=dir.resolve("roh.txt");List<String> expected=samples(src,"samples");
        if (expected.isEmpty())throw new IOException("ROH analysis needs genotype samples");
        var cmd=new ArrayList<>(List.of("roh","-O","sr","-o",raw.toString()));
        if(o.containsKey("threads"))cmd.addAll(List.of("--threads",Integer.toString(integer(o,"threads",0,0,256))));
        if(o.containsKey("af-tag"))cmd.addAll(List.of("--AF-tag",required(o,"af-tag")));
        if(o.containsKey("default-af")) {
            double af=number(o,"default-af",0);
            if(af<=0 || af>=1)throw new IOException("Default AF must lie strictly between 0 and 1");
            cmd.addAll(List.of("--AF-dflt",Double.toString(af)));
        }
        if(o.containsKey("gt-phred")) {
            double phred=number(o,"gt-phred",0);if(phred<=0)throw new IOException("GT Phred penalty must be positive");
            cmd.addAll(List.of("-G",Double.toString(phred)));
        }
        if(o.containsKey("sample")) {
            String sample=required(o,"sample");if(!expected.contains(sample))throw new IOException("Unknown sample: "+sample);
            cmd.addAll(List.of("-s",sample));expected=List.of(sample);
        }
        cmd.add(src.toString());call("roh",cmd);
        long length=Long.parseLong(o.getOrDefault("min-bp","0"));
        Long denominator=o.containsKey("genome-bp")?Long.valueOf(o.get("genome-bp")):null;
        double quality=number(o,"min-quality",0);
        if(length<0 || quality<0 || (denominator!=null && denominator<1))throw new IOException("Invalid ROH summary thresholds or genome denominator");
        warnings.addAll(BcfStudyTables.roh(raw,dir,expected,length,quality,denominator));
    }
    void splitVep(Path plugin) throws Exception {
        Path src=input("input"),map=input("transcripts"),raw=dir.resolve("transcript-records.tsv");
        track(plugin);
        call("split-vep",raw,"+"+plugin,"-d","-f","%CHROM\\t%POS\\t%REF\\t%ALT\\t%Allele\\t%Gene\\t%Feature\\t%BIOTYPE\\t%Consequence\\n",src.toString());
        long n=BcfStudyTables.transcripts(raw,map,dir.resolve("selected-transcripts.tsv"));provenance.put("selected_consequences",n);
        if(n==0)warnings.add("No protein-coding consequences matched the gene-level transcript map. Check transcript IDs and versions.");
    }
    void cleanWork() throws IOException {
        try(var paths=Files.walk(work)) {for(var p:paths.sorted(Comparator.reverseOrder()).toList())Files.delete(p);}
    }
}
