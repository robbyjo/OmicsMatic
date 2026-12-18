/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Genotype a sample against a bound panel and combine sample outputs in list order. */
final class PanGenieWorkflow {
    private PanGenieWorkflow() {}

    static long reads(Path file, BufferedWriter dest) throws IOException {
        long count=0;
        try (var in=FollowupSupport.textReader(file)) {
            for (String id;(id=in.readLine())!=null;) {
                String seq=in.readLine(), plus=in.readLine(), qual=in.readLine();
                if (!id.startsWith("@") || id.length()<2 || seq==null || !seq.matches("[ACGTNacgtn]+")
                        || plus==null || !plus.startsWith("+") || qual==null || qual.length()!=seq.length()
                        || !qual.matches("[!-~]+")) throw new IOException("Expected four-line ACGTN FASTQ with matching qualities");
                dest.write(id+"\n"+seq+"\n"+plus+"\n"+qual+"\n");
                count++;
            }
        }
        if (count==0) throw new IOException("Empty FASTQ");
        return count;
    }

    static List<String> command(Path exe, boolean index, boolean split, Map<String,String> options) throws IOException {
        var cmd=new ArrayList<>(List.of(exe.toString()));
        if (index || !split) cmd.addAll(List.of("-v","input.vcf","-r","ref.fa"));
        else cmd.addAll(List.of("-f","panel"));
        if (!index) {
            String sample=PanGeniePanel.name(FollowupSupport.required(options,"sample"));
            cmd.addAll(List.of("-i","reads.fq","-s",sample));
            if (options.containsKey("count-threads"))
                cmd.addAll(List.of("-j",Integer.toString(FollowupSupport.integer(options,"count-threads",1,1,1024))));
        }
        cmd.addAll(List.of("-t",Integer.toString(FollowupSupport.integer(options,"threads",1,1,1024)),
                "-o",index ? "panel" : "result"));
        if (options.containsKey("hash-size")) {
            long size=Long.parseLong(options.get("hash-size"));
            if (size<1000) throw new IOException("Check --hash-size. Use at least 1000");
            cmd.addAll(List.of("-e",Long.toString(size)));
        }
        return cmd;
    }

    static boolean call(PanGenieRun r, boolean index) throws IOException, InterruptedException {
        String release=r.required("release");
        boolean split=release.equals("3.0.2");
        if (index && !split) throw new IOException("2.1.0 has no separate index. Use genotype with --reference and --panel");
        if (!index && (split && (r.options.containsKey("reference") || r.options.containsKey("panel"))
                || !split && r.options.containsKey("index")))
            throw new IOException("3.0.2 requires --index. 2.1.0 requires --reference and --panel");
        Path home=r.runtime(release);
        var args=command(home.resolve(index ? "PanGenie-index" : "PanGenie"),index,split,r.options);
        r.warnings.add("P109 reports 2.1.0 but its split command needs a later interface. P247 reports v3.02. "
                +"3.0.2 is an interpretation. Using "+release+". Confirm panel phasing and reference identity.");
        r.warnings.add("Only load trusted local indexes. Limit threads and Jellyfish hash memory for your machine. "
                +"Review per-step logs, effective thread counts and resources.tsv.");
        PanGenieRun.Index data;
        if (index || !split) {
            Path reference=r.file("reference"), panel=r.file("panel");
            Files.createSymbolicLink(r.dir.resolve("ref.fa"),reference);
            var record=PanGeniePanel.prepare(reference,panel,r.dir.resolve("input.vcf"),r.dir.resolve("flat"));
            data=new PanGenieRun.Index(record,r.panelKey());
            r.warnings.add("The panel passed structural checks. GT is extracted from each sample. Verify a single phase block per chromosome.");
        } else data=r.loadIndex();
        r.manifest.put("panel_records",data.panel().records());
        r.manifest.put("sites_sha256",data.panel().digest());
        if (index) {
            r.execute(args,"index");
            r.saveIndex(data.panel());
            return true;
        }
        String sample=r.required("sample");
        try (var out=Files.newBufferedWriter(r.dir.resolve("reads.fq"))) {
            Path one=r.file("reads");
            long n=reads(one,out);
            if (r.options.containsKey("reads2")) {
                Path two=r.file("reads2");
                if (Files.isSameFile(one,two) || reads(two,out)!=n)
                    throw new IOException("Supply distinct paired files with equal record counts");
                n*=2;
                r.warnings.add("Read files concatenated in R1 then R2 order. Check sample identity and pairing independently.");
            }
            r.manifest.put("reads",n);
        }
        r.execute(args,"genotype");
        Path vcf=r.dir.resolve("result_genotyping.vcf");
        Path hist=r.dir.resolve("result_histogram.histo");
        if (!Files.isRegularFile(vcf) || !Files.isRegularFile(hist) || Files.size(hist)==0)
            throw new IOException("Missing genotype VCF or coverage histogram");
        long called=PanGenieVcf.summarize(vcf,r.output.resolve("records.tsv"),sample,release);
        if (!PanGeniePanel.result(vcf,List.of(sample)).equals(data.panel()))
            throw new IOException("Caller lost or changed panel sites. Inspect the panel and genotype.log");
        r.manifest.put("called_records",called);
        r.warnings.add("Keep sample genotypes private. UK=0 does not establish absence. Historical releases can report "
                +"misleading UK, KC or allele IDs. Inspect the raw VCF and histogram. Missing GTs remain uncalled.");
        r.utility("bgzip","bgzip","-k","result_genotyping.vcf");
        r.utility("tabix","tabix","-p","vcf","result_genotyping.vcf.gz");
        var lines=new ArrayList<>(List.of(release+"\t"+sample+"\t"+data.key()+"\t"+data.panel().digest()));
        for (String suffix:List.of("",".gz",".gz.tbi")) {
            String name="result_genotyping.vcf"+suffix;
            Path file=r.dir.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing "+name);
            if (!suffix.isEmpty()) lines.add(FollowupSupport.hash(file));
            Files.move(file,r.output.resolve(name));
        }
        Files.move(hist,r.output.resolve("result_histogram.histo"));
        Files.write(r.output.resolve("sample.tsv"),lines);
        return called>0;
    }

    static long[] classify(Path vcf,Path out) throws IOException {
        long[] counts={0,0};
        try (var reader=FollowupSupport.textReader(vcf);
             var bi=Files.newBufferedWriter(out.resolve("biallelic.vcf"));
             var multi=Files.newBufferedWriter(out.resolve("multiallelic.vcf"));
             var trace=Files.newBufferedWriter(out.resolve("bubble-map.tsv"))) {
            trace.write("merged_row\tchrom\tpos\tid\tcategory\tcategory_row\talt_count\n");
            for (String s;(s=reader.readLine())!=null;) {
                if (s.startsWith("#")) { bi.write(s+"\n"); multi.write(s+"\n"); continue; }
                String[] f=s.split("\t",6);
                if (f.length<6 || f[4].equals(".")) throw new IOException("Invalid merged ALT");
                int n=f[4].split(",",-1).length;
                int group=n>1 ? 1 : 0;
                (group==0 ? bi : multi).write(s+"\n");
                counts[group]++;
                trace.write((counts[0]+counts[1])+"\t"+f[0]+"\t"+f[1]+"\t"+f[2]+"\t"+
                        (group==0 ? "biallelic" : "multiallelic")+"\t"+counts[group]+"\t"+n+"\n");
            }
        }
        return counts;
    }

    static boolean merge(PanGenieRun r) throws IOException,InterruptedException {
        Path list=r.file("list");
        var files=new ArrayList<String>();
        var names=new ArrayList<String>();
        String panel=null;
        for (String path:Files.readAllLines(list)) {
            if (path.isBlank()) throw new IOException("Expected one genotype output directory per line");
            Path source=list.getParent().resolve(path);
            String key="input"+files.size();
            var lines=Files.readAllLines(r.track(key,source.resolve("sample.tsv")).path());
            if (lines.size()!=3) throw new IOException("Invalid sample receipt");
            String[] fields=lines.get(0).split("\t",-1);
            if (fields.length!=4 || !fields[2].matches("[a-f0-9]{64}-[a-f0-9]{64}") || !fields[3].matches("[a-f0-9]{64}"))
                throw new IOException("Invalid panel receipt");
            PanGenieRun.archive(fields[0]);
            String identity=fields[0]+"\t"+fields[2]+"\t"+fields[3];
            if (panel==null) panel=identity;
            if (!panel.equals(identity)) throw new IOException("Use a single release and identical input panel");
            if (names.contains(fields[1])) throw new IOException("Duplicate sample");
            names.add(PanGeniePanel.name(fields[1]));
            files.add(key+".vcf.gz");
            for (int i=1;i<=2;i++) {
                String suffix=".vcf.gz"+(i==2 ? ".tbi" : "");
                var pin=r.track(key+suffix,source.resolve("result_genotyping"+suffix));
                if (!pin.sha256().equals(lines.get(i))) throw new IOException("Changed genotype output");
                Files.createSymbolicLink(r.dir.resolve(key+suffix),pin.path());
            }
        }
        if (files.size()<2) throw new IOException("List at least two genotype output directories");
        Files.write(r.dir.resolve("list"),files);
        r.utility("bcftools","merge","merge","-l","list","-O","v","-m","all","-o","merged.vcf");
        Path merged=r.dir.resolve("merged.vcf");
        if (!Files.isRegularFile(merged) || !panel.endsWith("\t"+PanGeniePanel.result(merged,names).digest()))
            throw new IOException("Merge changed the panel. Inspect merge.log");
        long[] counts=classify(merged,r.output);
        Files.move(merged,r.output.resolve("merged.vcf"));
        r.manifest.put("samples",names.size());
        r.manifest.put("biallelic",counts[0]);
        r.manifest.put("multiallelic",counts[1]);
        r.warnings.add("Grouped whole bubbles by ALT count. See bubble-map.tsv for original merged rows. "
                +"Nested alleles have not been decomposed. Preserve per-sample VCFs for their own INFO fields.");
        return true;
    }
}
